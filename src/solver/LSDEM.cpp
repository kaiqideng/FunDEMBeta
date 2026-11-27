#include "LSDEM.h"
#include "runtimeParticleMutation.h"

#include "data/energyOutput.h"
#include "data/myLSObject.h"
#include "execution/cpu/particleFunctions.h"

#include <stdexcept>
#include <utility>

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
#include "data/HostAoSDeviceSoA.h"
#include "execution/cuda/bondForceKernel.cuh"
#include "execution/cuda/contactDetectionKernel.cuh"
#include "execution/cuda/contactForceKernel.cuh"
#include "execution/cuda/integrationKernel.cuh"
#include "execution/cuda/spatialGridKernel.cuh"
#endif

namespace fundem
{

int LSDEM::addMaterial(const material& value) { return appendMaterial(value); }

int LSDEM::appendMaterial(const material& value)
{
    if (initialized())
    {
        throw std::logic_error("Materials cannot be added after solver initialization.");
    }
    if (!value.isValid())
    {
        throw std::invalid_argument("Cannot add an invalid material.");
    }

    const material newMaterial = value; // value may refer to an entry invalidated by reserve.
    const int materialIndex = static_cast<int>(materials_.hostSize());
    materials_.host().reserve(materialIndex + 1);
    materialPairs_.resizeForMaterials(materialIndex + 1);
    materials_.host().push_back(newMaterial);
    materialUploadRequired_ = materialPairUploadRequired_ = true;
    invalidateContinuation();
    return materialIndex;
}

void LSDEM::setMaterial(int materialIndex, const material& value)
{
    if (initialized())
        throw std::logic_error("Materials cannot be changed while the solver is initialized.");
    if (materialIndex < 0 || materialIndex >= static_cast<int>(materials_.hostSize()))
        throw std::out_of_range("The material index is outside this solver.");
    const material replacement{value.youngModulus(), value.poissonRatio(), value.restitutionCoefficient(), value.density()};
    material& current = materials_.host()[materialIndex];
    if (current.youngModulus() == replacement.youngModulus() && current.poissonRatio() == replacement.poissonRatio() && current.restitutionCoefficient() == replacement.restitutionCoefficient() &&
        current.density() == replacement.density())
        return;
    current = replacement;
    refreshParticleMaterial(materialIndex);
    materialUploadRequired_ = true;
    invalidateLSDeviceSearch();
    invalidateContinuation();
}

void LSDEM::refreshParticleMaterial(int materialIndex) noexcept
{
    for (LSParticle& value : LSParticles_.host())
    {
        if (value.materialIndex() != materialIndex)
            continue;
        const bool fixed = value.inverseMass() == 0.0;
        value.setMaterial(materials_, materialIndex);
        if (fixed)
            value.setInfiniteMass();
    }
}

void LSDEM::setMaterialPair(const materialPair& value)
{
    if (initialized())
        throw std::logic_error("Material pairs cannot be changed while the solver is initialized.");
    materialPairs_.at(value.masterMaterialIndex(), value.slaveMaterialIndex()) = value;
    materialPairUploadRequired_ = true;
    invalidateContinuation();
}

void LSDEM::validateContactMaterials() const
{
    const int count = static_cast<int>(materials_.hostSize());
    std::vector<int> total(count, 0);
    std::vector<int> finite(count, 0);
    for (const LSParticle& value : LSParticles_.host())
    {
        ++total[value.materialIndex()];
        finite[value.materialIndex()] += value.inverseMass() > 0.0 ? 1 : 0;
    }
    for (int second = 0; second < count; ++second)
    {
        for (int first = 0; first <= second; ++first)
        {
            const bool possiblePair = first == second ? total[first] > 1 : total[first] > 0 && total[second] > 0;
            if (possiblePair && finite[first] + finite[second] > 0 && !materialPairs_.at(first, second).hasLevelSetStiffness())
                throw std::invalid_argument("Missing LS-LS normal/sliding stiffness per unit area for materials " + std::to_string(first) + " and " + std::to_string(second) + ".");
        }
    }
}

int LSDEM::addGeometry(const levelset::LSInfo& value)
{
    if (initialized())
    {
        throw std::logic_error("Geometries cannot be added after solver initialization.");
    }
    if (!value.valid())
    {
        throw std::invalid_argument("Cannot add an invalid level-set geometry.");
    }

    const int geometryIndex = geometries_.add(value);
    geometryUploadRequired_ = true;
    invalidateLSDeviceSearch();
    invalidateContinuation();
    return geometryIndex;
}

int LSDEM::addLSParticle(const LSParticle& value)
{
    if (initialized())
    {
        throw std::logic_error("LSParticles cannot be added after solver initialization.");
    }
    if (!value.isValid())
    {
        throw std::invalid_argument("Cannot add an invalid LSParticle.");
    }
    if (!value.materialBelongsTo(materials_) || !value.geometryBelongsTo(geometries_))
    {
        throw std::invalid_argument("The LSParticle must reference this solver's material and geometry containers.");
    }

    const int particleIndex = static_cast<int>(LSParticles_.hostSize());
    LSParticles_.host().push_back(value);
    invalidateLSDeviceSearch();
    invalidateContinuation();
    return particleIndex;
}

LSParticle& LSDEM::mutableLSParticle(int particleIndex)
{
    if (initialized())
    {
        throw std::logic_error("LSParticle motion cannot be changed while the solver is initialized.");
    }
    if (particleIndex < 0 || particleIndex >= static_cast<int>(LSParticles_.hostSize()))
    {
        throw std::out_of_range("The LSParticle index is outside this solver.");
    }
    return LSParticles_.host()[particleIndex];
}

void LSDEM::restoreInitialLSParticle(int particleIndex, const rigidBodyState& value)
{
    if (stepCount() != 0 || time() != 0.0)
        throw std::logic_error("Initial LS state cannot replace an advanced solver.");
    LSParticle& particle = mutableLSParticle(particleIndex);
    if (!particle.restoreState(value))
        throw std::invalid_argument("The saved LS particle kinematics or mass properties are invalid.");
    invalidateLSDeviceSearch();
    invalidateContinuation();
}

void LSDEM::restoreInitialContacts(std::vector<contact> values, execution::contactType type)
{
    if (initialized() || stepCount() != 0 || time() != 0.0)
        throw std::logic_error("Initial contact history cannot replace an initialized or advanced solver.");
    if (type != execution::contactType::levelSetLevelSet)
        throw std::invalid_argument("This solver does not own the requested contact family.");
    for (const auto& value : values)
    {
        const int master = value.masterParticleIndex(), slave = value.slaveParticleIndex(), node = value.particleSurfaceNodeIndex();
        if (master < 0 || slave < 0 || master == slave || master >= static_cast<int>(LSParticles_.hostSize()) ||
            slave >= static_cast<int>(LSParticles_.hostSize()) || node < 0 || node >= static_cast<int>(LSParticles_.host()[master].surfaceNodes().size()) ||
            !math::isFinite(value.point()) || !math::isFinite(value.normal()) || !math::isFinite(value.slidingSpringDeformation()) ||
            !math::isFinite(value.rollingSpringDeformation()) || !math::isFinite(value.torsionalSpringDeformation()))
            throw std::invalid_argument("The saved LS contact endpoints or spring history are invalid.");
    }
    LSParticleInteractions_.contacts().host() = std::move(values);
    invalidateContinuation();
}

void LSDEM::setLSParticlePosition(int particleIndex, const Vec3& value)
{
    LSParticle& particle = mutableLSParticle(particleIndex);
    if (!math::isFinite(value))
    {
        throw std::invalid_argument("The LSParticle position must be finite.");
    }
    if (value == particle.position())
    {
        return;
    }
    particle.setPosition(value);
    invalidateContinuation();
}

void LSDEM::setLSParticleVelocity(int particleIndex, const Vec3& value)
{
    LSParticle& particle = mutableLSParticle(particleIndex);
    if (!math::isFinite(value))
    {
        throw std::invalid_argument("The LSParticle velocity must be finite.");
    }
    if (value == particle.velocity())
    {
        return;
    }
    particle.setVelocity(value);
    invalidateContinuation();
}

void LSDEM::setLSParticleAngularVelocity(int particleIndex, const Vec3& value)
{
    LSParticle& particle = mutableLSParticle(particleIndex);
    if (!math::isFinite(value))
    {
        throw std::invalid_argument("The LSParticle angular velocity must be finite.");
    }
    if (value == particle.angularVelocity())
    {
        return;
    }
    particle.setAngularVelocity(value);
    invalidateContinuation();
}

int LSDEM::addBond(const bond& value)
{
    validateBondForAddition(value);
    if (value.type() != bondType::LSParticleLSParticle)
    {
        throw std::invalid_argument("LSDEM only supports bonds between LSParticles.");
    }
    if (!value.referencesParticleContainer(LSParticles_))
    {
        throw std::invalid_argument("The bond must reference this solver's LSParticle container.");
    }
    return appendLSParticleBond(value);
}

void LSDEM::validateBondForAddition(const bond& value) const
{
    if (initialized())
    {
        throw std::logic_error("Bonds cannot be added after solver initialization.");
    }
    if (!value.isValid())
    {
        throw std::invalid_argument("Cannot add an invalid bond.");
    }
}

int LSDEM::appendLSParticleBond(const bond& value)
{
    bondContainer& bonds = LSParticleInteractions_.bonds();
    const int bondIndex = static_cast<int>(bonds.hostSize());
    bonds.host().push_back(value);
    invalidateContinuation();
    return bondIndex;
}

void LSDEM::setLSParticleVTUFields(std::vector<LSParticleVTUField> fields) { LSParticleVTUFields_ = std::move(fields); }

void LSDEM::setContactVTUFields(std::vector<contactVTUField> fields) { contactVTUFields_ = std::move(fields); }

void LSDEM::setBondVTUFields(std::vector<bondVTUField> fields) { bondVTUFields_ = std::move(fields); }

energyRecord LSDEM::systemEnergy() const
{
    energyRecord result;
    addParticleEnergy(result, LSParticles_, gravity());
    addContactEnergy(result, LSParticleInteractions_.contacts());
    addBondEnergy(result, LSParticleInteractions_.bonds());
    return result;
}

void LSDEM::writeSystemVTU(int frameIndex)
{
    bool haveLSParticles = false;
    bool haveFixedLSParticles = false;
    for (const LSParticle& value : LSParticles_.host())
    {
        const bool fixed = value.inverseMass() == 0.0;
        haveLSParticles = haveLSParticles || !fixed;
        haveFixedLSParticles = haveFixedLSParticles || fixed;
    }
    if (haveLSParticles)
    {
        makeLSParticleVTUWriter(makeVTUFileName("particle", "LSParticle", frameIndex), LSParticles_, gravity(), LSParticleVTUFields_).write(vtuOutputFormat());
    }
    if (haveFixedLSParticles)
    {
        makeFixedLSParticleVTUWriter(makeVTUFileName("particle", "fixedLSParticle", frameIndex), LSParticles_, gravity(), LSParticleVTUFields_).write(vtuOutputFormat());
    }
    if (LSParticleInteractions_.contacts().hostSize() > 0)
    {
        makeContactVTUWriter(makeVTUFileName("interaction", "LSParticleContact", frameIndex), LSParticleInteractions_.contacts(), contactVTUFields_).write(vtuOutputFormat());
    }
    if (LSParticleInteractions_.bonds().hostSize() > 0)
    {
        makeBondVTUWriter(makeVTUFileName("interaction", "LSParticleBond", frameIndex), LSParticleInteractions_.bonds(), LSParticles_, bondVTUFields_).write(vtuOutputFormat());
    }
}

void LSDEM::validateExecutionMode(executionMode value) const
{
    switch (value)
    {
    case executionMode::CPU:
    case executionMode::GPU:
        return;
    case executionMode::Hybrid:
        throw std::logic_error("LSDEM contains only LSParticles and does not define a Hybrid mode.");
    }
    throw std::invalid_argument("Invalid execution mode.");
}

void LSDEM::executionModeChanged(executionMode value)
{
    LSParticles_.setUseDevice(value == executionMode::GPU);
    invalidateLSDeviceSearch();
}

void LSDEM::initialize(cpu::mode)
{
    validateContactMaterials();
    assembleLSParticleForceAndTorque(0.0, cpu::mode{});
}

LSDEM::Real LSDEM::resetLSParticleVelocities(const std::vector<int>& indices, bool resetLinear, bool resetAngular)
{
    runtime_detail::survivorMap(LSParticles_.hostSize(), indices); // Validate before committing any state.
    if (indices.empty() || (!resetLinear && !resetAngular))
        return 0.0;
    bool changed = false;
    observeCurrentState(
        [&](const solver&)
        {
            for (const int index : indices)
                changed = changed || (resetLinear && LSParticles_.host()[index].velocity() != Vec3::zero()) ||
                          (resetAngular && LSParticles_.host()[index].angularVelocity() != Vec3::zero());
        });
    if (!changed)
        return 0.0;
    prepareRuntimeMutation();
    return runtime_detail::resetVelocities(LSParticles_, indices, gpuStream(), resetLinear, resetAngular);
}

std::vector<int> LSDEM::removeLSParticles(const std::vector<int>& indices)
{
    const auto map = runtime_detail::survivorMap(LSParticles_.hostSize(), indices);
    if (indices.empty())
        return map;
    prepareRuntimeMutation();
    LSParticleInteractions_.remapParticles(map, map);
    runtime_detail::compact(LSParticles_, map);
    invalidateLSDeviceSearch();
    return map;
}

void LSDEM::initializeRuntimeState()
{
    preservingInteractionHistory_ = true;
    try
    {
        initialize(cpu::mode{});
        if (mode() != executionMode::CPU)
            uploadRuntimeState(gpuStream());
    }
    catch (...)
    {
        preservingInteractionHistory_ = false;
        throw;
    }
    preservingInteractionHistory_ = false;
}

void LSDEM::uploadRuntimeState(cudaStream_t stream) { initializeLSParticleDevice(stream); }

void LSDEM::initialize(gpu::mode, cudaStream_t stream)
{
    initializeLSParticleDevice(stream);
    assembleLSParticleForceAndTorque(0.0, gpu::mode{}, stream);
}

void LSDEM::initialize(hybrid::mode, cudaStream_t) { throw std::logic_error("LSDEM does not define a Hybrid execution template."); }

void LSDEM::advanceCPU(Real timeStep)
{
    const Real halfTimeStep = 0.5 * timeStep;
    cpu::integrateVelocity(LSParticles_, gravity(), halfTimeStep);
    cpu::integratePosition(LSParticles_, timeStep);
    assembleLSParticleForceAndTorque(timeStep, cpu::mode{});
    cpu::integrateVelocity(LSParticles_, gravity(), halfTimeStep);
}

void LSDEM::advanceGPU(Real timeStep)
{
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    const cudaStream_t stream = gpuStream();
    const Real halfTimeStep = 0.5 * timeStep;
    cuda::launchVelocityAndAngularVelocityIntegration(LSParticles_, gravity(), halfTimeStep, stream);
    cuda::launchPositionAndOrientationIntegration(LSParticles_, timeStep, stream);
    assembleLSParticleForceAndTorque(timeStep, gpu::mode{}, stream);
    cuda::launchVelocityAndAngularVelocityIntegration(LSParticles_, gravity(), halfTimeStep, stream);
#else
    (void)timeStep;
#endif
}

void LSDEM::advanceHybrid(Real) { throw std::logic_error("LSDEM does not define a Hybrid execution template."); }

void LSDEM::assembleLSParticleForceAndTorque(Real historyTimeStep, cpu::mode)
{
    cpu::clearForceAndTorque(LSParticles_);
    calculateLSParticleForceAndTorque(historyTimeStep, cpu::mode{});
    addLSParticleExternalForceAndTorque(LSParticles_.host());
}

void LSDEM::assembleLSParticleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream)
{
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    const int particleCount = static_cast<int>(LSParticles_.deviceSize());
    if (particleCount > 0)
    {
        host_device_detail::checkCuda(cudaMemsetAsync(LSParticles_.device<rigidBody::forceField>(), 0, particleCount * sizeof(math::Vec3), stream), "cudaMemsetAsync LSParticle force");
        host_device_detail::checkCuda(cudaMemsetAsync(LSParticles_.device<rigidBody::torqueField>(), 0, particleCount * sizeof(math::Vec3), stream), "cudaMemsetAsync LSParticle torque");
    }
    calculateLSParticleForceAndTorque(historyTimeStep, gpu::mode{}, stream);
    addLSParticleExternalForceAndTorque(deviceFields(LSParticles_), stream);
#else
    (void)historyTimeStep;
    (void)stream;
#endif
}

void LSDEM::calculateLSParticleForceAndTorque(Real historyTimeStep, cpu::mode)
{
    beforeLSParticleContactDetection(cpu::mode{});
    LSParticleSearch_.findContacts(LSParticleInteractions_.contacts(), LSParticles_);
    addLSParticleContactForceAndTorque(historyTimeStep, cpu::mode{});
    cpu::addBondForceAndTorque(LSParticleInteractions_.bonds(), LSParticles_, preservingInteractionHistory());
}

void LSDEM::addLSParticleContactForceAndTorque(Real historyTimeStep, cpu::mode)
{
    cpu::addContactForceAndTorque(LSParticleInteractions_.contacts(), LSParticles_, LSParticles_, materialPairs_, historyTimeStep, preservingInteractionHistory());
}

double LSDEM::systemDeviceMemoryGB() const noexcept
{
    return materials_.deviceMemoryGB() + materialPairs_.deviceMemoryGB() + geometries_.deviceMemoryGB() + LSParticles_.deviceMemoryGB() + LSParticleInteractions_.deviceMemoryGB() +
           LSParticleSpatialGrid_.deviceMemoryGB();
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA

void LSDEM::initializeLSParticleDevice(cudaStream_t stream)
{
    validateContactMaterials();
    if (materialUploadRequired_)
        materials_.copyHostToDeviceAsync(stream);
    if (materialPairUploadRequired_)
        materialPairs_.copyHostToDeviceAsync(stream);
    if (geometryUploadRequired_)
        geometries_.copyHostToDeviceAsync(stream);
    LSParticles_.copyHostToDeviceAsync(stream);
    const bool rebuildMapping = LSParticles_.usesDevice() && (LSMappingRequired_ || LSMappedParticleCount_ != LSParticles_.hostSize());
    if (LSParticles_.usesDevice())
    {
        if (rebuildMapping)
            LSParticleInteractions_.initializeDevice(LSParticles_, geometries_, stream);
        else
            LSParticleInteractions_.refreshLevelSetDevice(LSParticles_, stream);
        initializeLSParticleSearchDevice(stream);
    }
    // Keep pending static uploads dirty until asynchronous copies have completed.
    host_device_detail::synchronize(stream);
    if (rebuildMapping)
    {
        LSMappingRequired_ = false;
        LSMappedParticleCount_ = LSParticles_.hostSize();
        ++deviceTransfers_.LSMappingRebuilds;
    }
    deviceTransfers_.materialUploads += materialUploadRequired_;
    deviceTransfers_.materialPairUploads += materialPairUploadRequired_;
    deviceTransfers_.geometryUploads += geometryUploadRequired_;
    ++deviceTransfers_.LSStateUploads;
    materialUploadRequired_ = materialPairUploadRequired_ = geometryUploadRequired_ = false;
}

void LSDEM::initializeLSParticleSearchDevice(cudaStream_t stream)
{
    if (!LSGridRequired_ && LSGridParticleCount_ == LSParticles_.hostSize() && LSGridMode_ == mode() && LSGridMinimum_ == minimumBoundary() && LSGridMaximum_ == maximumBoundary())
        return;
    LSParticleSpatialGrid_.set(LSParticles_, minimumBoundary(), maximumBoundary(), stream);
    host_device_detail::synchronize(stream);
    LSGridRequired_ = false;
    LSGridParticleCount_ = LSParticles_.hostSize();
    LSGridMinimum_ = minimumBoundary();
    LSGridMaximum_ = maximumBoundary();
    LSGridMode_ = mode();
    ++deviceTransfers_.LSGridConfigurations;
}

void LSDEM::calculateLSParticleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream)
{
    beforeLSParticleContactDetection(gpu::mode{}, stream);
    cuda::launchBuildSpatialGrid(LSParticleSpatialGrid_, LSParticles_, stream);
    cuda::launchLevelSetLevelSetContactDetection(LSParticleInteractions_, LSParticles_, geometries_, LSParticleSpatialGrid_.device(), stream);
    addLSParticleContactForceAndTorque(historyTimeStep, gpu::mode{}, stream);
    cuda::launchBondForce(LSParticleInteractions_.bonds(), LSParticles_, stream);
}

void LSDEM::addLSParticleContactForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream)
{
    cuda::launchContactForce(LSParticleInteractions_.contacts(), LSParticles_, materials_, materialPairs_, historyTimeStep, stream);
}

void LSDEM::copyLSParticleForceAndTorqueToHost(cudaStream_t stream)
{
    LSParticles_.copyDeviceFieldToHostAsync<rigidBody::forceField>(stream);
    LSParticles_.copyDeviceFieldToHostAsync<rigidBody::torqueField>(stream);
    host_device_detail::synchronize(stream);
}

void LSDEM::copySystemDeviceToHost(cudaStream_t stream)
{
    if (LSParticles_.usesDevice())
    {
        LSParticles_.copyDeviceToHostAsync(stream);
        LSParticleInteractions_.copyDeviceToHostAsync(stream);
    }
}

#else

void LSDEM::initializeLSParticleDevice(cudaStream_t) { throw std::runtime_error("The GPU backend is unavailable in this FunDEM build."); }
void LSDEM::initializeLSParticleSearchDevice(cudaStream_t) { throw std::runtime_error("The GPU backend is unavailable in this FunDEM build."); }
void LSDEM::calculateLSParticleForceAndTorque(Real, gpu::mode, cudaStream_t) {}
void LSDEM::addLSParticleContactForceAndTorque(Real, gpu::mode, cudaStream_t) { throw std::runtime_error("The GPU backend is unavailable in this FunDEM build."); }
void LSDEM::copyLSParticleForceAndTorqueToHost(cudaStream_t) {}
void LSDEM::copySystemDeviceToHost(cudaStream_t) {}

#endif

} // namespace fundem
