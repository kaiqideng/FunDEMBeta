#include "SPHDEM.h"

#include "execution/contactDetection.h"
#include "execution/sphFunctions.h"
#include "execution/cpu/particleFunctions.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
#include "data/HostAoSDeviceSoA.h"
#include "execution/cuda/integrationKernel.cuh"
#include "execution/cuda/sphInteractionKernel.cuh"
#include "execution/cuda/spatialGridKernel.cuh"
#endif

namespace fundem
{
namespace
{

void validateSPHPeriodicDomain(const math::periodicDomain& value, math::Real smoothingLength)
{
    if (!value.valid())
        throw std::invalid_argument("The SPH periodic domain needs finite coordinates and positive enabled-axis lengths.");
    for (int axis = 0; axis < 3; ++axis)
        if (value.periodicAxes_[axis] && smoothingLength > 0.0 && !(4.0 * smoothingLength < value.length_[axis]))
            throw std::invalid_argument("The SPH kernel-support diameter must be smaller than each enabled periodic length (4 h < L).");
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
/** Only periodic axes use the exact cell bounds; other axes keep their search padding. */
template <class Particles>
void setSPHSpatialGrid(spatialGridContainer& grid,
                       const Particles& particles,
                       math::Real support,
                       math::Vec3 minimum,
                       math::Vec3 maximum,
                       const math::periodicDomain& periodicDomain,
                       cudaStream_t stream)
{
    minimum -= math::Vec3{support};
    maximum += math::Vec3{support};
    for (int axis = 0; axis < 3; ++axis)
        if (periodicDomain.periodicAxes_[axis])
        {
            minimum[axis] = periodicDomain.minimum_[axis];
            maximum[axis] = minimum[axis] + periodicDomain.length_[axis];
        }
    grid.setUniform(particles, support, minimum, maximum, stream);
}
#endif

void appendVirtualParticles(std::vector<virtualParticle>& virtualParticles,
                            const SPHParticleContainer& SPHParticles,
                            const LSParticleContainer& LSParticles,
                            math::Real samplingSpacing,
                            math::Real boundaryBand,
                            int firstLSParticleIndex)
{
    const auto& SPHParticleHost = SPHParticles.host();
    if (SPHParticleHost.empty() || samplingSpacing <= 0.0)
    {
        return;
    }

    const math::Vec3 samplingOrigin = SPHParticleHost.front().position();
    const math::Real samplingVolume = samplingSpacing * samplingSpacing * samplingSpacing;
    const auto& LSParticleHost = LSParticles.host();
    for (int particleIndex = firstLSParticleIndex; particleIndex < static_cast<int>(LSParticleHost.size()); ++particleIndex)
    {
        const std::size_t firstSample = virtualParticles.size();
        const LSParticle& particle = LSParticleHost[particleIndex];
        const int3 size = particle.gridNodeSize();
        const math::Real inverseGridSpacing = particle.gridNodeInverseSpacing();
        if (inverseGridSpacing <= 0.0)
            throw std::invalid_argument("An SPH boundary LSParticle needs a positive level-set grid spacing.");

        const math::Real gridSpacing = 1.0 / inverseGridSpacing;
        const math::Vec3 localMinimum = particle.gridNodeOrigin();
        const math::Vec3 localMaximum = localMinimum + gridSpacing * math::Vec3{math::Real(size.x - 1), math::Real(size.y - 1), math::Real(size.z - 1)};
        math::Vec3 worldMinimum = particle.position() + math::rotateUnit(particle.orientation(), localMinimum);
        math::Vec3 worldMaximum = worldMinimum;
        for (int z = 0; z < 2; ++z)
        {
            for (int y = 0; y < 2; ++y)
            {
                for (int x = 0; x < 2; ++x)
                {
                    const math::Vec3 localCorner{x == 0 ? localMinimum.x : localMaximum.x, y == 0 ? localMinimum.y : localMaximum.y, z == 0 ? localMinimum.z : localMaximum.z};
                    const math::Vec3 worldCorner = particle.position() + math::rotateUnit(particle.orientation(), localCorner);
                    worldMinimum = math::componentMin(worldMinimum, worldCorner);
                    worldMaximum = math::componentMax(worldMaximum, worldCorner);
                }
            }
        }

        const auto checkedIndex = [](math::Real coordinate)
        {
            if (!math::isFinite(coordinate) || coordinate < std::numeric_limits<int>::min() || coordinate > std::numeric_limits<int>::max())
                throw std::length_error("The SPH boundary sampling lattice is out of index range.");
            return static_cast<std::int64_t>(coordinate);
        };
        const auto minimumX = checkedIndex(std::ceil((worldMinimum.x - samplingOrigin.x) / samplingSpacing));
        const auto minimumY = checkedIndex(std::ceil((worldMinimum.y - samplingOrigin.y) / samplingSpacing));
        const auto minimumZ = checkedIndex(std::ceil((worldMinimum.z - samplingOrigin.z) / samplingSpacing));
        const auto maximumX = checkedIndex(std::floor((worldMaximum.x - samplingOrigin.x) / samplingSpacing));
        const auto maximumY = checkedIndex(std::floor((worldMaximum.y - samplingOrigin.y) / samplingSpacing));
        const auto maximumZ = checkedIndex(std::floor((worldMaximum.z - samplingOrigin.z) / samplingSpacing));
        for (auto z = minimumZ; z <= maximumZ; ++z)
        {
            for (auto y = minimumY; y <= maximumY; ++y)
            {
                for (auto x = minimumX; x <= maximumX; ++x)
                {
                    const math::Vec3 worldPosition = samplingOrigin + samplingSpacing * math::Vec3{math::Real(x), math::Real(y), math::Real(z)};
                    math::Real overlap = 0.0;
                    math::Vec3 worldNormal = math::Vec3::zero();
                    if (!execution::detectLevelSetContact(overlap,
                                                          worldNormal,
                                                          particle.gridNodes().data(),
                                                          worldPosition,
                                                          particle.position(),
                                                          particle.orientation(),
                                                          particle.gridNodeOrigin(),
                                                          inverseGridSpacing,
                                                          size,
                                                          0) ||
                        overlap <= math::defaultTolerance || overlap > boundaryBand)
                    {
                        continue;
                    }

                    const math::Vec3 localPosition = math::inverseRotateUnit(particle.orientation(), worldPosition - particle.position());
                    const math::Vec3 localNormal = math::inverseRotateUnit(particle.orientation(), worldNormal);
                    virtualParticle value;
                    if (value.setLocalValues(localPosition, localNormal, samplingVolume, particleIndex))
                    {
                        value.setPosition(worldPosition);
                        value.setNormal(worldNormal);
                        virtualParticles.push_back(std::move(value));
                    }
                }
            }
        }
        if (virtualParticles.size() == firstSample)
            throw std::invalid_argument("Every SPH boundary LSParticle must generate at least one virtual particle inside the two-smoothing-length boundary band.");
    }
}

} // namespace

SPHDEM::SPHDEM(int device) : LSDEM(device) {}

SPHDEM::SPHDEM(executionMode mode, int device) : LSDEM(device) { setExecutionMode(mode); }

SPHDEM::~SPHDEM() = default;

SPHContinuationState SPHDEM::captureContinuationState()
{
    requireCompletedSPHStep();
    SPHContinuationState result;
    const auto capture = [&](const solver&)
    {
        result.representedTime = time();
        result.particles = fluid_.particles_.host();
    };
    if (initialized())
        observeCurrentState(capture);
    else
        capture(*this);
    return result;
}

void SPHDEM::restoreContinuationState(const SPHContinuationState& value)
{
    if (initialized() || stepCount() != 0 || time() != 0.0)
        throw std::logic_error("An SPH State can only initialize a fresh solver at elapsed time zero.");
    const auto particleCount = value.particles.size();
    if (fluid_.properties_.spacing_ <= 0.0 || !math::isFinite(value.representedTime) || value.representedTime < 0.0 || particleCount != fluid_.particles_.hostSize() ||
        particleCount > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("The saved SPH State does not match the prepared fluid population.");
    for (const auto& particle : value.particles)
        if (!particle.isValid() || !math::isFinite(particle.inverseMass()) || particle.inverseMass() <= 0.0 || !math::isFinite(particle.density()) || particle.density() <= math::defaultTolerance ||
            !math::isFinite(particle.pressure()) || !math::isFinite(particle.densityRate()) || !math::isFinite(particle.priorForce()))
            throw std::invalid_argument("The saved SPH State contains invalid physical particle data.");
    fluid_.particles_.host() = value.particles;
    outputSnapshot_ = {};
    stepState_.resetProgress();
    invalidateSPHNeighborhood();
    initialSPHStateRestored_ = true;
}

std::vector<int> SPHDEM::removeLSParticles(const std::vector<int>& indices)
{
    const auto map = LSDEM::removeLSParticles(indices);
    if (indices.empty())
        return map;
    auto& samples = virtualParticles_.host();
    samples.erase(std::remove_if(samples.begin(),
                                 samples.end(),
                                 [&](virtualParticle& sample)
                                 {
                                     const int owner = map[sample.ownerLSParticleIndex()];
                                     if (owner < 0)
                                         return true;
                                     sample.*virtualParticle::ownerLSParticleIndexField::member = owner;
                                     return false;
                                 }),
                  samples.end());
    virtualParticleCoupling_.reset();
    return map;
}

int SPHDEM::addSPHParticle(const SPHParticle& value) { return addSPHParticles({value}); }

int SPHDEM::addSPHParticles(std::vector<SPHParticle> values)
{
    if (initialized())
    {
        throw std::logic_error("SPH particles cannot be added after solver initialization.");
    }
    if (fluid_.properties_.spacing_ <= 0.0)
    {
        throw std::logic_error("Set the SPH properties before adding SPH particles.");
    }
    const Real particleMass = fluid_.properties_.particleMass();
    for (const SPHParticle& value : values)
    {
        if (!value.isValid())
        {
            throw std::invalid_argument("Cannot add an invalid SPH particle.");
        }
    }

    auto& particleHost = fluid_.particles_.host();
    const auto firstParticleIndex = particleHost.size();
    constexpr auto maximumFluidCount = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (firstParticleIndex > maximumFluidCount || values.size() > maximumFluidCount - firstParticleIndex)
        throw std::length_error("The SPH fluid population cannot be indexed.");
    particleHost.reserve(firstParticleIndex + values.size());
    for (SPHParticle& value : values)
    {
        value.setMass(particleMass);
        value.setDensity(fluid_.properties_.referenceDensity_);
        particleHost.push_back(std::move(value));
    }
    invalidateContinuation();
    return static_cast<int>(firstParticleIndex);
}

int SPHDEM::addSPHBlock(const Vec3& blockMinimum, const int3& particleCount, const Vec3& initialVelocity)
{
    if (fluid_.properties_.spacing_ <= 0.0)
    {
        throw std::logic_error("Set the SPH properties before adding an SPH block.");
    }
    SPHParticle prototype{blockMinimum, initialVelocity};
    if (particleCount.x <= 0 || particleCount.y <= 0 || particleCount.z <= 0 || !prototype.isValid())
    {
        throw std::invalid_argument("Invalid SPH block definition.");
    }

    constexpr auto maximumFluidCount = static_cast<std::size_t>(std::numeric_limits<int>::max());
    const auto nx = static_cast<std::size_t>(particleCount.x);
    const auto ny = static_cast<std::size_t>(particleCount.y);
    const auto nz = static_cast<std::size_t>(particleCount.z);
    if (nx > maximumFluidCount / ny || nx * ny > maximumFluidCount / nz)
        throw std::length_error("The SPH block particle count cannot be indexed.");
    const auto blockSize = nx * ny * nz;
    if (fluid_.particles_.hostSize() > maximumFluidCount - blockSize)
        throw std::length_error("The SPH fluid population cannot be indexed.");

    std::vector<SPHParticle> particles;
    particles.reserve(blockSize);
    for (int z = 0; z < particleCount.z; ++z)
    {
        for (int y = 0; y < particleCount.y; ++y)
        {
            for (int x = 0; x < particleCount.x; ++x)
            {
                const Vec3 position = blockMinimum + fluid_.properties_.spacing_ * Vec3{Real(x) + 0.5, Real(y) + 0.5, Real(z) + 0.5};
                particles.emplace_back(position, initialVelocity);
            }
        }
    }
    return addSPHParticles(std::move(particles));
}

void SPHDEM::setSPHMaximumVelocity(Real value)
{
    if (initialized())
    {
        throw std::logic_error("The SPH maximum velocity cannot be changed while the solver is initialized.");
    }
    if (!math::isFinite(value) || value <= 0.0)
    {
        throw std::invalid_argument("The SPH maximum velocity must be finite and positive.");
    }
    if (value == fluid_.properties_.maximumVelocity_ && fluid_.properties_.soundSpeed_ == 10.0 * value)
    {
        return;
    }
    fluid_.properties_.maximumVelocity_ = value;
    fluid_.properties_.soundSpeed_ = 10.0 * value;
    invalidateContinuation();
}

void SPHDEM::setSPHProperties(Real spacing, Real smoothingLength, Real referenceDensity, Real dynamicViscosity)
{
    if (initialized() || fluid_.particles_.hostSize() > 0)
    {
        throw std::logic_error("Set the SPH properties before adding particles or initializing the solver.");
    }
    if (!math::isFinite(spacing) || spacing <= 0.0 || !math::isFinite(smoothingLength) || smoothingLength <= 0.0 || !math::isFinite(referenceDensity) || referenceDensity <= 0.0 ||
        !math::isFinite(dynamicViscosity) || dynamicViscosity < 0.0)
    {
        throw std::invalid_argument("SPH spacing, smoothing length and reference density must be positive; dynamic viscosity must be non-negative.");
    }
    if (referenceDensity <= math::defaultTolerance)
        throw std::invalid_argument("The SPH reference density must exceed the solver tolerance.");
    if (!execution::isUsableSPHParticleMass(spacing, referenceDensity))
        throw std::invalid_argument("The SPH properties must produce a finite particle mass above the solver tolerance.");
    validateSPHPeriodicDomain(SPHPeriodicDomain_, smoothingLength);
    const Real smoothingLengthRatio = smoothingLength / spacing;
    if (smoothingLengthRatio < execution::minimumSPHSmoothingLengthToSpacingRatio || smoothingLengthRatio > execution::maximumSPHSmoothingLengthToSpacingRatio)
    {
        throw std::invalid_argument("The SPH smoothing length must be between one and two particle spacings for the current three-dimensional Wendland discretization.");
    }
    const Real latticeKernelSum3D = execution::calculateLatticeKernelSum3D(spacing, smoothingLength);
    if (!math::isFinite(latticeKernelSum3D) || latticeKernelSum3D <= math::defaultTolerance)
    {
        throw std::invalid_argument("The SPH reference kernel sum is invalid.");
    }
    if (spacing != fluid_.properties_.spacing_ || smoothingLength != fluid_.properties_.smoothingLength_)
        virtualParticles_.host().clear();
    fluid_.properties_.spacing_ = spacing;
    fluid_.properties_.smoothingLength_ = smoothingLength;
    fluid_.properties_.referenceDensity_ = referenceDensity;
    fluid_.properties_.dynamicViscosity_ = dynamicViscosity;
    fluid_.properties_.latticeKernelSum3D_ = latticeKernelSum3D;
    invalidateContinuation();
}

void SPHDEM::setSPHPeriodicDomain(const math::periodicDomain& value)
{
    validateSPHPeriodicDomain(value, fluid_.properties_.smoothingLength_);
    bool changed = value.minimum_ != SPHPeriodicDomain_.minimum_ || value.length_ != SPHPeriodicDomain_.length_;
    for (int axis = 0; axis < 3; ++axis)
        changed = changed || value.periodicAxes_[axis] != SPHPeriodicDomain_.periodicAxes_[axis];
    if (!changed)
        return;
    if (initialized())
        throw std::logic_error("The SPH periodic domain cannot change while the solver is initialized.");
    SPHPeriodicDomain_ = value;
    invalidateContinuation();
}

void SPHDEM::setSPHSoundSpeed(Real value)
{
    if (initialized())
    {
        throw std::logic_error("The SPH sound speed cannot be changed while the solver is initialized.");
    }
    if (!math::isFinite(value) || value <= 0.0)
    {
        throw std::invalid_argument("The SPH sound speed must be finite and positive.");
    }
    if (value < execution::minimumSPHSoundSpeedToVelocityRatio * fluid_.properties_.maximumVelocity_)
    {
        throw std::invalid_argument("The SPH sound speed must be at least ten times the configured maximum fluid velocity.");
    }
    if (value == fluid_.properties_.soundSpeed_)
    {
        return;
    }
    fluid_.properties_.soundSpeed_ = value;
    invalidateContinuation();
}

void SPHDEM::invalidateDeferredState() noexcept
{
    invalidateSPHNeighborhood();
    outputSnapshot_ = {};
    stepState_.resetProgress();
}

void SPHDEM::commitDeferredStateForMutation()
{
    if (outputSnapshot_.use_ == SnapshotUse::None)
        captureSPHState(gpuStream(), SnapshotUse::Retained);
    // captureSPHState already reconstructs the authoritative represented time.
    // Discard the leading endpoint, not the visible primary particle state.
    outputSnapshot_ = {};
    invalidateSPHNeighborhood();
    stepState_.resetProgress();
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    if (mode() != executionMode::CPU)
    {
        fluid_.particles_.copyHostToDeviceAsync(gpuStream());
        virtualParticles_.copyHostToDeviceAsync(gpuStream());
        host_device_detail::synchronize(gpuStream());
    }
#endif
}

void SPHDEM::initializeRuntimeState()
{
    setPreservingInteractionHistory(true);
    try
    {
        validateContactMaterials();
        if (mode() == executionMode::CPU)
            initializeSPH(cpu::mode{});
        else
        {
            initializeLSParticleDevice(gpuStream());
            initializeSPHDevice(gpuStream());
            virtualParticles_.copyDeviceToHost(gpuStream());
            // One infrequent runtime refresh uses the host reduction for every
            // backend. Integration and ordinary device force assembly are unchanged.
            virtualParticleCoupling_.initialize(virtualParticles_, LSParticles(), gravity());
            virtualParticleCoupling_.collectForceAndTorque(virtualParticles_, LSParticles());
        }
        assembleForceAndTorque(0.0, cpu::mode{});
        virtualParticleCoupling_.resetKinematicsReference(virtualParticles_, LSParticles());
        if (mode() != executionMode::CPU)
        {
            initializeLSParticleDevice(gpuStream());
            if (mode() == executionMode::GPU)
            {
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
                auto& loads = virtualParticleCoupling_.ownerLoads();
                loads.copyHostFieldToDeviceAsync<LSBoundaryLoads::baseField>(gpuStream());
                cuda::launchResetVirtualParticleKinematicsReference(virtualParticles_, LSParticles(), gpuStream());
#endif
            }
        }
    }
    catch (...)
    {
        setPreservingInteractionHistory(false);
        throw;
    }
    setPreservingInteractionHistory(false);
}

void SPHDEM::resumeContinuation() noexcept { restoreSPHState(); }

void SPHDEM::setSPHParticleVTUFields(std::vector<SPHParticleVTUField> fields) { SPHParticleVTUFields_ = std::move(fields); }

void SPHDEM::validateExecutionMode(executionMode value) const
{
    switch (value)
    {
    case executionMode::CPU:
    case executionMode::GPU:
    case executionMode::Hybrid:
        return;
    }
    throw std::invalid_argument("Invalid execution mode.");
}

void SPHDEM::executionModeChanged(executionMode value)
{
    LSDEM::executionModeChanged(value);
    fluid_.particles_.setUseDevice(value != executionMode::CPU);
}

void SPHDEM::validateSystemConfiguration() const
{
#if !defined(FUNDEM_HAS_CUDA) || !FUNDEM_HAS_CUDA
    if (mode() != executionMode::CPU)
    {
        throw std::runtime_error("The selected SPHDEM execution mode requires a CUDA-enabled FunDEM build.");
    }
#endif
    if (!math::isFinite(fluid_.properties_.maximumVelocity_) || fluid_.properties_.maximumVelocity_ <= 0.0 || !math::isFinite(fluid_.properties_.soundSpeed_) || fluid_.properties_.soundSpeed_ <= 0.0)
    {
        throw std::invalid_argument("Invalid SPH maximum velocity or sound speed.");
    }
    if (fluid_.properties_.soundSpeed_ < execution::minimumSPHSoundSpeedToVelocityRatio * fluid_.properties_.maximumVelocity_)
    {
        throw std::invalid_argument("The SPH sound speed must be at least ten times the configured maximum fluid velocity.");
    }
    if (fluid_.particles_.hostSize() > 0 && fluid_.properties_.spacing_ <= 0.0)
    {
        throw std::logic_error("SPH properties have not been set.");
    }
}

void SPHDEM::initialize(cpu::mode)
{
    validateContactMaterials();
    initializeSPH(cpu::mode{});
    assembleForceAndTorque(0.0, cpu::mode{});
    virtualParticleCoupling_.resetKinematicsReference(virtualParticles_, LSParticles());
}

void SPHDEM::initialize(gpu::mode, cudaStream_t stream)
{
    initializeLSParticleDevice(stream);
    initializeSPHDevice(stream);
    assembleForceAndTorque(0.0, gpu::mode{}, stream);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    cuda::launchResetVirtualParticleKinematicsReference(virtualParticles_, LSParticles(), stream);
#endif
}

void SPHDEM::initialize(hybrid::mode, cudaStream_t stream)
{
    validateContactMaterials();
    initializeSPHDevice(stream);
    assembleForceAndTorque(0.0, cpu::mode{});
    virtualParticleCoupling_.resetKinematicsReference(virtualParticles_, LSParticles());
}

void SPHDEM::advanceCPU(Real timeStep) { advanceHostParticles(timeStep); }

void SPHDEM::advanceHybrid(Real timeStep) { advanceHostParticles(timeStep); }

void SPHDEM::requireCompletedSPHStep() const
{
    if (stepInProgress_)
        throw std::logic_error("The SPH step is incomplete. After a step fails, create a new solver from a valid state.");
}

void SPHDEM::advanceHostParticles(Real timeStep)
{
    requireCompletedSPHStep();
    stepInProgress_ = true;
    restoreSPHState();
    beforeLSParticleDrift(cpu::mode{});
    beginSPHInterval(gpuStream());
    // Sample the complete left endpoint with the NEW interval load installed.
    if (!SPHBoundaryStatic_)
        virtualParticleCoupling_.accumulateKinematics(virtualParticles_, LSParticles(), gravity(), timeStep);
    const Real halfTimeStep = 0.5 * timeStep;
    cpu::integrateVelocity(mutableLSParticles(), gravity(), halfTimeStep);
    cpu::integratePosition(mutableLSParticles(), timeStep);
    assembleForceAndTorque(timeStep, cpu::mode{});
    cpu::integrateVelocity(mutableLSParticles(), gravity(), halfTimeStep);
    ++stepState_.completedDEMSteps_;
    stepInProgress_ = false;
}

void SPHDEM::advanceGPU(Real timeStep)
{
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    const cudaStream_t stream = gpuStream();
    const Real halfTimeStep = 0.5 * timeStep;
    requireCompletedSPHStep();
    stepInProgress_ = true;
    restoreSPHState();
    beforeLSParticleDrift(gpu::mode{}, stream);
    beginSPHInterval(stream);
    if (!SPHBoundaryStatic_)
        cuda::launchAccumulateVirtualParticleKinematics(virtualParticles_, LSParticles(), gravity(), timeStep, stream,
                                                       virtualParticleCoupling_.devicePrescribedMotionMask());
    cuda::launchVelocityAndAngularVelocityIntegration(mutableLSParticles(), gravity(), halfTimeStep, stream);
    cuda::launchPositionAndOrientationIntegration(mutableLSParticles(), timeStep, stream);
    assembleForceAndTorque(timeStep, gpu::mode{}, stream);
    cuda::launchVelocityAndAngularVelocityIntegration(mutableLSParticles(), gravity(), halfTimeStep, stream);
    ++stepState_.completedDEMSteps_;
    stepInProgress_ = false;
#else
    (void)timeStep;
#endif
}

void SPHDEM::assembleForceAndTorque(Real historyTimeStep, cpu::mode)
{
    cpu::clearForceAndTorque(mutableLSParticles());
    calculateLSParticleForceAndTorque(historyTimeStep, cpu::mode{});
    addLSParticleExternalForceAndTorque(mutableLSParticles().host());
    virtualParticleCoupling_.captureBaseLoads(LSParticles());
    virtualParticleCoupling_.composeLoads(mutableLSParticles());
    finalizeLSParticleLoads(cpu::mode{});
}

void SPHDEM::assembleForceAndTorque(Real historyTimeStep, gpu::mode, cudaStream_t stream)
{
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    const int particleCount = static_cast<int>(LSParticles().deviceSize());
    if (particleCount > 0)
    {
        host_device_detail::checkCuda(cudaMemsetAsync(mutableLSParticles().device<rigidBody::forceField>(), 0, particleCount * sizeof(Vec3), stream), "cudaMemsetAsync LSParticle force");
        host_device_detail::checkCuda(cudaMemsetAsync(mutableLSParticles().device<rigidBody::torqueField>(), 0, particleCount * sizeof(Vec3), stream), "cudaMemsetAsync LSParticle torque");
    }
    calculateLSParticleForceAndTorque(historyTimeStep, gpu::mode{}, stream);
    addLSParticleExternalForceAndTorque(deviceFields(mutableLSParticles()), stream);
    auto& loads = virtualParticleCoupling_.ownerLoads();
    cuda::launchComposeSPHLoads(mutableLSParticles(), loads, stream, true);
    finalizeLSParticleLoads(gpu::mode{}, stream);
#else
    (void)historyTimeStep;
    (void)stream;
#endif
}

void SPHDEM::initializeSPHState()
{
    const int SPHParticleCount = static_cast<int>(fluid_.particles_.hostSize());
    const auto LSOwnerCount = LSParticles().hostSize();
    const int LSParticleCount = static_cast<int>(LSOwnerCount);
    virtualParticleCoupling_.setPrescribedMotionMask(prescribedLSMotionMask(), LSOwnerCount);
    SPHBoundaryStatic_ =
        !SPHBoundaryMotionExpected_ && std::all_of(LSParticles().host().begin(),
                                                   LSParticles().host().end(),
                                                   [](const LSParticle& value) { return value.inverseMass() == 0.0 && value.velocity() == Vec3::zero() && value.angularVelocity() == Vec3::zero(); });
    outputSnapshot_ = {};
    stepState_.resetProgress();
    stepState_.neighborSearchRadius_ = 2.0 * fluid_.properties_.smoothingLength_;
    auto& particleHost = fluid_.particles_.host();
    if (!initialSPHStateRestored_)
    {
        for (SPHParticle& value : particleHost)
            value.setConstrained(false);
        applySPHParticleConstraints(time(), false, cpu::mode{});
        cpu::initializeSPHParticles(fluid_.particles_, fluid_.properties_.referenceDensity_, fluid_.properties_.soundSpeed_);
    }

    if (SPHParticleCount > 0)
    {
        for (const LSParticle& boundary : LSParticles().host())
        {
            const Real boundarySpacing = 1.0 / boundary.gridNodeInverseSpacing();
            if (boundarySpacing > fluid_.properties_.smoothingLength_ && !math::nearlyEqual(boundarySpacing, fluid_.properties_.smoothingLength_))
            {
                throw std::invalid_argument("An SPH boundary level-set grid is coarser than the smoothing length. Refine the boundary geometry grid.");
            }
        }
    }

    auto& samples = virtualParticles_.host();
    // Every accepted owner has at least one sample, and new owners are appended.
    // This ordered prefix is the sampling record; local geometry survives runtime edits.
    const int firstLSParticleIndex = samples.empty() ? 0 : samples.back().ownerLSParticleIndex() + 1;
    if (firstLSParticleIndex > LSParticleCount)
        throw std::logic_error("The virtual-particle owner prefix does not match the LS particle population.");
    const std::size_t retainedCount = samples.size();
    try
    {
        appendVirtualParticles(samples, fluid_.particles_, LSParticles(), fluid_.properties_.spacing_, 2.0 * fluid_.properties_.smoothingLength_, firstLSParticleIndex);
    }
    catch (...)
    {
        samples.resize(retainedCount);
        throw;
    }
    if (mode() == executionMode::GPU)
    {
        virtualParticleCoupling_.reset();
        // Refresh retained host poses before evaluating world-space boundary quadrature.
        for (virtualParticle& sample : samples)
        {
            const LSParticle& owner = LSParticles().host()[sample.ownerLSParticleIndex()];
            Vec3 position;
            Vec3 normal;
            execution::calculateVirtualParticlePositionAndNormal(position, normal, sample.localPosition(), sample.localNormal(), owner.position(), owner.orientation());
            sample.setPosition(position);
            sample.setNormal(normal);
        }
    }
    else
    {
        virtualParticleCoupling_.initialize(virtualParticles_, LSParticles(), gravity());
    }
    updateSPHBoundary(true, cpu::mode{});
}

void SPHDEM::initializeSPH(cpu::mode)
{
    initializeSPHState();
    const Real supportRadius = fluid_.properties_.smoothingLength_ > math::defaultTolerance ? 2.0 * fluid_.properties_.smoothingLength_ : math::norm(maximumBoundary() - minimumBoundary());
    const Vec3 boundaryPadding{supportRadius, supportRadius, supportRadius};
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);

    stepState_.neighborSearchRadius_ = supportRadius;
    neighborhood_.buildHost(fluid_.particles_, virtualParticles_, minimumBoundary() - boundaryPadding, maximumBoundary() + boundaryPadding, supportRadius, supportRadius, SPHPeriodicDomain_);
    cpu::updateSPHPriorForceAndBoundaryForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    cpu::updateSPHPressureForceAndBoundaryForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    updateSPHAcousticTimeStep(cpu::mode{});
    updateSPHAdvectionTimeStep();
    virtualParticleCoupling_.collectForceAndTorque(virtualParticles_, LSParticles());
    initialSPHStateRestored_ = false;
}

void SPHDEM::beginSPHInterval(cudaStream_t stream)
{
    if (stepState_.couplingActive())
        return;

    const auto previousCount = fluid_.particles_.hostSize();
    const int plannedSteps = stepState_.acoustic_.interval_;
    const int steps = prepareSPHSources(time(), plannedSteps);
    const auto currentCount = fluid_.particles_.hostSize();
    if (steps < 1 || steps > plannedSteps || currentCount < previousCount ||
        currentCount > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::logic_error("An SPH source produced an invalid interval or particle count.");
    if (currentCount > previousCount)
    {
        if (fluid_.properties_.spacing_ <= 0.0)
            throw std::logic_error("Set the SPH properties before emitting fluid particles.");
        if (previousCount == 0 && LSParticles().hostSize() > 0)
            throw std::logic_error("Seed an SPH fluid particle before initialization when LS boundaries are present.");
        invalidateSPHAdvection();
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        if (mode() != executionMode::CPU)
        {
            fluid_.particles_.appendHostToDevice(stream);
            const Real support = 2.0 * fluid_.properties_.smoothingLength_;
            setSPHSpatialGrid(neighborhood_.fluidGrid(), fluid_.particles_, support, minimumBoundary(), maximumBoundary(), SPHPeriodicDomain_, stream);
        }
#else
        (void)stream;
#endif
    }
    const Real interval = steps * timeStep();
    if (mode() == executionMode::CPU)
        advanceCouplingInterval(interval, cpu::mode{});
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    else
        advanceDeviceCouplingInterval(interval, stream);

    if (mode() == executionMode::GPU)
    {
        cuda::launchComposeSPHLoads(mutableLSParticles(), virtualParticleCoupling_.ownerLoads(), stream);
        finalizeLSParticleLoads(gpu::mode{}, stream);
    }
    else
#endif
    {
        // Compose the accepted base with the refreshed hydraulic force and
        // world torque before the first kick of the new acoustic interval.
        virtualParticleCoupling_.composeLoads(mutableLSParticles());
        finalizeLSParticleLoads(cpu::mode{});
    }
    stepState_.couplingDEMSteps_ = steps;
    stepState_.completedDEMSteps_ = 0;
}

void SPHDEM::beginOutputSnapshot()
{
    // solve() may already retain the synchronized host view for continuation.
    if (outputSnapshot_.use_ == SnapshotUse::None)
        captureSPHState(gpuStream(), SnapshotUse::Observation);
}

void SPHDEM::endOutputSnapshot()
{
    if (outputSnapshot_.use_ == SnapshotUse::Observation)
        restoreSPHState();
}

void SPHDEM::beginSolveCompletionSnapshot()
{
    if (outputSnapshot_.use_ == SnapshotUse::None)
        captureSPHState(gpuStream(), SnapshotUse::Retained);
}

void SPHDEM::captureSPHState(cudaStream_t stream, SnapshotUse use)
{
    requireCompletedSPHStep();
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    if (mode() != executionMode::CPU)
    {
        LSDEM::copySystemDeviceToHost(stream);
        fluid_.particles_.copyDeviceToHostAsync(stream);
        if (mode() == executionMode::GPU)
            virtualParticles_.copyDeviceToHostAsync(stream);
        else
        {
            // Hybrid retains wall kinematics and the previous sample velocity on the host.
            virtualParticles_.copyDeviceFieldToHostAsync<pointMass::forceField>(stream);
            virtualParticles_.copyDeviceFieldToHostAsync<virtualParticle::priorForceField>(stream);
            virtualParticles_.copyDeviceFieldToHostAsync<virtualParticle::volumeField>(stream);
        }
        if (stepState_.couplingActive())
            stepState_.intervalStart_.copyDeviceToHostAsync(stream);
        host_device_detail::synchronize(stream);
    }
#else
    (void)stream;
#endif
    outputSnapshot_.SPHParticles_ = fluid_.particles_.host();
    outputSnapshot_.virtualParticles_ = virtualParticles_.host();
    outputSnapshot_.use_ = use;

    if (stepState_.couplingActive())
    {
        const Real duration = stepState_.couplingDEMSteps_ * timeStep();
        const Real fraction = Real(stepState_.completedDEMSteps_) / stepState_.couplingDEMSteps_;
        const auto& start = stepState_.intervalStart_.host();
        const auto& end = outputSnapshot_.SPHParticles_;
        auto& visible = fluid_.particles_.host();
        // DKD continuous output: linear endpoint blend minus the constant-
        // acceleration curvature. No fluid force or integration is repeated.
        const int particleCount = static_cast<int>(visible.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= cpu::parallelParticleThreshold)
#endif
        for (int index = 0; index < particleCount; ++index)
        {
            SPHParticle& value = visible[index];
            const auto& a = start[index];
            const SPHParticle& b = end[index];
            value.setPosition((1.0 - fraction) * a.position_ + fraction * b.position() - 0.5 * duration * fraction * (1.0 - fraction) * (b.velocity() - a.velocity_));
            value.setVelocity((1.0 - fraction) * a.velocity_ + fraction * b.velocity());
            value.setDensity((1.0 - fraction) * a.density_ + fraction * b.density());
            value.setPressure(execution::computePressureFromDensity(value.density(), fluid_.properties_.referenceDensity_, fluid_.properties_.soundSpeed_));
            value.setDensityRate((b.density() - a.density_) / duration);
        }
    }
    // Prescribed fields must match the reversible current-time host view.
    applySPHParticleConstraints(time(), false, cpu::mode{});
    if (!SPHBoundaryStatic_ && mode() != executionMode::GPU)
        virtualParticleCoupling_.prepareKinematics(virtualParticles_, LSParticles(), gravity(), stepState_.completedDEMSteps_);
    for (virtualParticle& value : virtualParticles_.host())
    {
        const int ownerIndex = value.ownerLSParticleIndex();
        const LSParticle& owner = LSParticles().host()[ownerIndex];
        Vec3 position;
        Vec3 normal;
        execution::calculateVirtualParticlePositionAndNormal(position, normal, value.localPosition(), value.localNormal(), owner.position(), owner.orientation());
        value.setPosition(position);
        value.setNormal(normal);
        value.setVelocity(owner.velocity() + math::cross(owner.angularVelocity(), position - owner.position()));
        if (!SPHBoundaryStatic_ && mode() == executionMode::GPU)
        {
            if (stepState_.completedDEMSteps_ > 0)
                value.setAcceleration(value.acceleration() / Real(stepState_.completedDEMSteps_));
            else
            {
                Vec3 velocity = Vec3::zero();
                Vec3 acceleration = Vec3::zero();
                const Real boundaryInverseMass = virtualParticleCoupling_.isMotionPrescribed(ownerIndex) ? 0.0 : owner.inverseMass();
                execution::accumulateVirtualParticleVelocityAndAcceleration(velocity,
                                                                            acceleration,
                                                                            value.localPosition(),
                                                                            owner.orientation(),
                                                                            owner.velocity(),
                                                                            owner.angularVelocity(),
                                                                            owner.force(),
                                                                            owner.torque(),
                                                                            boundaryInverseMass,
                                                                            owner.inertiaTensor(),
                                                                            owner.inverseInertiaTensor(),
                                                                            gravity());
                value.setAcceleration(acceleration);
            }
        }
    }
    // Only this reversible Host view follows the visible wall pose. Never
    // invalidate the real search phase or alter device loads from observation.
    updateSPHBoundary(false, cpu::mode{});
}

void SPHDEM::restoreSPHState() noexcept
{
    if (outputSnapshot_.use_ == SnapshotUse::None)
    {
        return;
    }

    fluid_.particles_.host().swap(outputSnapshot_.SPHParticles_);
    virtualParticles_.host().swap(outputSnapshot_.virtualParticles_);
    outputSnapshot_.use_ = SnapshotUse::None;
}

void SPHDEM::writeSystemVTU(int frameIndex)
{
    LSDEM::writeSystemVTU(frameIndex);
    if (fluid_.particles_.hostSize() > 0)
        makeSPHParticleVTUWriter(makeVTUFileName("particle", "SPHParticle", frameIndex), fluid_.particles_, gravity(), SPHParticleVTUFields_).write(vtuOutputFormat());
}

double SPHDEM::systemDeviceMemoryGB() const noexcept
{
    return LSDEM::systemDeviceMemoryGB() + fluid_.particles_.deviceMemoryGB() + stepState_.intervalStart_.deviceMemoryGB() + virtualParticles_.deviceMemoryGB() +
           neighborhood_.deviceMemoryGB() +
           virtualParticleCoupling_.deviceMemoryGB();
}

void SPHDEM::prepareSPHAdvectionStep(cpu::mode)
{
    updateSPHNeighborSearchRadius(cpu::calculateBoundaryMotionStatistics(virtualParticles_));
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    invalidateSPHNeighborhood();
    ensureSPHNeighborhood(cpu::mode{}, false);
    cpu::updateSPHFreeSurface(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    cpu::reinitializeSPHDensity(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    cpu::updateSPHPriorForceAndBoundaryForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
}

void SPHDEM::updateSPHNeighborSearchRadius(const BoundaryMotionStatistics& boundaryStatistics)
{
    if (boundaryStatistics.invalidValueCount_ > 0)
    {
        throw std::runtime_error("The SPH boundary contains a non-finite velocity or acceleration.");
    }

    const Real fluidVelocityScale = std::max(stepState_.statistics_.maximumVelocity_, fluid_.properties_.maximumVelocity_);
    const Real timeHorizon = stepState_.advection_.timeStep_ > 0.0 ? stepState_.advection_.timeStep_ : stepState_.acoustic_.timeStep_;
    const Real fluidSearchBuffer = 2.0 * fluidVelocityScale * timeHorizon + stepState_.statistics_.maximumAcceleration_ * timeHorizon * timeHorizon;
    const Real boundarySearchBuffer = (fluidVelocityScale + boundaryStatistics.maximumVelocity_) * timeHorizon +
                                      0.5 * (stepState_.statistics_.maximumAcceleration_ + boundaryStatistics.maximumAcceleration_) * timeHorizon * timeHorizon;
    const Real searchBuffer = std::max(fluidSearchBuffer, boundarySearchBuffer);
    stepState_.neighborSearchRadius_ = 2.0 * fluid_.properties_.smoothingLength_ + searchBuffer;
}

void SPHDEM::ensureSPHNeighborhood(cpu::mode, bool checkBoundary)
{
    const Real supportRadius = 2.0 * fluid_.properties_.smoothingLength_;
    const Real skin = std::max(Real{0.0}, stepState_.neighborSearchRadius_ - supportRadius);
    if (!neighborhood_.needsRebuild(fluid_.particles_, virtualParticles_, skin, checkBoundary))
        return;
    const Vec3 padding{supportRadius, supportRadius, supportRadius};
    neighborhood_.buildHost(fluid_.particles_, virtualParticles_, minimumBoundary() - padding, maximumBoundary() + padding, supportRadius, stepState_.neighborSearchRadius_, SPHPeriodicDomain_);
}

template <bool Host>
void SPHDEM::advanceSPH(Real interval, cudaStream_t stream)
{
    if (fluid_.particles_.hostSize() == 0)
        return;

#if !defined(FUNDEM_HAS_CUDA) || !FUNDEM_HAS_CUDA
    (void)stream;
#endif
    const Real start = time();
    const auto applyConstraints = [&](Real representedTime, bool acceptedStart)
    {
        if constexpr (Host)
            applySPHParticleConstraints(representedTime, acceptedStart, cpu::mode{});
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        else
            applySPHParticleConstraints(representedTime, acceptedStart, gpu::mode{}, stream);
#endif
    };
    const auto ensureNeighborhood = [&](bool checkBoundary)
    {
        if constexpr (Host)
            ensureSPHNeighborhood(cpu::mode{}, checkBoundary);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        else
            ensureSPHNeighborhood(gpu::mode{}, stream, checkBoundary);
#endif
    };

    if (!SPHBoundaryStatic_)
    {
        bool changed = false;
        if constexpr (Host)
            changed = updateSPHBoundary(false, cpu::mode{});
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        else
            changed = updateSPHBoundary(gpu::mode{}, stream);
#endif
        if (changed)
            invalidateSPHAdvection();
    }
    applyConstraints(start, true);
    const bool startsAdvection = stepState_.timeInAdvectionStep_ <= math::defaultTolerance;
    if constexpr (Host)
    {
        if (startsAdvection)
            prepareSPHAdvectionStep(cpu::mode{});
        const auto& particles = fluid_.particles_.host();
        auto& startState = stepState_.intervalStart_.host();
        startState.resize(particles.size());
        std::transform(particles.begin(), particles.end(), startState.begin(), [](const SPHParticle& particle)
        {
            return IntervalStartSample{particle.position(), particle.velocity(), particle.density()};
        });
    }
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    else
    {
        if (startsAdvection)
            prepareSPHAdvectionStep(gpu::mode{}, stream);
        const auto count = fluid_.particles_.deviceSize();
        stepState_.intervalStart_.resizeDevice(count);
        if (count > 0)
        {
            const auto copyField = [count, stream](auto* destination, const auto* source)
            {
                host_device_detail::checkCuda(cudaMemcpyAsync(destination, source, count * sizeof(*source), cudaMemcpyDeviceToDevice, stream),
                                               "copy SPH acoustic-start field");
            };
            copyField(stepState_.intervalStart_.device<IntervalStartSample::positionField>(), fluid_.particles_.device<pointMass::positionField>());
            copyField(stepState_.intervalStart_.device<IntervalStartSample::velocityField>(), fluid_.particles_.device<pointMass::velocityField>());
            copyField(stepState_.intervalStart_.device<IntervalStartSample::densityField>(), fluid_.particles_.device<SPHParticle::densityField>());
        }
    }
#endif

    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    const Real halfStep = 0.5 * interval;
    const auto updateDensity = [&]
    {
        if constexpr (Host)
            cpu::updateSPHDensity(neighborhood_, fluid_.particles_, virtualParticles_, parameters, halfStep);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        else
            cuda::launchUpdateSPHDensity(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(), neighborhood_.wallGrid().device(),
                                         parameters, stepState_.neighborSearchRadius_, halfStep, stream);
#endif
    };
    const auto drift = [&]
    {
        if constexpr (Host)
            cpu::integrateSPHPosition(fluid_.particles_, halfStep);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        else
            cuda::launchIntegrateSPHPosition(fluid_.particles_, halfStep, stream);
#endif
    };
    // A fresh advection search already captured the acoustic-start positions.
    if (!startsAdvection)
        ensureNeighborhood(!SPHBoundaryStatic_);
    updateDensity();
    // Wall poses stay fixed during both fluid half-drifts.
    drift();
    ensureNeighborhood(false);
    if constexpr (Host)
    {
        cpu::updateSPHPressureForceAndBoundaryForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
        cpu::integrateSPHVelocity(fluid_.particles_, gravity(), interval);
    }
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    else
    {
        cuda::launchUpdateSPHPressureForceAndBoundaryForce(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(),
                                                          neighborhood_.wallGrid().device(), parameters, stepState_.neighborSearchRadius_, stream);
        cuda::launchIntegrateSPHVelocity(fluid_.particles_, gravity(), interval, stream);
    }
#endif
    applyConstraints(start + halfStep, false);
    drift();
    ensureNeighborhood(false);
    updateDensity();

    applyConstraints(start + interval, false);
    const bool advectionCompleted = stepState_.advanceAdvectionPhase(interval);
    if constexpr (Host)
        updateSPHAcousticTimeStep(cpu::mode{});
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    else
        updateSPHAcousticTimeStep(gpu::mode{}, stream);
#endif
    if (advectionCompleted)
        updateSPHAdvectionTimeStep();
}

void SPHDEM::advanceCouplingInterval(Real interval, cpu::mode)
{
    if (!SPHBoundaryStatic_)
    {
        virtualParticleCoupling_.prepareKinematics(virtualParticles_, LSParticles(), gravity(), stepState_.completedDEMSteps_);
    }
    advanceSPH<true>(interval);
    virtualParticleCoupling_.collectForceAndTorque(virtualParticles_, LSParticles());
    virtualParticleCoupling_.clearKinematics();
}

void SPHDEM::updateSPHAcousticTimeStep(cpu::mode)
{
    const auto statistics =
        fluid_.particles_.hostSize() > 0 && fluid_.properties_.smoothingLength_ > math::defaultTolerance ? cpu::calculateFluidStateStatistics(fluid_.particles_, gravity()) : FluidStateStatistics{};
    updateSPHAcousticTimeStep(statistics);
}

void SPHDEM::updateSPHAcousticTimeStep(const FluidStateStatistics& statistics)
{
    if (fluid_.particles_.hostSize() == 0 || fluid_.properties_.smoothingLength_ <= math::defaultTolerance)
    {
        stepState_.acoustic_ = {timeStep(), timeStep(), 1};
        stepState_.statistics_ = {};
        return;
    }

    if (statistics.invalidValueCount_ > 0)
    {
        throw std::runtime_error("The SPH state contains a non-finite velocity, acceleration or density.");
    }
    const Real minimumDensity = execution::minimumSPHDensityRatio * fluid_.properties_.referenceDensity_;
    const Real maximumDensity = execution::maximumSPHDensityRatio * fluid_.properties_.referenceDensity_;
    if (statistics.minimumDensity_ < minimumDensity || statistics.maximumDensity_ > maximumDensity)
    {
        throw std::runtime_error("The SPH density left the admissible weakly-compressible range. Reduce the time step or increase the sound speed.");
    }

    stepState_.statistics_ = statistics;
    stepState_.acoustic_.limit_ = execution::calculateSPHAcousticTimeStep(fluid_.properties_.smoothingLength_, fluid_.properties_.soundSpeed_, stepState_.statistics_.maximumVelocity_);
    if (!math::isFinite(stepState_.acoustic_.limit_) || stepState_.acoustic_.limit_ <= 0.0)
    {
        throw std::runtime_error("Failed to calculate a finite positive SPH acoustic time-step limit.");
    }

    Real maximumSPHTimeStep = stepState_.acoustic_.limit_;
    if (stepState_.timeInAdvectionStep_ > math::defaultTolerance)
    {
        const Real remainingAdvectionTime = stepState_.advection_.timeStep_ - stepState_.timeInAdvectionStep_;
        maximumSPHTimeStep = remainingAdvectionTime < maximumSPHTimeStep ? remainingAdvectionTime : maximumSPHTimeStep;
    }
    setSPHAcousticTimeStepFromLimit(maximumSPHTimeStep);
}

void SPHDEM::updateSPHAdvectionTimeStep()
{
    if (fluid_.particles_.hostSize() == 0 || fluid_.properties_.smoothingLength_ <= math::defaultTolerance)
    {
        stepState_.advection_.limit_ = timeStep();
        stepState_.advection_.timeStep_ = timeStep();
        stepState_.timeInAdvectionStep_ = 0.0;
        stepState_.advection_.interval_ = 1;
        return;
    }

    stepState_.advection_.limit_ = execution::calculateSPHAdvectionTimeStepFromLimits(fluid_.properties_.smoothingLength_,
                                                                                         fluid_.properties_.viscousTimeScale(),
                                                                                         stepState_.statistics_.maximumVelocity_,
                                                                                         stepState_.statistics_.maximumAcceleration_,
                                                                                         fluid_.properties_.maximumVelocity_);
    if (!math::isFinite(stepState_.advection_.limit_) || stepState_.advection_.limit_ <= 0.0)
    {
        throw std::runtime_error("Failed to calculate a finite positive SPH advection time-step limit.");
    }

    const Real maximumSPHTimeStep = stepState_.advection_.limit_ < stepState_.acoustic_.limit_ ? stepState_.advection_.limit_ : stepState_.acoustic_.limit_;
    setSPHAcousticTimeStepFromLimit(maximumSPHTimeStep);
    const Real maximumAdvectionStepInterval = std::floor(stepState_.advection_.limit_ / stepState_.acoustic_.timeStep_ + math::defaultTolerance);
    stepState_.advection_.interval_ = static_cast<int>(std::clamp(maximumAdvectionStepInterval, Real{1.0}, Real{std::numeric_limits<int>::max()}));
    stepState_.advection_.timeStep_ = stepState_.advection_.interval_ * stepState_.acoustic_.timeStep_;
}

void SPHDEM::setSPHAcousticTimeStepFromLimit(Real maximumTimeStep)
{
    const Real DEMTimeStep = timeStep();
    // Use relative slack: an absolute tolerance in seconds can exceed a small stability limit.
    if (DEMTimeStep > maximumTimeStep && DEMTimeStep - maximumTimeStep > math::defaultTolerance * maximumTimeStep)
    {
        throw std::runtime_error("The DEM time step exceeds the SPH acoustic or advection stability limit. Reduce the DEM time step.");
    }
    const Real maximumStepInterval = std::floor(maximumTimeStep / DEMTimeStep + math::defaultTolerance);
    stepState_.acoustic_.interval_ = static_cast<int>(std::clamp(maximumStepInterval, Real{1.0}, Real{std::numeric_limits<int>::max()}));
    stepState_.acoustic_.timeStep_ = stepState_.acoustic_.interval_ * DEMTimeStep;
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA

void SPHDEM::initializeSPHDevice(cudaStream_t stream)
{
    initializeSPHState();
    fluid_.particles_.copyHostToDeviceAsync(stream);
    virtualParticles_.copyHostToDeviceAsync(stream);

    const Real supportRadius = fluid_.properties_.smoothingLength_ > math::defaultTolerance ? 2.0 * fluid_.properties_.smoothingLength_ : math::norm(maximumBoundary() - minimumBoundary());
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    setSPHSpatialGrid(neighborhood_.fluidGrid(), fluid_.particles_, supportRadius, minimumBoundary(), maximumBoundary(), SPHPeriodicDomain_, stream);
    setSPHSpatialGrid(neighborhood_.wallGrid(), virtualParticles_, supportRadius, minimumBoundary(), maximumBoundary(), SPHPeriodicDomain_, stream);

    stepState_.neighborSearchRadius_ = supportRadius;
    if (LSParticles().usesDevice())
    {
        virtualParticleCoupling_.uploadPrescribedMotionMask(stream);
        cuda::launchPrepareVirtualParticleKinematics(virtualParticles_, LSParticles(), gravity(), 0, stream,
                                                    virtualParticleCoupling_.devicePrescribedMotionMask());
    }
    cuda::launchBuildSPHSpatialGrid(neighborhood_.fluidGrid(), fluid_.particles_, SPHPeriodicDomain_, stream);
    cuda::launchBuildVirtualParticleSpatialGrid(neighborhood_.wallGrid(), virtualParticles_, SPHPeriodicDomain_, stream);
    cuda::launchUpdateSPHPriorForceAndBoundaryForce(fluid_.particles_,
                                                    virtualParticles_,
                                                    neighborhood_.fluidGrid().device(),
                                                    neighborhood_.wallGrid().device(),
                                                    parameters,
                                                    stepState_.neighborSearchRadius_,
                                                    stream);
    cuda::launchUpdateSPHPressureForceAndBoundaryForce(fluid_.particles_,
                                                       virtualParticles_,
                                                       neighborhood_.fluidGrid().device(),
                                                       neighborhood_.wallGrid().device(),
                                                       parameters,
                                                       stepState_.neighborSearchRadius_,
                                                       stream);
    cuda::launchClearVirtualParticleKinematics(virtualParticles_, stream);
    updateSPHAcousticTimeStep(gpu::mode{}, stream);
    updateSPHAdvectionTimeStep();
    if (LSParticles().usesDevice())
    {
        cuda::launchCollectSPHHydraulicLoads(virtualParticles_, LSParticles(), virtualParticleCoupling_.ownerLoads(), stream);
    }
    else
    {
        virtualParticleCoupling_.copyForceAndTorqueFromDevice(virtualParticles_, LSParticles(), stream);
    }
    initialSPHStateRestored_ = false;
}

void SPHDEM::prepareSPHAdvectionStep(gpu::mode, cudaStream_t stream)
{
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    updateSPHNeighborSearchRadius(cuda::calculateBoundaryMotionStatistics(virtualParticles_, stream));

    invalidateSPHNeighborhood();
    ensureSPHNeighborhood(gpu::mode{}, stream, false);
    cuda::launchUpdateSPHFreeSurface(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(), neighborhood_.wallGrid().device(), parameters, stepState_.neighborSearchRadius_, stream);
    cuda::launchReinitializeSPHDensity(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(), neighborhood_.wallGrid().device(), parameters, stepState_.neighborSearchRadius_, stream);
    cuda::launchUpdateSPHPriorForceAndBoundaryForce(fluid_.particles_,
                                                    virtualParticles_,
                                                    neighborhood_.fluidGrid().device(),
                                                    neighborhood_.wallGrid().device(),
                                                    parameters,
                                                    stepState_.neighborSearchRadius_,
                                                    stream);
}

void SPHDEM::ensureSPHNeighborhood(gpu::mode, cudaStream_t stream, bool checkBoundary)
{
    const Real skin = std::max(Real{0.0}, stepState_.neighborSearchRadius_ - 2.0 * fluid_.properties_.smoothingLength_);
    if (neighborhood_.valid())
    {
        const Real displacement = cuda::maximumSPHNeighborDisplacementSquared(fluid_.particles_, virtualParticles_, neighborhood_.positions(), stream, checkBoundary);
        if (!math::isFinite(displacement))
            throw std::runtime_error("Non-finite SPH position while checking the neighborhood displacement.");
        if (!neighborhood_.exceedsSkin(displacement, skin))
            return;
    }
    cuda::launchBuildSPHSpatialGrid(neighborhood_.fluidGrid(), fluid_.particles_, SPHPeriodicDomain_, stream);
    cuda::launchBuildVirtualParticleSpatialGrid(neighborhood_.wallGrid(), virtualParticles_, SPHPeriodicDomain_, stream);
    neighborhood_.captureDevice(fluid_.particles_, virtualParticles_, stream);
}

void SPHDEM::advanceDeviceCouplingInterval(Real interval, cudaStream_t stream)
{
    const bool deviceSolids = LSParticles().usesDevice();
    if (!SPHBoundaryStatic_)
    {
        if (deviceSolids)
            cuda::launchPrepareVirtualParticleKinematics(virtualParticles_, LSParticles(), gravity(), stepState_.completedDEMSteps_, stream,
                                                        virtualParticleCoupling_.devicePrescribedMotionMask());
        else
            virtualParticleCoupling_.prepareDeviceKinematics(virtualParticles_, LSParticles(), gravity(), stepState_.completedDEMSteps_, stream);
    }

    advanceSPH<false>(interval, stream);

    if (deviceSolids)
    {
        cuda::launchCollectSPHHydraulicLoads(virtualParticles_, LSParticles(), virtualParticleCoupling_.ownerLoads(), stream);
        if (!SPHBoundaryStatic_)
            cuda::launchClearVirtualParticleKinematics(virtualParticles_, stream);
    }
    else
    {
        virtualParticleCoupling_.copyForceAndTorqueFromDevice(virtualParticles_, LSParticles(), stream);
        virtualParticleCoupling_.clearKinematics();
    }
}

void SPHDEM::updateSPHAcousticTimeStep(gpu::mode, cudaStream_t stream)
{
    const auto statistics =
        fluid_.particles_.hostSize() > 0 && fluid_.properties_.smoothingLength_ > math::defaultTolerance ? cuda::calculateFluidStateStatistics(fluid_.particles_, gravity(), stream) : FluidStateStatistics{};
    updateSPHAcousticTimeStep(statistics);
}

void SPHDEM::copySystemDeviceToHost(cudaStream_t stream)
{
    if (outputSnapshot_.use_ == SnapshotUse::None)
        captureSPHState(stream, SnapshotUse::Retained);
    else
        LSDEM::copySystemDeviceToHost(stream);
}

#else

void SPHDEM::initializeSPHDevice(cudaStream_t) { throw std::runtime_error("The SPH GPU backend is unavailable in this FunDEM build."); }
void SPHDEM::copySystemDeviceToHost(cudaStream_t) {}

#endif

} // namespace fundem
