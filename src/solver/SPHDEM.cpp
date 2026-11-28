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
                            const LSParticleContainer& LSParticles,
                            math::Real samplingSpacing,
                            math::Real boundaryBand,
                            int firstLSParticleIndex)
{
    if (samplingSpacing <= 0.0)
    {
        return;
    }

    const math::Real samplingVolume = samplingSpacing * samplingSpacing * samplingSpacing;
    const auto& LSParticleHost = LSParticles.host();
    for (int particleIndex = firstLSParticleIndex; particleIndex < static_cast<int>(LSParticleHost.size()); ++particleIndex)
    {
        const std::size_t firstVirtualParticleIndex = virtualParticles.size();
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
        // The fixed world lattice uses the same cell centers as SPH blocks.
        const auto minimumX = checkedIndex(std::ceil(worldMinimum.x / samplingSpacing - 0.5));
        const auto minimumY = checkedIndex(std::ceil(worldMinimum.y / samplingSpacing - 0.5));
        const auto minimumZ = checkedIndex(std::ceil(worldMinimum.z / samplingSpacing - 0.5));
        const auto maximumX = checkedIndex(std::floor(worldMaximum.x / samplingSpacing - 0.5));
        const auto maximumY = checkedIndex(std::floor(worldMaximum.y / samplingSpacing - 0.5));
        const auto maximumZ = checkedIndex(std::floor(worldMaximum.z / samplingSpacing - 0.5));
        for (auto z = minimumZ; z <= maximumZ; ++z)
        {
            for (auto y = minimumY; y <= maximumY; ++y)
            {
                for (auto x = minimumX; x <= maximumX; ++x)
                {
                    const math::Vec3 worldPosition = samplingSpacing * math::Vec3{math::Real(x) + 0.5, math::Real(y) + 0.5, math::Real(z) + 0.5};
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
        if (virtualParticles.size() == firstVirtualParticleIndex)
            throw std::invalid_argument("Every SPH boundary LSParticle must generate at least one virtual particle inside the two-smoothing-length boundary band.");
    }
}

} // namespace

SPHDEM::SPHDEM(int device) : LSDEM(device) {}

SPHDEM::SPHDEM(executionMode mode, int device) : LSDEM(device) { setExecutionMode(mode); }

SPHDEM::~SPHDEM() = default;

int SPHDEM::stepsUntilSynchronized() const noexcept
{
    return std::max(0, stepState_.couplingDEMSteps_ - stepState_.completedDEMSteps_);
}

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
    SPHDEM::invalidateDeferredState();
    initialSPHStateRestored_ = true;
}

std::vector<int> SPHDEM::removeLSParticles(const std::vector<int>& indices)
{
    const auto map = LSDEM::removeLSParticles(indices);
    if (indices.empty())
        return map;
    auto& virtualParticleHost = virtualParticles_.host();
    virtualParticleHost.erase(std::remove_if(virtualParticleHost.begin(),
                                 virtualParticleHost.end(),
                                 [&](virtualParticle& wallParticle)
                                 {
                                     const int owner = map[wallParticle.ownerLSParticleIndex()];
                                     if (owner < 0)
                                         return true;
                                     wallParticle.*virtualParticle::ownerLSParticleIndexField::member = owner;
                                     return false;
                                 }),
                  virtualParticleHost.end());
    boundaryMotion_.reset();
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
    const Real spacing = fluid_.properties_.spacing_;
    if (spacing <= 0.0)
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

    const Vec3 firstCell{std::round(blockMinimum.x / spacing), std::round(blockMinimum.y / spacing),
                         std::round(blockMinimum.z / spacing)};
    std::vector<SPHParticle> particles;
    particles.reserve(blockSize);
    for (int z = 0; z < particleCount.z; ++z)
    {
        for (int y = 0; y < particleCount.y; ++y)
        {
            for (int x = 0; x < particleCount.x; ++x)
            {
                const Vec3 position = spacing * Vec3{firstCell.x + Real(x) + 0.5, firstCell.y + Real(y) + 0.5, firstCell.z + Real(z) + 0.5};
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
    neighborhood_.invalidate();
    outputSnapshot_ = {};
    stepState_ = {};
}

void SPHDEM::commitDeferredStateForMutation()
{
    if (outputSnapshot_.use_ == SnapshotUse::None)
        captureSPHState(gpuStream(), SnapshotUse::Retained);
    // The edited host state is uploaded by the next device initialization.
    SPHDEM::invalidateDeferredState();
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
            if (mode() == executionMode::GPU)
                initializeLSParticleDevice(gpuStream());
            initializeSPH(gpu::mode{}, gpuStream());
        }

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        if (mode() == executionMode::GPU)
        {
            // Re-evaluate current Contact/Bond loads on the host with history frozen.
            cpu::clearForceAndTorque(mutableLSParticles());
            calculateLSParticleForceAndTorque(0.0, cpu::mode{});
            auto& particles = mutableLSParticles();
            const auto stream = gpuStream();
            particles.copyHostFieldToDeviceAsync<rigidBody::positionField>(stream);
            particles.copyHostFieldToDeviceAsync<rigidBody::orientationField>(stream);
            particles.copyHostFieldToDeviceAsync<rigidBody::velocityField>(stream);
            particles.copyHostFieldToDeviceAsync<rigidBody::angularVelocityField>(stream);
            particles.copyHostFieldToDeviceAsync<rigidBody::forceField>(stream);
            particles.copyHostFieldToDeviceAsync<rigidBody::torqueField>(stream);
            mutableLSParticleInteractions().refreshLevelSetDevice(particles, stream);
            cuda::launchAddSPHForceAndTorque(particles, hydraulicLoads_, stream);
            addLSParticleExternalForceAndTorque(deviceFields(particles), stream);
            host_device_detail::synchronize(stream);
        }
        else
#endif
            assembleForceAndTorque(0.0, cpu::mode{});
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
}

void SPHDEM::initialize(gpu::mode, cudaStream_t stream)
{
    initializeLSParticleDevice(stream);
    initializeSPH(gpu::mode{}, stream);
    assembleForceAndTorque(0.0, gpu::mode{}, stream);
}

void SPHDEM::initialize(hybrid::mode, cudaStream_t stream)
{
    validateContactMaterials();
    initializeSPH(gpu::mode{}, stream);
    assembleForceAndTorque(0.0, cpu::mode{});
}

void SPHDEM::advanceCPU(Real timeStep)
{
    requireCompletedSPHStep();
    stepInProgress_ = true;
    restoreSPHState();
    beforeLSParticleDrift(cpu::mode{});

    const auto stream = mode() == executionMode::Hybrid ? gpuStream() : nullptr;
    beginSPHInterval(stream);
    if (!SPHBoundaryStatic_)
        boundaryMotion_.accumulateVelocity(virtualParticles_, LSParticles(), stepState_.completedDEMSteps_ == 0);

    // The first kick uses the loads assembled at the previous solid endpoint.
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
    const auto stream = gpuStream();
    requireCompletedSPHStep();
    stepInProgress_ = true;
    restoreSPHState();
    beforeLSParticleDrift(gpu::mode{}, stream);

    beginSPHInterval(stream);
    if (!SPHBoundaryStatic_)
        cuda::launchAccumulateVirtualParticleVelocity(virtualParticles_, LSParticles(), stepState_.completedDEMSteps_ == 0, stream);

    const Real halfTimeStep = 0.5 * timeStep;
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

void SPHDEM::advanceHybrid(Real timeStep) { SPHDEM::advanceCPU(timeStep); }

void SPHDEM::requireCompletedSPHStep() const
{
    if (stepInProgress_)
        throw std::logic_error("The SPH step is incomplete. After a step fails, create a new solver from a valid state.");
}

void SPHDEM::assembleForceAndTorque(Real historyTimeStep, cpu::mode)
{
    cpu::clearForceAndTorque(mutableLSParticles());
    calculateLSParticleForceAndTorque(historyTimeStep, cpu::mode{});
    addSPHForceAndTorque(mutableLSParticles(), hydraulicLoads_);
    addLSParticleExternalForceAndTorque(mutableLSParticles().host());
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
    cuda::launchAddSPHForceAndTorque(mutableLSParticles(), hydraulicLoads_, stream);
    addLSParticleExternalForceAndTorque(deviceFields(mutableLSParticles()), stream);
#else
    (void)historyTimeStep;
    (void)stream;
#endif
}

void SPHDEM::initializeSPHState()
{
    const bool hasFluid = fluid_.particles_.hostSize() > 0;
    const int LSParticleCount = static_cast<int>(LSParticles().hostSize());
    SPHBoundaryStatic_ =
        !SPHBoundaryMotionExpected_ && std::all_of(LSParticles().host().begin(),
                                                   LSParticles().host().end(),
                                                   [](const LSParticle& value) { return value.inverseMass() == 0.0 && value.velocity() == Vec3::zero() && value.angularVelocity() == Vec3::zero(); });
    outputSnapshot_ = {};
    stepState_ = {};
    auto& particleHost = fluid_.particles_.host();
    if (!initialSPHStateRestored_)
    {
        for (SPHParticle& value : particleHost)
            value.setConstrained(false);
        applySPHParticleConstraints(time(), false, cpu::mode{});
        cpu::initializeSPHParticles(fluid_.particles_, fluid_.properties_.referenceDensity_, fluid_.properties_.soundSpeed_);
    }

    if (hasFluid)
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

    auto& virtualParticleHost = virtualParticles_.host();
    // Every accepted owner has at least one virtual particle, and new owners are appended.
    // This ordered prefix is the sampling record; local geometry survives runtime edits.
    const int firstLSParticleIndex = virtualParticleHost.empty() ? 0 : virtualParticleHost.back().ownerLSParticleIndex() + 1;
    if (firstLSParticleIndex > LSParticleCount)
        throw std::logic_error("The virtual-particle owner prefix does not match the LS particle population.");
    const std::size_t retainedVirtualParticleCount = virtualParticleHost.size();
    try
    {
        if (!particleHost.empty())
            appendVirtualParticles(virtualParticleHost, LSParticles(), fluid_.properties_.spacing_, 2.0 * fluid_.properties_.smoothingLength_, firstLSParticleIndex);
    }
    catch (...)
    {
        virtualParticleHost.resize(retainedVirtualParticleCount);
        throw;
    }
    if (mode() == executionMode::GPU)
    {
        boundaryMotion_.reset();
        // Refresh retained host poses before evaluating world-space boundary quadrature.
        for (virtualParticle& wallParticle : virtualParticleHost)
        {
            const LSParticle& owner = LSParticles().host()[wallParticle.ownerLSParticleIndex()];
            Vec3 position;
            Vec3 normal;
            execution::calculateVirtualParticlePositionAndNormal(position, normal, wallParticle.localPosition(), wallParticle.localNormal(), owner.position(), owner.orientation());
            wallParticle.setPosition(position);
            wallParticle.setNormal(normal);
        }
    }
    else
    {
        boundaryMotion_.initialize(virtualParticles_, LSParticles());
    }
    updateSPHBoundary(true, cpu::mode{});
    const Real smoothingLength = fluid_.properties_.smoothingLength_;
    stepState_.neighborSearchRadius_ = smoothingLength > math::defaultTolerance ? 2.0 * smoothingLength
                                                                               : math::norm(maximumBoundary() - minimumBoundary());
}

void SPHDEM::initializeSPH(cpu::mode)
{
    initializeSPHState();
    const Real supportRadius = stepState_.neighborSearchRadius_;
    const Vec3 boundaryPadding{supportRadius, supportRadius, supportRadius};
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);

    neighborhood_.buildHost(fluid_.particles_, virtualParticles_, minimumBoundary() - boundaryPadding, maximumBoundary() + boundaryPadding, supportRadius, supportRadius, SPHPeriodicDomain_);
    cpu::updateSPHViscousForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    cpu::updateSPHPressureForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    updateSPHTimeSteps(cpu::mode{}, true);
    boundaryMotion_.collectForceAndTorque(virtualParticles_, LSParticles(), hydraulicLoads_);
    initialSPHStateRestored_ = false;
}

void SPHDEM::beginSPHInterval(cudaStream_t stream)
{
    if (stepState_.couplingActive())
        return;

    const int steps = planSPHInterval(stream);
    const Real interval = steps * timeStep();
    if (!SPHBoundaryStatic_)
    {
        const Real duration = stepState_.completedDuration(timeStep());
        if (mode() == executionMode::CPU)
            boundaryMotion_.prepareKinematics(virtualParticles_, LSParticles(), stepState_.completedDEMSteps_, duration);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
        else if (LSParticles().usesDevice())
            cuda::launchPrepareVirtualParticleKinematics(virtualParticles_, LSParticles(), stepState_.completedDEMSteps_, duration, stream);
        else
            boundaryMotion_.prepareDeviceKinematics(virtualParticles_, LSParticles(), stepState_.completedDEMSteps_, duration, stream);
#endif
    }
    if (mode() == executionMode::CPU)
    {
        advanceSPH(interval, cpu::mode{});
        boundaryMotion_.collectForceAndTorque(virtualParticles_, LSParticles(), hydraulicLoads_);
    }
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    else
    {
        advanceSPH(interval, gpu::mode{}, stream);
        collectHydraulicLoads(gpu::mode{}, stream);
    }
#endif
    stepState_.couplingDEMSteps_ = steps;
    stepState_.completedDEMSteps_ = 0;
}

int SPHDEM::planSPHInterval(cudaStream_t stream)
{
    const auto previousCount = fluid_.particles_.hostSize();
    const int plannedSteps = std::min(stepState_.acoustic_.interval_, synchronizationBound());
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
    return steps;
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
    if (stepState_.couplingActive())
        throw std::logic_error("SPH state is available at a synchronized acoustic endpoint.");
    // Fresh and pending-mutation states own their visible loads on the host.
    if (!initialized())
        return;
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    if (mode() != executionMode::CPU)
    {
        fluid_.particles_.copyDeviceToHostAsync(stream);
        if (mode() == executionMode::GPU)
        {
            mutableLSParticles().copyDeviceToHostAsync(stream);
            mutableLSParticleInteractions().copyDeviceToHostAsync(stream);
            virtualParticles_.copyDeviceToHostAsync(stream);
        }
        else
        {
            // Hybrid accumulates the virtual-particle velocities on the host.
            virtualParticles_.copyDeviceFieldToHostAsync<pointMass::forceField>(stream);
            virtualParticles_.copyDeviceFieldToHostAsync<virtualParticle::priorForceField>(stream);
            virtualParticles_.copyDeviceFieldToHostAsync<virtualParticle::volumeField>(stream);
        }
        host_device_detail::synchronize(stream);
    }
#else
    (void)stream;
#endif
    outputSnapshot_.SPHParticles_ = fluid_.particles_.host();
    outputSnapshot_.virtualParticles_ = virtualParticles_.host();
    outputSnapshot_.use_ = use;

    // Prescribed fields must match the reversible current-time host view.
    applySPHParticleConstraints(time(), false, cpu::mode{});
    const Real intervalDuration = SPHBoundaryStatic_ ? 0.0 : stepState_.completedDuration(timeStep());
    for (virtualParticle& value : virtualParticles_.host())
    {
        const int ownerIndex = value.ownerLSParticleIndex();
        const LSParticle& owner = LSParticles().host()[ownerIndex];
        const Vec3 leverArm = math::rotateUnit(owner.orientation(), value.localPosition());
        value.setPosition(owner.position() + leverArm);
        value.setNormal(math::rotateUnit(owner.orientation(), value.localNormal()));
        const auto velocity = execution::calculateVirtualParticleVelocity(owner.velocity(), owner.angularVelocity(), leverArm);
        value.setVelocity(velocity);
        value.setAcceleration(intervalDuration > 0.0 ? (velocity - value.acousticStartVelocity()) / intervalDuration : Vec3::zero());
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
    double memory = LSDEM::systemDeviceMemoryGB() + fluid_.particles_.deviceMemoryGB() + virtualParticles_.deviceMemoryGB() +
                    neighborhood_.deviceMemoryGB() + hydraulicLoads_.deviceMemoryGB();
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    memory += hybridTorqueOrigins_.deviceMemoryGB();
#endif
    return memory;
}

void SPHDEM::prepareSPHAdvectionStep(cpu::mode)
{
    const auto boundaryStatistics = SPHBoundaryStatic_ ? BoundaryMotionStatistics{} : cpu::calculateBoundaryMotionStatistics(virtualParticles_);
    updateSPHNeighborSearchRadius(boundaryStatistics);
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    neighborhood_.invalidate();
    ensureSPHNeighborhood(cpu::mode{}, false);
    cpu::prepareSPHDensityAndFreeSurface(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    cpu::updateSPHViscousForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
}

void SPHDEM::updateSPHNeighborSearchRadius(const BoundaryMotionStatistics& boundaryStatistics)
{
    if (boundaryStatistics.invalidValueCount_ > 0)
    {
        throw std::runtime_error("The SPH boundary contains a non-finite velocity or acceleration.");
    }

    const Real fluidVelocityScale = std::max(stepState_.maximumFluidVelocity_, fluid_.properties_.maximumVelocity_);
    const Real timeHorizon = stepState_.advection_.timeStep_ > 0.0 ? stepState_.advection_.timeStep_ : stepState_.acoustic_.timeStep_;
    const Real fluidSearchBuffer = 2.0 * fluidVelocityScale * timeHorizon + stepState_.maximumFluidAcceleration_ * timeHorizon * timeHorizon;
    const Real boundarySearchBuffer = (fluidVelocityScale + boundaryStatistics.maximumVelocity_) * timeHorizon +
                                      0.5 * (stepState_.maximumFluidAcceleration_ + boundaryStatistics.maximumAcceleration_) * timeHorizon * timeHorizon;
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

void SPHDEM::prepareFluidAcousticStep(Real start, cpu::mode)
{
    if (!SPHBoundaryStatic_ && updateSPHBoundary(false, cpu::mode{}))
        invalidateSPHAdvection();
    applySPHParticleConstraints(start, true, cpu::mode{});

    if (stepState_.timeInAdvectionStep_ <= math::defaultTolerance)
        prepareSPHAdvectionStep(cpu::mode{});
    else
        ensureSPHNeighborhood(cpu::mode{}, !SPHBoundaryStatic_);
}

void SPHDEM::driftFluid(Real halfStep, cpu::mode)
{
    cpu::integrateSPHPosition(fluid_.particles_, halfStep);
    ensureSPHNeighborhood(cpu::mode{}, false);
}

void SPHDEM::advanceSPH(Real interval, cpu::mode)
{
    if (fluid_.particles_.hostSize() == 0)
        return;

    const Real start = time();
    prepareFluidAcousticStep(start, cpu::mode{});
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    const Real halfStep = 0.5 * interval;

    cpu::updateSPHDensity(neighborhood_, fluid_.particles_, virtualParticles_, parameters, halfStep);
    driftFluid(halfStep, cpu::mode{});
    cpu::updateSPHPressureForce(neighborhood_, fluid_.particles_, virtualParticles_, parameters);
    cpu::integrateSPHVelocity(fluid_.particles_, gravity(), interval);
    applySPHParticleConstraints(start + halfStep, false, cpu::mode{});
    driftFluid(halfStep, cpu::mode{});
    cpu::updateSPHDensity(neighborhood_, fluid_.particles_, virtualParticles_, parameters, halfStep);
    applySPHParticleConstraints(start + interval, false, cpu::mode{});
    const bool startAdvection = stepState_.advanceAdvectionPhase(interval);
    updateSPHTimeSteps(cpu::mode{}, startAdvection);
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
void SPHDEM::prepareFluidAcousticStep(Real start, gpu::mode, cudaStream_t stream)
{
    if (!SPHBoundaryStatic_ && updateSPHBoundary(gpu::mode{}, stream))
        invalidateSPHAdvection();
    applySPHParticleConstraints(start, true, gpu::mode{}, stream);

    if (stepState_.timeInAdvectionStep_ <= math::defaultTolerance)
        prepareSPHAdvectionStep(gpu::mode{}, stream);
    else
        ensureSPHNeighborhood(gpu::mode{}, stream, !SPHBoundaryStatic_);
}

void SPHDEM::driftFluid(Real halfStep, gpu::mode, cudaStream_t stream)
{
    cuda::launchIntegrateSPHPosition(fluid_.particles_, halfStep, stream);
    ensureSPHNeighborhood(gpu::mode{}, stream, false);
}

void SPHDEM::advanceSPH(Real interval, gpu::mode, cudaStream_t stream)
{
    if (fluid_.particles_.hostSize() == 0)
        return;

    const Real start = time();
    prepareFluidAcousticStep(start, gpu::mode{}, stream);
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    const Real halfStep = 0.5 * interval;

    cuda::launchUpdateSPHDensity(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(), neighborhood_.wallGrid().device(),
                                 parameters, stepState_.neighborSearchRadius_, halfStep, stream);
    driftFluid(halfStep, gpu::mode{}, stream);
    cuda::updateSPHPressureForce(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(),
                                 neighborhood_.wallGrid().device(), parameters, stepState_.neighborSearchRadius_, stream);
    cuda::launchIntegrateSPHVelocity(fluid_.particles_, gravity(), interval, stream);
    applySPHParticleConstraints(start + halfStep, false, gpu::mode{}, stream);
    driftFluid(halfStep, gpu::mode{}, stream);
    cuda::launchUpdateSPHDensity(fluid_.particles_, virtualParticles_, neighborhood_.fluidGrid().device(), neighborhood_.wallGrid().device(),
                                 parameters, stepState_.neighborSearchRadius_, halfStep, stream);
    applySPHParticleConstraints(start + interval, false, gpu::mode{}, stream);
    const bool startAdvection = stepState_.advanceAdvectionPhase(interval);
    updateSPHTimeSteps(gpu::mode{}, stream, startAdvection);
}
#endif

void SPHDEM::updateSPHTimeSteps(cpu::mode, bool startAdvection)
{
    const auto statistics = fluid_.particles_.hostSize() > 0 && fluid_.properties_.smoothingLength_ > math::defaultTolerance
                                ? cpu::calculateFluidStateStatistics(fluid_.particles_, gravity())
                                : FluidStateStatistics{};
    updateSPHTimeSteps(statistics, startAdvection);
}

void SPHDEM::updateSPHTimeSteps(const FluidStateStatistics& statistics, bool startAdvection)
{
    auto& acoustic = stepState_.acoustic_;
    auto& advection = stepState_.advection_;
    const Real DEMTimeStep = timeStep();
    if (fluid_.particles_.hostSize() == 0 || fluid_.properties_.smoothingLength_ <= math::defaultTolerance)
    {
        acoustic = {DEMTimeStep, DEMTimeStep, 1};
        stepState_.maximumFluidVelocity_ = 0.0;
        stepState_.maximumFluidAcceleration_ = 0.0;
        if (startAdvection)
        {
            advection = acoustic;
            stepState_.timeInAdvectionStep_ = 0.0;
        }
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

    stepState_.maximumFluidVelocity_ = statistics.maximumVelocity_;
    stepState_.maximumFluidAcceleration_ = statistics.maximumAcceleration_;
    acoustic.limit_ = execution::calculateSPHAcousticTimeStep(fluid_.properties_.smoothingLength_, fluid_.properties_.soundSpeed_, stepState_.maximumFluidVelocity_);
    if (!math::isFinite(acoustic.limit_) || acoustic.limit_ <= 0.0)
    {
        throw std::runtime_error("Failed to calculate a finite positive SPH acoustic time-step limit.");
    }

    Real maximumTimeStep = acoustic.limit_;
    if (!startAdvection && stepState_.timeInAdvectionStep_ > math::defaultTolerance)
        maximumTimeStep = std::min(maximumTimeStep, advection.timeStep_ - stepState_.timeInAdvectionStep_);
    const auto requireStableStep = [DEMTimeStep](Real limit)
    {
        // Keep the slack relative to the stability limit, including very small steps.
        if (DEMTimeStep > limit && DEMTimeStep - limit > math::defaultTolerance * limit)
            throw std::runtime_error("The DEM time step exceeds the SPH acoustic or advection stability limit. Reduce the DEM time step.");
    };
    requireStableStep(maximumTimeStep);

    if (startAdvection)
    {
        advection.limit_ = execution::calculateSPHAdvectionTimeStepFromLimits(fluid_.properties_.smoothingLength_,
                                                                             fluid_.properties_.viscousTimeScale(),
                                                                             stepState_.maximumFluidVelocity_,
                                                                             stepState_.maximumFluidAcceleration_,
                                                                             fluid_.properties_.maximumVelocity_);
        if (!math::isFinite(advection.limit_) || advection.limit_ <= 0.0)
            throw std::runtime_error("Failed to calculate a finite positive SPH advection time-step limit.");
        if (advection.limit_ < maximumTimeStep)
        {
            maximumTimeStep = advection.limit_;
            requireStableStep(maximumTimeStep);
        }
    }

    const Real maximumStepInterval = std::floor(maximumTimeStep / DEMTimeStep + math::defaultTolerance);
    acoustic.interval_ = static_cast<int>(std::clamp(maximumStepInterval, Real{1.0}, Real{std::numeric_limits<int>::max()}));
    acoustic.timeStep_ = acoustic.interval_ * DEMTimeStep;
    if (startAdvection)
    {
        const Real maximumAdvectionStepInterval = std::floor(advection.limit_ / acoustic.timeStep_ + math::defaultTolerance);
        advection.interval_ = static_cast<int>(std::clamp(maximumAdvectionStepInterval, Real{1.0}, Real{std::numeric_limits<int>::max()}));
        advection.timeStep_ = advection.interval_ * acoustic.timeStep_;
    }
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA

void SPHDEM::initializeSPH(gpu::mode, cudaStream_t stream)
{
    initializeSPHState();
    fluid_.particles_.copyHostToDeviceAsync(stream);
    virtualParticles_.copyHostToDeviceAsync(stream);

    const Real supportRadius = stepState_.neighborSearchRadius_;
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    setSPHSpatialGrid(neighborhood_.fluidGrid(), fluid_.particles_, supportRadius, minimumBoundary(), maximumBoundary(), SPHPeriodicDomain_, stream);
    setSPHSpatialGrid(neighborhood_.wallGrid(), virtualParticles_, supportRadius, minimumBoundary(), maximumBoundary(), SPHPeriodicDomain_, stream);

    if (LSParticles().usesDevice())
        cuda::launchPrepareVirtualParticleKinematics(virtualParticles_, LSParticles(), 0, 0.0, stream);
    cuda::launchBuildSPHSpatialGrid(neighborhood_.fluidGrid(), fluid_.particles_, SPHPeriodicDomain_, stream);
    cuda::launchBuildVirtualParticleSpatialGrid(neighborhood_.wallGrid(), virtualParticles_, SPHPeriodicDomain_, stream);
    cuda::updateSPHViscousForce(fluid_.particles_,
                                virtualParticles_,
                                neighborhood_.fluidGrid().device(),
                                neighborhood_.wallGrid().device(),
                                parameters,
                                stepState_.neighborSearchRadius_,
                                stream);
    cuda::updateSPHPressureForce(fluid_.particles_,
                                 virtualParticles_,
                                 neighborhood_.fluidGrid().device(),
                                 neighborhood_.wallGrid().device(),
                                 parameters,
                                 stepState_.neighborSearchRadius_,
                                 stream);
    updateSPHTimeSteps(gpu::mode{}, stream, true);
    collectHydraulicLoads(gpu::mode{}, stream);
    initialSPHStateRestored_ = false;
}

void SPHDEM::prepareSPHAdvectionStep(gpu::mode, cudaStream_t stream)
{
    const auto parameters = fluid_.properties_.interactionParameters(gravity(), SPHPeriodicDomain_);
    const auto boundaryStatistics = SPHBoundaryStatic_ ? BoundaryMotionStatistics{} : cuda::calculateBoundaryMotionStatistics(virtualParticles_, stream);
    updateSPHNeighborSearchRadius(boundaryStatistics);

    neighborhood_.invalidate();
    ensureSPHNeighborhood(gpu::mode{}, stream, false);
    cuda::launchPrepareSPHDensityAndFreeSurface(fluid_.particles_, virtualParticles_, neighborhood_, parameters, stepState_.neighborSearchRadius_, stream);
    cuda::updateSPHViscousForce(fluid_.particles_,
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

const math::Vec3* SPHDEM::HybridTorqueOrigins::upload(const LSParticleContainer::host_container_type& solids, cudaStream_t stream)
{
    if (solids.empty())
        return nullptr;
    if (solids.size() > capacity_)
    {
        positions_.allocate(solids.size());
        capacity_ = solids.size();
    }
    const auto* positions = &(solids.front().*rigidBody::positionField::member);
    host_device_detail::checkCuda(cudaMemcpy2DAsync(positions_.data(), sizeof(Vec3), positions, sizeof(LSParticle), sizeof(Vec3),
                                                   solids.size(), cudaMemcpyHostToDevice, stream), "copy Hybrid LS torque origins");
    return positions_.data();
}

void SPHDEM::collectHydraulicLoads(gpu::mode, cudaStream_t stream)
{
    if (LSParticles().usesDevice())
    {
        cuda::launchCollectSPHHydraulicLoads(virtualParticles_, LSParticles(), hydraulicLoads_, stream);
        return;
    }

    const auto& solids = LSParticles().host();
    const auto* torqueOrigins = virtualParticles_.deviceSize() > 0 ? hybridTorqueOrigins_.upload(solids, stream) : nullptr;
    cuda::launchCollectSPHHydraulicLoads(virtualParticles_, torqueOrigins, solids.size(), hydraulicLoads_, stream);
    hydraulicLoads_.copyDeviceToHost(stream);
}

void SPHDEM::updateSPHTimeSteps(gpu::mode, cudaStream_t stream, bool startAdvection)
{
    const auto statistics = fluid_.particles_.hostSize() > 0 && fluid_.properties_.smoothingLength_ > math::defaultTolerance
                                ? cuda::calculateFluidStateStatistics(fluid_.particles_, gravity(), stream)
                                : FluidStateStatistics{};
    updateSPHTimeSteps(statistics, startAdvection);
}

void SPHDEM::copySystemDeviceToHost(cudaStream_t stream)
{
    // An existing synchronized snapshot already includes the LS state.
    if (outputSnapshot_.use_ == SnapshotUse::None)
        captureSPHState(stream, SnapshotUse::Retained);
}

#else

void SPHDEM::initializeSPH(gpu::mode, cudaStream_t) { throw std::runtime_error("The SPH GPU backend is unavailable in this FunDEM build."); }
void SPHDEM::copySystemDeviceToHost(cudaStream_t) {}

#endif

} // namespace fundem
