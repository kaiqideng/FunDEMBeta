#include "sphInteraction.h"

#include "execution/cpu/parallelPolicy.h"
#include "execution/sphFunctions.h"
#include "execution/cpu/pointGrid.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace fundem::cpu
{
namespace
{

using math::Real;
using math::Vec3;

void buildNeighborList(interactionAdjacency& neighbors, const SPHParticleContainer& particles,
                       const pointGrid& neighborGrid, Real searchRadius, bool samePopulation)
{
    const auto& fluid = particles.host();
    const int particleCount = static_cast<int>(fluid.size());
    auto& offsets = neighbors.offsets_;
    auto& indices = neighbors.interactionIndices_;
    offsets.assign(static_cast<std::size_t>(particleCount) + 1, 0);
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        neighborGrid.forEachCandidate(fluid[particleIndex].position(), searchRadius, [&](int neighborIndex)
        {
            if (!samePopulation || neighborIndex != particleIndex)
                ++offsets[particleIndex + 1];
        });
    }

    std::partial_sum(offsets.begin() + 1, offsets.end(), offsets.begin() + 1, [](int total, int count)
    {
        if (count > std::numeric_limits<int>::max() - total)
            throw std::length_error("The CPU SPH neighborhood has too many candidates to index.");
        return total + count;
    });
    indices.resize(static_cast<std::size_t>(offsets.back()));
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        int writeIndex = offsets[particleIndex];
        neighborGrid.forEachCandidate(fluid[particleIndex].position(), searchRadius, [&](int neighborIndex)
        {
            if (!samePopulation || neighborIndex != particleIndex)
                indices[writeIndex++] = neighborIndex;
        });
    }
}

void addAtomic(Vec3& target, const Vec3& value) noexcept
{
#if defined(_OPENMP)
#pragma omp atomic update
#endif
    target.x += value.x;
#if defined(_OPENMP)
#pragma omp atomic update
#endif
    target.y += value.y;
#if defined(_OPENMP)
#pragma omp atomic update
#endif
    target.z += value.z;
}

} // namespace

void initializeSPHParticles(SPHParticleContainer& particles, Real referenceDensity, Real soundSpeed)
{
    auto& particleHost = particles.host();
    const int particleCount = static_cast<int>(particleHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        SPHParticle& particle = particleHost[particleIndex];
        particle.setForce(Vec3::zero());
        particle.setPriorForce(Vec3::zero());
        particle.setDensityRate(0.0);
        particle.setPressure(execution::computePressureFromDensity(particle.density(), referenceDensity, soundSpeed));
    }
}

void prepareSPHDensityAndFreeSurface(const FluidNeighborhood& neighbors, SPHParticleContainer& particles,
                                     const virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
{
    auto& particleHost = particles.host();
    const auto& wallParticles = virtualParticles.host();
    const int particleCount = static_cast<int>(particleHost.size());
    const auto& periodicDomain = parameters.periodicDomain_;
    const Real smoothingLength = parameters.smoothingLength_;

#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        auto& particle = particleHost[particleIndex];
        Real positionDivergence = 0.0;
        for (const int neighbor : neighbors.fluidNeighbors(particleIndex))
        {
            const auto& other = particleHost[neighbor];
            const Vec3 separation = periodicDomain.minimumImage(particle.position() - other.position());
            const Real volume = parameters.particleMass_ / execution::nonZeroDensity(other.density());
            positionDivergence += execution::freeSurfacePositionDivergenceContribution(separation, volume, smoothingLength);
        }
        for (const int neighbor : neighbors.wallNeighbors(particleIndex))
        {
            const auto& wall = wallParticles[neighbor];
            const Vec3 separation = periodicDomain.minimumImage(particle.position() - wall.position());
            positionDivergence += execution::freeSurfacePositionDivergenceContribution(separation, wall.volume(), smoothingLength);
        }
        particle.setFreeSurface(execution::isFreeSurface(positionDivergence));
    }

    // The complete surface pass reads the old densities before any particle writes its new density.
    const Real supportRadius = 2.0 * smoothingLength;
    const Real referenceVolume = parameters.particleMass_ / parameters.referenceDensity_;
    const Real selfKernel = execution::wendlandKernel3D(0.0, smoothingLength);
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        auto& particle = particleHost[particleIndex];
        if (particle.isConstrained())
            continue;

        Real kernelSum = selfKernel;
        for (const int neighbor : neighbors.fluidNeighbors(particleIndex))
        {
            const Vec3 separation = periodicDomain.minimumImage(particle.position() - particleHost[neighbor].position());
            const Real distance = math::norm(separation);
            if (distance < supportRadius)
                kernelSum += execution::wendlandKernel3D(distance, smoothingLength);
        }
        for (const int neighbor : neighbors.wallNeighbors(particleIndex))
        {
            const auto& wall = wallParticles[neighbor];
            const Vec3 separation = periodicDomain.minimumImage(particle.position() - wall.position());
            kernelSum += wall.volume() / referenceVolume * execution::wendlandKernel3D(math::norm(separation), smoothingLength);
        }
        const Real density = execution::reinitializedDensity(kernelSum, parameters.latticeKernelSum3D_, parameters.referenceDensity_);
        particle.setDensity(density);
        particle.setPressure(execution::computePressureFromDensity(density, parameters.referenceDensity_, parameters.soundSpeed_));
    }
}

void updateSPHDensity(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters, Real timeStep)
{
    auto& particleHost = particles.host();
    const auto& virtualParticleHost = virtualParticles.host();
    const int particleCount = static_cast<int>(particleHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        SPHParticle& particle = particleHost[particleIndex];
        if (particle.isConstrained())
        {
            if (math::isFinite(particle.densityRate()))
                particle.setDensityRate(0.0);
            continue;
        }
        Real densityRate = 0.0;
        for (const int neighbor : neighbors.fluidNeighbors(particleIndex))
        {
            const SPHParticle& neighborParticle = particleHost[neighbor];
            densityRate += execution::calculateFluidDensityRate(particle.position(),
                                                                particle.velocity(),
                                                                particle.density(),
                                                                particle.pressure(),
                                                                parameters.periodicDomain_.imagePosition(neighborParticle.position(), particle.position()),
                                                                neighborParticle.velocity(),
                                                                neighborParticle.density(),
                                                                neighborParticle.pressure(),
                                                                parameters.particleMass_,
                                                                parameters.referenceDensity_,
                                                                parameters.smoothingLength_,
                                                                parameters.soundSpeed_);
        }
        for (const int neighbor : neighbors.wallNeighbors(particleIndex))
        {
            const virtualParticle& wall = virtualParticleHost[neighbor];
            densityRate += execution::calculateWallDensityRate(particle.position(),
                                                               particle.velocity(),
                                                               particle.density(),
                                                               particle.pressure(),
                                                               parameters.periodicDomain_.imagePosition(wall.position(), particle.position()),
                                                               wall.normal(),
                                                               wall.velocity(),
                                                               wall.acceleration(),
                                                               wall.volume(),
                                                               parameters.referenceDensity_,
                                                               parameters.smoothingLength_,
                                                               parameters.soundSpeed_,
                                                               parameters.gravity_);
        }
        // Keep an invalid computed rate latched until initialization so a later split stage cannot hide it.
        if (math::isFinite(particle.densityRate()))
            particle.*SPHParticle::densityRateField::member = densityRate;
    }
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        SPHParticle& particle = particleHost[particleIndex];
        if (particle.isConstrained())
        {
            continue;
        }
        Real density = particle.density();
        Real pressure = particle.pressure();
        execution::integrateDensityAndPressure(density, pressure, particle.densityRate(), parameters.referenceDensity_, parameters.soundSpeed_, timeStep);
        particle.setDensity(density);
        particle.setPressure(pressure);
    }
}

void updateSPHViscousForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
{
    auto& particleHost = particles.host();
    auto& wallHost = virtualParticles.host();
    const int particleCount = static_cast<int>(particleHost.size());
    const int wallCount = static_cast<int>(wallHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (wallCount >= parallelParticleThreshold)
#endif
    for (int wallIndex = 0; wallIndex < wallCount; ++wallIndex)
    {
        virtualParticle& wall = wallHost[wallIndex];
        wall.setPriorForce(Vec3::zero());
    }

    const auto& periodicDomain = parameters.periodicDomain_;
    const Real mass = parameters.particleMass_;
    const Real smoothingLength = parameters.smoothingLength_;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        SPHParticle& particle = particleHost[particleIndex];
        const Vec3& position = particle.position();
        const Vec3& velocity = particle.velocity();
        const Real density = particle.density();
        Vec3 acceleration = Vec3::zero();

        for (const int neighborIndex : neighbors.fluidNeighbors(particleIndex))
        {
            const SPHParticle& neighbor = particleHost[neighborIndex];
            const Vec3 neighborPosition = periodicDomain.imagePosition(neighbor.position(), position);
            acceleration += execution::calculateFluidViscousAcceleration(
                position, velocity, density, neighborPosition, neighbor.velocity(), neighbor.density(), mass, parameters.dynamicViscosity_, smoothingLength);
        }

        for (const int neighborIndex : neighbors.wallNeighbors(particleIndex))
        {
            virtualParticle& wall = wallHost[neighborIndex];
            const Vec3 wallPosition = periodicDomain.imagePosition(wall.position(), position);
            const Vec3 wallAcceleration = execution::calculateWallViscousAcceleration(
                position, velocity, density, wallPosition, wall.velocity(), wall.volume(), parameters.dynamicViscosity_, smoothingLength);

            acceleration += wallAcceleration;
            addAtomic(wall.*virtualParticle::priorForceField::member, execution::calculateWallForce(mass, wallAcceleration));
        }

        particle.setPriorForce(mass * acceleration);
    }
}

void updateSPHPressureForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
{
    auto& particleHost = particles.host();
    auto& wallHost = virtualParticles.host();
    const int particleCount = static_cast<int>(particleHost.size());
    const int wallCount = static_cast<int>(wallHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (wallCount >= parallelParticleThreshold)
#endif
    for (int wallIndex = 0; wallIndex < wallCount; ++wallIndex)
    {
        virtualParticle& wall = wallHost[wallIndex];
        wall.setForce(wall.priorForce());
    }

    const auto& periodicDomain = parameters.periodicDomain_;
    const Real mass = parameters.particleMass_;
    const Real smoothingLength = parameters.smoothingLength_;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        SPHParticle& particle = particleHost[particleIndex];
        const Vec3& position = particle.position();
        const Vec3& velocity = particle.velocity();
        const Real density = particle.density();
        const Real pressure = particle.pressure();
        Vec3 acceleration = Vec3::zero();

        for (const int neighborIndex : neighbors.fluidNeighbors(particleIndex))
        {
            const SPHParticle& neighbor = particleHost[neighborIndex];
            const Vec3 neighborPosition = periodicDomain.imagePosition(neighbor.position(), position);
            acceleration += execution::calculateFluidPressureAcceleration(
                position, velocity, density, pressure, neighborPosition, neighbor.velocity(), neighbor.density(), neighbor.pressure(),
                mass, parameters.referenceDensity_, smoothingLength, parameters.soundSpeed_);
        }

        for (const int neighborIndex : neighbors.wallNeighbors(particleIndex))
        {
            virtualParticle& wall = wallHost[neighborIndex];
            const Vec3 wallPosition = periodicDomain.imagePosition(wall.position(), position);
            const Vec3 wallAcceleration = execution::calculateWallPressureAcceleration(
                position, velocity, density, pressure, wallPosition, wall.normal(), wall.velocity(), wall.acceleration(), wall.volume(),
                parameters.referenceDensity_, smoothingLength, parameters.soundSpeed_, parameters.gravity_);

            acceleration += wallAcceleration;
            addAtomic(wall.*pointMass::forceField::member, execution::calculateWallForce(mass, wallAcceleration));
        }

        particle.setForce(particle.priorForce() + mass * acceleration);
    }
}

void integrateSPHVelocity(SPHParticleContainer& particles, const Vec3& gravity, Real timeStep)
{
    auto& particleHost = particles.host();
    const int particleCount = static_cast<int>(particleHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        particleHost[particleIndex].updateVelocity(gravity, timeStep);
    }
}

void integrateSPHPosition(SPHParticleContainer& particles, Real timeStep)
{
    auto& particleHost = particles.host();
    const int particleCount = static_cast<int>(particleHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        particleHost[particleIndex].updatePosition(timeStep);
    }
}

FluidStateStatistics calculateFluidStateStatistics(const SPHParticleContainer& particles, const Vec3& gravity)
{
    const auto& particleHost = particles.host();
    const int particleCount = static_cast<int>(particleHost.size());
    if (particleCount == 0)
    {
        return {};
    }
    Real maximumVelocity = 0.0;
    Real maximumAcceleration = 0.0;
    Real minimumDensity = std::numeric_limits<Real>::max();
    Real maximumDensity = 0.0;
    int invalidValueCount = 0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold) reduction(max : maximumVelocity, maximumAcceleration, maximumDensity) reduction(min : minimumDensity)        \
    reduction(+ : invalidValueCount)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        const SPHParticle& particle = particleHost[particleIndex];
        const Vec3 acceleration = particle.inverseMass() * particle.force() + gravity;
        const auto statistics = evaluateFluidStateStatistics(particle.velocity(), acceleration, particle.density(), particle.pressure(), particle.densityRate(), particle.position());
        maximumVelocity = std::max(maximumVelocity, statistics.maximumVelocity_);
        maximumAcceleration = std::max(maximumAcceleration, statistics.maximumAcceleration_);
        minimumDensity = std::min(minimumDensity, statistics.minimumDensity_);
        maximumDensity = std::max(maximumDensity, statistics.maximumDensity_);
        invalidValueCount += statistics.invalidValueCount_;
    }
    return {maximumVelocity, maximumAcceleration, minimumDensity, maximumDensity, invalidValueCount};
}

Real maximumBoundaryTravel(const virtualParticleContainer& walls, Real duration)
{
    const auto& particles = walls.host();
    const int particleCount = static_cast<int>(particles.size());
    Real maximumTravel = 0.0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold) reduction(max : maximumTravel)
#endif
    for (int index = 0; index < particleCount; ++index)
    {
        const auto& velocity = particles[index].velocity();
        const auto& acceleration = particles[index].acceleration();
        const Real travel = math::norm(velocity) * duration + 0.5 * math::norm(acceleration) * duration * duration;
        maximumTravel = std::max(maximumTravel, math::isFinite(travel) ? travel : std::numeric_limits<Real>::infinity());
    }
    return maximumTravel;
}

} // namespace fundem::cpu

namespace fundem
{

void FluidNeighborhood::buildCandidateLists(const SPHParticleContainer& particles,
                                            const virtualParticleContainer& walls,
                                            const math::Vec3& minimumBoundary,
                                            const math::Vec3& maximumBoundary,
                                            math::Real cellSize,
                                            math::Real searchRadius,
                                            const math::periodicDomain& periodicDomain)
{
    if (!math::isFinite(searchRadius) || searchRadius < 0.0)
        throw std::invalid_argument("The CPU SPH search radius must be finite and nonnegative.");
    const auto& fluid = particles.host();
    const auto& boundary = walls.host();
    cpu::pointGrid grid;
    grid.build(fluid.size(), [&](int index) -> const math::Vec3& { return fluid[index].position(); },
               cellSize, minimumBoundary, maximumBoundary, periodicDomain);
    cpu::buildNeighborList(fluidNeighbors_, particles, grid, searchRadius, true);
    if (!boundary.empty())
    {
        grid.build(boundary.size(), [&](int index) -> const math::Vec3& { return boundary[index].position(); },
                   cellSize, minimumBoundary, maximumBoundary, periodicDomain);
        cpu::buildNeighborList(wallNeighbors_, particles, grid, searchRadius, false);
    }
    else
    {
        wallNeighbors_.offsets_.clear();
        wallNeighbors_.interactionIndices_.clear();
    }
}

void VirtualParticleMotion::reset() noexcept { ownerOffsets_.clear(); }

void VirtualParticleMotion::initialize(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles)
{
    auto& virtualParticleHost = virtualParticles.host();
    const auto& LSParticleHost = LSParticles.host();
    const int ownerCount = static_cast<int>(LSParticleHost.size());

    ownerOffsets_.assign(LSParticleHost.size() + 1, 0);
    int previousOwner = -1;
    for (const auto& wallParticle : virtualParticleHost)
    {
        const int owner = wallParticle.ownerLSParticleIndex();
        if (owner < 0 || owner >= ownerCount || owner < previousOwner)
            throw std::invalid_argument("Virtual particles must be grouped by their LS owner.");
        ++ownerOffsets_[owner + 1];
        previousOwner = owner;
    }
    std::partial_sum(ownerOffsets_.begin(), ownerOffsets_.end(), ownerOffsets_.begin());

    prepareKinematics(virtualParticles, LSParticles, 0, 0.0);
}

void VirtualParticleMotion::accumulateVelocity(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, bool firstStep)
{
    auto& walls = virtualParticles.host();
    const auto& owners = LSParticles.host();
    const int count = static_cast<int>(walls.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (count >= cpu::parallelParticleThreshold)
#endif
    for (int index = 0; index < count; ++index)
    {
        auto& wall = walls[index];
        const auto& owner = owners[wall.ownerLSParticleIndex()];
        const Vec3 arm = math::rotateUnit(owner.orientation(), wall.localPosition());
        const Vec3 pointVelocity = execution::calculateVirtualParticleVelocity(owner.velocity(), owner.angularVelocity(), arm);
        if (firstStep)
            wall.setAcousticStartVelocity(pointVelocity);
        wall.setVelocity(firstStep ? pointVelocity : wall.velocity() + pointVelocity);
    }
}

void VirtualParticleMotion::prepareKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles,
                                                int completedDEMSteps, math::Real intervalDuration)
{
    if (completedDEMSteps < 0)
        throw std::invalid_argument("The completed DEM step count for virtual-particle kinematics must be nonnegative.");
    auto& walls = virtualParticles.host();
    if (walls.empty())
        return;
    const auto& owners = LSParticles.host();
    const bool hasSamples = completedDEMSteps > 0;
    if (hasSamples && (!math::isFinite(intervalDuration) || intervalDuration <= 0.0))
        throw std::logic_error("Completed boundary motion requires a positive finite duration.");
    const int count = static_cast<int>(walls.size());
    const math::Real inverseSteps = hasSamples ? 1.0 / math::Real(completedDEMSteps) : 0.0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (count >= cpu::parallelParticleThreshold)
#endif
    for (int index = 0; index < count; ++index)
    {
        auto& wall = walls[index];
        const int ownerIndex = wall.ownerLSParticleIndex();
        const auto& owner = owners[ownerIndex];
        const Vec3 arm = math::rotateUnit(owner.orientation(), wall.localPosition());
        wall.setPosition(owner.position() + arm);
        wall.setNormal(math::rotateUnit(owner.orientation(), wall.localNormal()));
        const Vec3 endVelocity = execution::calculateVirtualParticleVelocity(owner.velocity(), owner.angularVelocity(), arm);
        wall.setVelocity(hasSamples ? inverseSteps * wall.velocity() : endVelocity);
        wall.setAcceleration(hasSamples ? (endVelocity - wall.acousticStartVelocity()) / intervalDuration : Vec3::zero());
    }
}

void VirtualParticleMotion::collectForceAndTorque(const virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles,
                                                 FluidForceAndTorqueContainer& hydraulicLoads) const
{
    const auto& virtualParticleHost = virtualParticles.host();
    const auto& LSParticleHost = LSParticles.host();
    auto& ownerLoads = hydraulicLoads.host();
    ownerLoads.resize(LSParticleHost.size());
    const int ownerCount = static_cast<int>(ownerLoads.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (ownerCount > 1 && static_cast<int>(virtualParticleHost.size()) >= cpu::parallelParticleThreshold)
#endif
    for (int ownerIndex = 0; ownerIndex < ownerCount; ++ownerIndex)
    {
        ForceAndTorque hydraulic;
        for (int offset = ownerOffsets_[ownerIndex]; offset < ownerOffsets_[ownerIndex + 1]; ++offset)
        {
            const virtualParticle& value = virtualParticleHost[offset];
            hydraulic.force_ += value.force();
            hydraulic.torque_ += math::cross(value.position() - LSParticleHost[ownerIndex].position(), value.force());
        }
        ownerLoads[ownerIndex].value_ = hydraulic;
    }
}

void addSPHForceAndTorque(LSParticleContainer& particles, const FluidForceAndTorqueContainer& hydraulicLoads)
{
    auto& owners = particles.host();
    const auto& hydraulic = hydraulicLoads.host();
    if (hydraulic.size() != owners.size())
        throw std::logic_error("The fluid force and torque buffer must match the LS particle count.");

    const int count = static_cast<int>(owners.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (count >= cpu::parallelParticleThreshold)
#endif
    for (int index = 0; index < count; ++index)
    {
        const auto& load = hydraulic[index].value_;
        owners[index].addForce(load.force_);
        owners[index].addTorque(load.torque_);
    }
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA

void VirtualParticleMotion::prepareDeviceKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles,
                                                      int completedDEMSteps, math::Real intervalDuration, cudaStream_t stream)
{
    prepareKinematics(virtualParticles, LSParticles, completedDEMSteps, intervalDuration);
    virtualParticles.copyHostFieldToDeviceAsync<pointMass::positionField>(stream);
    virtualParticles.copyHostFieldToDeviceAsync<virtualParticle::normalField>(stream);
    virtualParticles.copyHostFieldToDeviceAsync<pointMass::velocityField>(stream);
    virtualParticles.copyHostFieldToDeviceAsync<virtualParticle::accelerationField>(stream);
}

#endif

} // namespace fundem
