#include "sphInteractionKernel.cuh"
#include "thrustTemporaryStorage.cuh"
#include "math/Indexing.h"

#include "atomicKernel.cuh"
#include "data/HostAoSDeviceSoA.h"
#include "execution/motionIntegration.h"
#include "execution/sphFunctions.h"

#include <thrust/execution_policy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/transform_reduce.h>

#include <limits>
#include <stdexcept>

namespace fundem::cuda
{
namespace
{

constexpr int blockSize = 256;

struct readNeighborDisplacement {
    const math::Vec3* fluid_;
    const math::Vec3* boundary_;
    const math::Vec3* reference_;
    int fluidCount_;
    __host__ __device__ math::Real operator()(int index) const noexcept
    {
        const math::Vec3 position = index < fluidCount_ ? fluid_[index] : boundary_[index - fluidCount_];
        return finiteSPHSquaredDisplacement(position, reference_[index]);
    }
};

struct readFluidState {
    const math::Vec3* velocity_{nullptr};
    const math::Vec3* force_{nullptr};
    const math::Real* inverseMass_{nullptr};
    const math::Real* density_{nullptr};
    const math::Real* pressure_{nullptr};
    const math::Real* densityRate_{nullptr};
    const math::Vec3* position_{nullptr};
    math::Vec3 gravity_{math::Vec3::zero()};

    __host__ __device__ FluidStateStatistics operator()(int index) const noexcept
    {
        const auto acceleration = inverseMass_[index] * force_[index] + gravity_;
        return evaluateFluidStateStatistics(velocity_[index], acceleration, density_[index],
                                          pressure_[index], densityRate_[index], position_[index]);
    }
};

struct combineFluidStateStatistics {
    __host__ __device__ FluidStateStatistics operator()(const FluidStateStatistics& first, const FluidStateStatistics& second) const noexcept
    {
        return {first.maximumVelocity_ > second.maximumVelocity_ ? first.maximumVelocity_ : second.maximumVelocity_,
                first.maximumAcceleration_ > second.maximumAcceleration_ ? first.maximumAcceleration_ : second.maximumAcceleration_,
                first.minimumDensity_ < second.minimumDensity_ ? first.minimumDensity_ : second.minimumDensity_,
                first.maximumDensity_ > second.maximumDensity_ ? first.maximumDensity_ : second.maximumDensity_,
                first.invalidValueCount_ + second.invalidValueCount_};
    }
};

struct readBoundaryMotion {
    const math::Vec3* velocity_{nullptr};
    const math::Vec3* acceleration_{nullptr};

    __host__ __device__ BoundaryMotionStatistics operator()(int index) const noexcept
    {
        return evaluateMotionStatistics(velocity_[index], acceleration_[index]);
    }
};

struct combineBoundaryMotionStatistics {
    __host__ __device__ BoundaryMotionStatistics operator()(const BoundaryMotionStatistics& first, const BoundaryMotionStatistics& second) const noexcept
    {
        return {first.maximumVelocity_ > second.maximumVelocity_ ? first.maximumVelocity_ : second.maximumVelocity_,
                first.maximumAcceleration_ > second.maximumAcceleration_ ? first.maximumAcceleration_ : second.maximumAcceleration_,
                first.invalidValueCount_ + second.invalidValueCount_};
    }
};

struct ConstVirtualParticleDeviceView {
    const math::Real* volume_{nullptr};
    const math::Vec3* position_{nullptr};
    const math::Vec3* normal_{nullptr};
    const math::Vec3* velocity_{nullptr};
    const math::Vec3* acceleration_{nullptr};
};

struct ConstLSParticleKinematicsView {
    const math::Quaternion* orientation_;
    const math::Vec3* velocity_;
    const math::Vec3* angularVelocity_;

    __device__ math::Vec3 pointVelocity(int owner, const math::Vec3& localPosition) const noexcept
    {
        const auto leverArm = math::rotateUnit(orientation_[owner], localPosition);
        return execution::calculateVirtualParticleVelocity(velocity_[owner], angularVelocity_[owner], leverArm);
    }
};

ConstLSParticleKinematicsView makeLSParticleKinematicsView(const LSParticleContainer& particles) noexcept
{
    return {particles.device<rigidBody::orientationField>(),
            particles.device<rigidBody::velocityField>(),
            particles.device<rigidBody::angularVelocityField>()};
}

class uniformSpatialGridSearch
{
public:
    __device__ uniformSpatialGridSearch(const spatialGridContainer::const_device_type& spatialGrid,
                                        const math::Vec3& position,
                                        math::Real queryRadius,
                                        const math::periodicDomain& periodicDomain) noexcept
        : spatialGrid_(spatialGrid), periodicDomain_(periodicDomain)
    {
        const spatialGridLevel& level = spatialGrid_.levels_[0];
        const math::Vec3 local = math::hadamardProduct(periodicDomain_.wrapPosition(position) - spatialGrid_.minimumBoundary_, level.inverseCellSize_);
        const math::Vec3 extent = queryRadius * level.inverseCellSize_;
        execution::SPHGridAxisRange(cellBegin_.x, cellEnd_.x, local.x, extent.x, level.size_.x, periodicDomain_.periodicAxes_[0]);
        execution::SPHGridAxisRange(cellBegin_.y, cellEnd_.y, local.y, extent.y, level.size_.y, periodicDomain_.periodicAxes_[1]);
        execution::SPHGridAxisRange(cellBegin_.z, cellEnd_.z, local.z, extent.z, level.size_.z, periodicDomain_.periodicAxes_[2]);
        cell_ = cellBegin_;
    }

    __device__ bool next(int& particleIndex) noexcept
    {
        for (;;)
        {
            if (sortedIndex_ < sortedEnd_)
            {
                particleIndex = spatialGrid_.particleIndex_[sortedIndex_++];
                return true;
            }
            if (!loadNextCell())
            {
                return false;
            }
        }
    }

private:
    __device__ bool loadNextCell() noexcept
    {
        const spatialGridLevel& level = spatialGrid_.levels_[0];
        while (cellValid_)
        {
            const int hash = math::linearIndex(execution::SPHGridCell(cell_.x, level.size_.x, periodicDomain_.periodicAxes_[0]),
                                               execution::SPHGridCell(cell_.y, level.size_.y, periodicDomain_.periodicAxes_[1]),
                                               execution::SPHGridCell(cell_.z, level.size_.z, periodicDomain_.periodicAxes_[2]),
                                               level.size_.x,
                                               level.size_.y);
            advanceCell();
            const int cellIndex = level.occupiedCellBegin_ + hash;
            const int sortedIndex = spatialGrid_.cellSortedParticleIndexBegin_[cellIndex];
            const int sortedEnd = spatialGrid_.cellSortedParticleIndexEnd_[cellIndex];
            if (sortedIndex >= 0 && sortedEnd > sortedIndex)
            {
                sortedIndex_ = sortedIndex;
                sortedEnd_ = sortedEnd;
                return true;
            }
        }
        return false;
    }

    __device__ void advanceCell() noexcept
    {
        if (cell_.x < cellEnd_.x)
        {
            ++cell_.x;
            return;
        }
        cell_.x = cellBegin_.x;
        if (cell_.y < cellEnd_.y)
        {
            ++cell_.y;
            return;
        }
        cell_.y = cellBegin_.y;
        if (cell_.z < cellEnd_.z)
        {
            ++cell_.z;
            return;
        }
        cellValid_ = false;
    }

    const spatialGridContainer::const_device_type& spatialGrid_;
    const math::periodicDomain& periodicDomain_;
    int3 cellBegin_{0, 0, 0};
    int3 cellEnd_{0, 0, 0};
    int3 cell_{0, 0, 0};
    int sortedIndex_{0};
    int sortedEnd_{0};
    bool cellValid_{true};
};

__global__ void accumulateVirtualParticleVelocityKernel(virtualParticle::device_type virtualParticles,
                                                         ConstLSParticleKinematicsView LSParticles,
                                                         bool firstStep)
{
    const int index = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (index >= virtualParticles.size_)
        return;

    const int owner = virtualParticles.ownerLSParticleIndex_[index];
    const auto velocity = LSParticles.pointVelocity(owner, virtualParticles.localPosition_[index]);
    if (firstStep)
    {
        virtualParticles.acousticStartVelocity_[index] = velocity;
        virtualParticles.velocity_[index] = velocity;
    }
    else
    {
        virtualParticles.velocity_[index] += velocity;
    }
}

__global__ void prepareVirtualParticleKinematicsKernel(virtualParticle::device_type virtualParticles,
                                                       ConstLSParticleKinematicsView LSParticles,
                                                       const math::Vec3* ownerPositions,
                                                       int completedDEMSteps,
                                                       math::Real intervalDuration)
{
    const int index = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (index >= virtualParticles.size_)
        return;

    const int owner = virtualParticles.ownerLSParticleIndex_[index];
    const auto orientation = LSParticles.orientation_[owner];
    const auto leverArm = math::rotateUnit(orientation, virtualParticles.localPosition_[index]);
    virtualParticles.position_[index] = ownerPositions[owner] + leverArm;
    virtualParticles.normal_[index] = math::rotateUnit(orientation, virtualParticles.localNormal_[index]);
    const auto endVelocity = execution::calculateVirtualParticleVelocity(LSParticles.velocity_[owner], LSParticles.angularVelocity_[owner], leverArm);
    if (completedDEMSteps > 0)
    {
        virtualParticles.velocity_[index] = (1.0 / math::Real(completedDEMSteps)) * virtualParticles.velocity_[index];
        virtualParticles.acceleration_[index] = (endVelocity - virtualParticles.acousticStartVelocity_[index]) / intervalDuration;
    }
    else
    {
        virtualParticles.velocity_[index] = endVelocity;
        virtualParticles.acceleration_[index] = math::Vec3::zero();
    }
}

__global__ void collectSPHHydraulicLoadsFromLocalPositionsKernel(ForceAndTorque* hydraulicLoads,
                                                                 const int* virtualParticleOwners,
                                                                 const math::Vec3* virtualParticleLocalPositions,
                                                                 const math::Vec3* virtualParticleForces,
                                                                 const math::Quaternion* ownerOrientations,
                                                                 int virtualParticleCount)
{
    const int virtualParticleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (virtualParticleIndex >= virtualParticleCount)
        return;

    const auto force = virtualParticleForces[virtualParticleIndex];
    if (force == math::Vec3::zero())
        return;
    const int owner = virtualParticleOwners[virtualParticleIndex];
    const auto arm = math::rotateUnit(ownerOrientations[owner], virtualParticleLocalPositions[virtualParticleIndex]);

    auto& hydraulic = hydraulicLoads[owner];
    detail::atomicAddVec3(&hydraulic.force_, 0, force);
    detail::atomicAddVec3(&hydraulic.torque_, 0, math::cross(arm, force));
}

__global__ void collectSPHHydraulicLoadsFromWorldPositionsKernel(ForceAndTorque* hydraulicLoads,
                                                                 const int* virtualParticleOwners,
                                                                 const math::Vec3* virtualParticleWorldPositions,
                                                                 const math::Vec3* virtualParticleForces,
                                                                 const math::Vec3* torqueOrigins,
                                                                 int virtualParticleCount)
{
    const int virtualParticleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (virtualParticleIndex >= virtualParticleCount)
        return;

    const auto force = virtualParticleForces[virtualParticleIndex];
    if (force == math::Vec3::zero())
        return;
    const int owner = virtualParticleOwners[virtualParticleIndex];
    const auto arm = virtualParticleWorldPositions[virtualParticleIndex] - torqueOrigins[owner];

    auto& hydraulic = hydraulicLoads[owner];
    detail::atomicAddVec3(&hydraulic.force_, 0, force);
    detail::atomicAddVec3(&hydraulic.torque_, 0, math::cross(arm, force));
}

__global__ void addSPHForceAndTorqueKernel(math::Vec3* forces,
                                          math::Vec3* torques,
                                          const ForceAndTorque* hydraulic,
                                          int count)
{
    const int owner = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (owner >= count)
        return;

    forces[owner] += hydraulic[owner].force_;
    torques[owner] += hydraulic[owner].torque_;
}

__global__ void prepareSPHDensityAndFreeSurfaceKernel(SPHParticle::device_type particles,
                                                      const math::Vec3* wallPositions,
                                                      const math::Real* wallVolumes,
                                                      spatialGridContainer::const_device_type particleSpatialGrid,
                                                      spatialGridContainer::const_device_type virtualParticleSpatialGrid,
                                                      FluidInteractionParameters parameters,
                                                      math::Real neighborSearchRadius,
                                                      math::Real* newDensities)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
        return;

    const auto& periodicDomain = parameters.periodicDomain_;
    const auto position = particles.position_[particleIndex];
    const bool reinitializeDensity = particles.constrained_[particleIndex] == 0;
    const math::Real smoothingLength = parameters.smoothingLength_;
    const math::Real supportRadius = 2.0 * smoothingLength;
    const math::Real referenceVolume = parameters.particleMass_ / parameters.referenceDensity_;
    math::Real positionDivergence = 0.0;
    math::Real kernelSum = execution::wendlandKernel3D(0.0, smoothingLength);

    uniformSpatialGridSearch particleSearch(particleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    int neighborIndex = -1;
    while (particleSearch.next(neighborIndex))
    {
        if (neighborIndex == particleIndex)
            continue;
        const auto separation = periodicDomain.minimumImage(position - particles.position_[neighborIndex]);
        const math::Real neighborVolume = parameters.particleMass_ / execution::nonZeroDensity(particles.density_[neighborIndex]);
        positionDivergence += execution::freeSurfacePositionDivergenceContribution(separation, neighborVolume, smoothingLength);
        if (reinitializeDensity)
        {
            const math::Real distance = math::norm(separation);
            if (!(distance >= supportRadius))
                kernelSum += execution::wendlandKernel3D(distance, smoothingLength);
        }
    }

    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    while (wallSearch.next(neighborIndex))
    {
        const auto separation = periodicDomain.minimumImage(position - wallPositions[neighborIndex]);
        const math::Real volume = wallVolumes[neighborIndex];
        positionDivergence += execution::freeSurfacePositionDivergenceContribution(separation, volume, smoothingLength);
        if (reinitializeDensity)
            kernelSum += volume / referenceVolume * execution::wendlandKernel3D(math::norm(separation), smoothingLength);
    }

    particles.freeSurface_[particleIndex] = execution::isFreeSurface(positionDivergence) ? 1 : 0;
    if (reinitializeDensity)
        newDensities[particleIndex] = execution::reinitializedDensity(kernelSum, parameters.latticeKernelSum3D_, parameters.referenceDensity_);
}

__global__ void commitSPHReinitializedDensityKernel(SPHParticle::device_type particles,
                                                    const math::Real* newDensities,
                                                    math::Real referenceDensity,
                                                    math::Real soundSpeed)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_ || particles.constrained_[particleIndex] != 0)
        return;

    const math::Real density = newDensities[particleIndex];
    particles.density_[particleIndex] = density;
    particles.pressure_[particleIndex] = execution::computePressureFromDensity(density, referenceDensity, soundSpeed);
}

__global__ void computeSPHDensityRateKernel(SPHParticle::device_type particles,
                                            ConstVirtualParticleDeviceView virtualParticles,
                                            spatialGridContainer::const_device_type particleSpatialGrid,
                                            spatialGridContainer::const_device_type virtualParticleSpatialGrid,
                                            const FluidInteractionParameters parameters,
                                            math::Real neighborSearchRadius)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
        return;

    // Retain a failure across both split stages until the common state diagnostic observes it.
    auto& rate = particles.densityRate_[particleIndex];
    if (!math::isFinite(rate))
        return;
    if (particles.constrained_[particleIndex] != 0)
    {
        rate = 0.0;
        return;
    }

    const math::Vec3 position = particles.position_[particleIndex];
    const math::Vec3 velocity = particles.velocity_[particleIndex];
    const math::Real density = particles.density_[particleIndex];
    const math::Real pressure = particles.pressure_[particleIndex];
    math::Real densityRate = 0.0;

    uniformSpatialGridSearch particleSearch(particleSpatialGrid, position, neighborSearchRadius, parameters.periodicDomain_);
    int neighborIndex = -1;
    while (particleSearch.next(neighborIndex))
    {
        if (neighborIndex == particleIndex)
        {
            continue;
        }
        densityRate += execution::calculateFluidDensityRate(position,
                                                            velocity,
                                                            density,
                                                            pressure,
                                                            parameters.periodicDomain_.imagePosition(particles.position_[neighborIndex], position),
                                                            particles.velocity_[neighborIndex],
                                                            particles.density_[neighborIndex],
                                                            particles.pressure_[neighborIndex],
                                                            parameters.particleMass_,
                                                            parameters.referenceDensity_,
                                                            parameters.smoothingLength_,
                                                            parameters.soundSpeed_);
    }

    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, parameters.periodicDomain_);
    while (wallSearch.next(neighborIndex))
    {
        densityRate += execution::calculateWallDensityRate(position,
                                                           velocity,
                                                           density,
                                                           pressure,
                                                           parameters.periodicDomain_.imagePosition(virtualParticles.position_[neighborIndex], position),
                                                           virtualParticles.normal_[neighborIndex],
                                                           virtualParticles.velocity_[neighborIndex],
                                                           virtualParticles.acceleration_[neighborIndex],
                                                           virtualParticles.volume_[neighborIndex],
                                                           parameters.referenceDensity_,
                                                           parameters.smoothingLength_,
                                                           parameters.soundSpeed_,
                                                           parameters.gravity_);
    }
    rate = densityRate;
}

__global__ void integrateSPHDensityKernel(SPHParticle::device_type particles, math::Real referenceDensity, math::Real soundSpeed, math::Real timeStep)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_ || particles.constrained_[particleIndex] != 0)
        return;

    execution::integrateDensityAndPressure(particles.density_[particleIndex], particles.pressure_[particleIndex], particles.densityRate_[particleIndex], referenceDensity, soundSpeed, timeStep);
}

__global__ void updateSPHViscousForceKernel(SPHParticle::device_type particles,
                                            virtualParticle::device_type virtualParticles,
                                            spatialGridContainer::const_device_type particleSpatialGrid,
                                            spatialGridContainer::const_device_type virtualParticleSpatialGrid,
                                            FluidInteractionParameters parameters,
                                            math::Real neighborSearchRadius)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
        return;

    const auto& periodicDomain = parameters.periodicDomain_;
    const auto position = particles.position_[particleIndex];
    const auto velocity = particles.velocity_[particleIndex];
    const auto density = particles.density_[particleIndex];
    const auto mass = parameters.particleMass_;
    const auto smoothingLength = parameters.smoothingLength_;
    const auto viscosity = parameters.dynamicViscosity_;
    math::Vec3 acceleration = math::Vec3::zero();

    uniformSpatialGridSearch particleSearch(particleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    int neighborIndex = -1;
    while (particleSearch.next(neighborIndex))
    {
        if (neighborIndex == particleIndex)
            continue;
        const auto neighborPosition = periodicDomain.imagePosition(particles.position_[neighborIndex], position);
        acceleration += execution::calculateFluidViscousAcceleration(
            position, velocity, density, neighborPosition, particles.velocity_[neighborIndex], particles.density_[neighborIndex],
            mass, viscosity, smoothingLength);
    }

    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    while (wallSearch.next(neighborIndex))
    {
        const auto wallPosition = periodicDomain.imagePosition(virtualParticles.position_[neighborIndex], position);
        const auto wallAcceleration = execution::calculateWallViscousAcceleration(
            position, velocity, density, wallPosition, virtualParticles.velocity_[neighborIndex], virtualParticles.volume_[neighborIndex],
            viscosity, smoothingLength);
        acceleration += wallAcceleration;
        const auto reaction = execution::calculateWallForce(mass, wallAcceleration);
        if (reaction != math::Vec3::zero())
            detail::atomicAddVec3(virtualParticles.priorForce_, neighborIndex, reaction);
    }

    particles.priorForce_[particleIndex] = mass * acceleration;
}

__global__ void updateSPHPressureForceKernel(SPHParticle::device_type particles,
                                             virtualParticle::device_type virtualParticles,
                                             spatialGridContainer::const_device_type particleSpatialGrid,
                                             spatialGridContainer::const_device_type virtualParticleSpatialGrid,
                                             FluidInteractionParameters parameters,
                                             math::Real neighborSearchRadius)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
        return;

    const auto& periodicDomain = parameters.periodicDomain_;
    const auto position = particles.position_[particleIndex];
    const auto velocity = particles.velocity_[particleIndex];
    const auto density = particles.density_[particleIndex];
    const auto pressure = particles.pressure_[particleIndex];
    const auto mass = parameters.particleMass_;
    const auto smoothingLength = parameters.smoothingLength_;
    math::Vec3 acceleration = math::Vec3::zero();

    uniformSpatialGridSearch particleSearch(particleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    int neighborIndex = -1;
    while (particleSearch.next(neighborIndex))
    {
        if (neighborIndex == particleIndex)
            continue;
        const auto neighborPosition = periodicDomain.imagePosition(particles.position_[neighborIndex], position);
        acceleration += execution::calculateFluidPressureAcceleration(
            position, velocity, density, pressure, neighborPosition, particles.velocity_[neighborIndex], particles.density_[neighborIndex],
            particles.pressure_[neighborIndex], mass, parameters.referenceDensity_, smoothingLength, parameters.soundSpeed_);
    }

    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    while (wallSearch.next(neighborIndex))
    {
        const auto wallPosition = periodicDomain.imagePosition(virtualParticles.position_[neighborIndex], position);
        const auto wallAcceleration = execution::calculateWallPressureAcceleration(
            position, velocity, density, pressure, wallPosition, virtualParticles.normal_[neighborIndex], virtualParticles.velocity_[neighborIndex],
            virtualParticles.acceleration_[neighborIndex], virtualParticles.volume_[neighborIndex], parameters.referenceDensity_, smoothingLength,
            parameters.soundSpeed_, parameters.gravity_);
        acceleration += wallAcceleration;
        const auto reaction = execution::calculateWallForce(mass, wallAcceleration);
        if (reaction != math::Vec3::zero())
            detail::atomicAddVec3(virtualParticles.force_, neighborIndex, reaction);
    }

    particles.force_[particleIndex] = particles.priorForce_[particleIndex] + mass * acceleration;
}

__global__ void integrateSPHVelocityKernel(SPHParticle::device_type particles, math::Vec3 gravity, math::Real timeStep)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex < particles.size_)
    {
        execution::integrateVelocity(particles.velocity_[particleIndex], particles.force_[particleIndex], particles.inverseMass_[particleIndex], gravity, timeStep);
    }
}

__global__ void integrateSPHPositionKernel(SPHParticle::device_type particles, math::Real timeStep)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex < particles.size_)
    {
        execution::integratePosition(particles.position_[particleIndex], particles.velocity_[particleIndex], timeStep);
    }
}

int blockCount(int count) noexcept { return 1 + (count - 1) / blockSize; }

} // namespace

void launchAccumulateVirtualParticleVelocity(virtualParticleContainer& virtualParticles,
                                             const LSParticleContainer& LSParticles,
                                             bool firstStep,
                                             cudaStream_t stream)
{
    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
        return;

    accumulateVirtualParticleVelocityKernel<<<blockCount(count), blockSize, 0, stream>>>(
        deviceFields(virtualParticles), makeLSParticleKinematicsView(LSParticles), firstStep);
    host_device_detail::checkCuda(cudaGetLastError(), "accumulateVirtualParticleVelocityKernel launch");
}

void launchPrepareVirtualParticleKinematics(virtualParticleContainer& virtualParticles,
                                            const LSParticleContainer& LSParticles,
                                            int completedDEMSteps,
                                            math::Real intervalDuration,
                                            cudaStream_t stream)
{
    if (completedDEMSteps < 0)
        throw std::invalid_argument("The completed DEM step count for virtual-particle kinematics must be nonnegative.");
    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
        return;
    if (completedDEMSteps > 0 && (!math::isFinite(intervalDuration) || intervalDuration <= 0.0))
        throw std::invalid_argument("Completed boundary motion requires a positive finite duration.");

    prepareVirtualParticleKinematicsKernel<<<blockCount(count), blockSize, 0, stream>>>(
        deviceFields(virtualParticles), makeLSParticleKinematicsView(LSParticles), LSParticles.device<rigidBody::positionField>(),
        completedDEMSteps, intervalDuration);
    host_device_detail::checkCuda(cudaGetLastError(), "prepareVirtualParticleKinematicsKernel launch");
}

void launchCollectSPHHydraulicLoads(const virtualParticleContainer& virtualParticles,
                                   const LSParticleContainer& LSParticles,
                                   FluidForceAndTorqueContainer& loads,
                                   cudaStream_t stream)
{
    const std::size_t ownerCount = LSParticles.deviceSize();
    loads.resizeDevice(ownerCount);
    if (ownerCount == 0)
        return;

    auto* hydraulicLoads = loads.device<PackedForceAndTorque::valueField>();
    const auto byteCount = ownerCount * sizeof(ForceAndTorque);
    host_device_detail::checkCuda(cudaMemsetAsync(hydraulicLoads, 0, byteCount, stream), "cudaMemsetAsync SPH hydraulic loads");

    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
        return;

    collectSPHHydraulicLoadsFromLocalPositionsKernel<<<blockCount(count), blockSize, 0, stream>>>(
        hydraulicLoads, virtualParticles.device<virtualParticle::ownerLSParticleIndexField>(),
        virtualParticles.device<virtualParticle::localPositionField>(), virtualParticles.device<pointMass::forceField>(),
        LSParticles.device<rigidBody::orientationField>(), count);
    host_device_detail::checkCuda(cudaGetLastError(), "collectSPHHydraulicLoadsFromLocalPositionsKernel launch");
}

void launchCollectSPHHydraulicLoads(const virtualParticleContainer& virtualParticles,
                                   const math::Vec3* deviceTorqueOrigins,
                                   std::size_t ownerCount,
                                   FluidForceAndTorqueContainer& loads,
                                   cudaStream_t stream)
{
    if (ownerCount > 0 && virtualParticles.deviceSize() > 0 && !deviceTorqueOrigins)
        throw std::invalid_argument("Hybrid SPH load collection requires a device torque origin for each LS body.");
    loads.resizeDevice(ownerCount);
    if (ownerCount == 0)
        return;

    auto* hydraulicLoads = loads.device<PackedForceAndTorque::valueField>();
    const auto byteCount = ownerCount * sizeof(ForceAndTorque);
    host_device_detail::checkCuda(cudaMemsetAsync(hydraulicLoads, 0, byteCount, stream), "cudaMemsetAsync SPH hydraulic loads");

    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
        return;

    collectSPHHydraulicLoadsFromWorldPositionsKernel<<<blockCount(count), blockSize, 0, stream>>>(
        hydraulicLoads, virtualParticles.device<virtualParticle::ownerLSParticleIndexField>(),
        virtualParticles.device<pointMass::positionField>(), virtualParticles.device<pointMass::forceField>(),
        deviceTorqueOrigins, count);
    host_device_detail::checkCuda(cudaGetLastError(), "collectSPHHydraulicLoadsFromWorldPositionsKernel launch");
}

void launchAddSPHForceAndTorque(LSParticleContainer& particles, const FluidForceAndTorqueContainer& hydraulicLoads, cudaStream_t stream)
{
    if (hydraulicLoads.deviceSize() != particles.deviceSize())
        throw std::logic_error("The fluid force and torque buffer must match the LS particle count.");
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
        return;

    addSPHForceAndTorqueKernel<<<blockCount(count), blockSize, 0, stream>>>(
        particles.device<rigidBody::forceField>(), particles.device<rigidBody::torqueField>(),
        hydraulicLoads.device<PackedForceAndTorque::valueField>(), count);
    host_device_detail::checkCuda(cudaGetLastError(), "addSPHForceAndTorqueKernel launch");
}

void launchPrepareSPHDensityAndFreeSurface(SPHParticleContainer& particles,
                                           const virtualParticleContainer& virtualParticles,
                                           FluidNeighborhood& neighbors,
                                           const FluidInteractionParameters& parameters,
                                           math::Real neighborSearchRadius,
                                           cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
        return;

    auto* const newDensities = neighbors.deviceAdvectionDensities(particles.deviceCapacity());
    const auto particleFields = deviceFields(particles);
    prepareSPHDensityAndFreeSurfaceKernel<<<blockCount(count), blockSize, 0, stream>>>(
        particleFields, virtualParticles.device<pointMass::positionField>(), virtualParticles.device<virtualParticle::volumeField>(),
        neighbors.fluidGrid().device(), neighbors.wallGrid().device(), parameters, neighborSearchRadius, newDensities);
    host_device_detail::checkCuda(cudaGetLastError(), "prepareSPHDensityAndFreeSurfaceKernel launch");

    // Every surface classification must finish reading old densities before the commit.
    commitSPHReinitializedDensityKernel<<<blockCount(count), blockSize, 0, stream>>>(
        particleFields, newDensities, parameters.referenceDensity_, parameters.soundSpeed_);
    host_device_detail::checkCuda(cudaGetLastError(), "commitSPHReinitializedDensityKernel launch");
}

void launchUpdateSPHDensity(SPHParticleContainer& particles,
                            const virtualParticleContainer& virtualParticles,
                            const spatialGridContainer::const_device_type& particleSpatialGrid,
                            const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                            const FluidInteractionParameters& parameters,
                            math::Real neighborSearchRadius,
                            math::Real timeStep,
                            cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    const auto particleFields = deviceFields(particles);
    const ConstVirtualParticleDeviceView wallFields{
        virtualParticles.device<virtualParticle::volumeField>(),
        virtualParticles.device<pointMass::positionField>(),
        virtualParticles.device<virtualParticle::normalField>(),
        virtualParticles.device<pointMass::velocityField>(),
        virtualParticles.device<virtualParticle::accelerationField>()};
    computeSPHDensityRateKernel<<<blockCount(count), blockSize, 0, stream>>>(
        particleFields, wallFields, particleSpatialGrid, virtualParticleSpatialGrid, parameters, neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "computeSPHDensityRateKernel launch");
    integrateSPHDensityKernel<<<blockCount(count), blockSize, 0, stream>>>(particleFields, parameters.referenceDensity_, parameters.soundSpeed_, timeStep);
    host_device_detail::checkCuda(cudaGetLastError(), "integrateSPHDensityKernel launch");
}

void updateSPHViscousForce(SPHParticleContainer& particles,
                           virtualParticleContainer& virtualParticles,
                           const spatialGridContainer::const_device_type& particleSpatialGrid,
                           const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                           const FluidInteractionParameters& parameters,
                           math::Real neighborSearchRadius,
                           cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    const std::size_t virtualForceBytes = virtualParticles.deviceSize() * sizeof(math::Vec3);
    if (virtualForceBytes > 0)
    {
        host_device_detail::checkCuda(cudaMemsetAsync(virtualParticles.device<virtualParticle::priorForceField>(), 0, virtualForceBytes, stream), "cudaMemsetAsync virtual-particle prior force");
    }
    updateSPHViscousForceKernel<<<blockCount(count), blockSize, 0, stream>>>(
        deviceFields(particles), deviceFields(virtualParticles), particleSpatialGrid, virtualParticleSpatialGrid, parameters, neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "SPH viscosity and wall reaction launch");
}

void updateSPHPressureForce(SPHParticleContainer& particles,
                            virtualParticleContainer& virtualParticles,
                            const spatialGridContainer::const_device_type& particleSpatialGrid,
                            const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                            const FluidInteractionParameters& parameters,
                            math::Real neighborSearchRadius,
                            cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    const std::size_t virtualForceBytes = virtualParticles.deviceSize() * sizeof(math::Vec3);
    if (virtualForceBytes > 0)
    {
        host_device_detail::checkCuda(
            cudaMemcpyAsync(virtualParticles.device<pointMass::forceField>(), virtualParticles.device<virtualParticle::priorForceField>(), virtualForceBytes, cudaMemcpyDeviceToDevice, stream),
            "cudaMemcpyAsync virtual-particle prior force");
    }
    updateSPHPressureForceKernel<<<blockCount(count), blockSize, 0, stream>>>(
        deviceFields(particles), deviceFields(virtualParticles), particleSpatialGrid, virtualParticleSpatialGrid, parameters, neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "SPH pressure and wall reaction launch");
}

void launchIntegrateSPHVelocity(SPHParticleContainer& particles, const math::Vec3& gravity, math::Real timeStep, cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    integrateSPHVelocityKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(particles), gravity, timeStep);
    host_device_detail::checkCuda(cudaGetLastError(), "integrateSPHVelocityKernel launch");
}

void launchIntegrateSPHPosition(SPHParticleContainer& particles, math::Real timeStep, cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    integrateSPHPositionKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(particles), timeStep);
    host_device_detail::checkCuda(cudaGetLastError(), "integrateSPHPositionKernel launch");
}

math::Real maximumSPHNeighborDisplacementSquared(const SPHParticleContainer& particles,
                                                 const virtualParticleContainer& boundaries,
                                                 const NeighborReferencePositionContainer& reference,
                                                 cudaStream_t stream,
                                                 bool checkBoundary)
{
    const auto fluidSize = particles.deviceSize();
    const auto referenceSize = reference.deviceSize();
    if (fluidSize > referenceSize || boundaries.deviceSize() != referenceSize - fluidSize)
        return std::numeric_limits<math::Real>::infinity();

    const auto checkedSize = checkBoundary ? referenceSize : fluidSize;
    if (checkedSize == 0)
        return 0.0;
    if (checkedSize > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        return std::numeric_limits<math::Real>::infinity();

    const int fluidCount = static_cast<int>(fluidSize);
    const int count = static_cast<int>(checkedSize);
    const readNeighborDisplacement read{particles.device<pointMass::positionField>(),
                                        boundaries.device<pointMass::positionField>(),
                                        reference.device<NeighborReferencePosition::positionField>(),
                                        fluidCount};
    const auto begin = thrust::make_counting_iterator(0);
    thrustTemporaryStorage temporary;
    const math::Real result = thrust::transform_reduce(thrust::cuda::par(temporary.allocator()).on(stream), begin, begin + count, read, math::Real{0.0}, thrust::maximum<math::Real>{});
    temporary.check();
    host_device_detail::checkCuda(cudaGetLastError(), "SPH neighbor-displacement reduction");
    return result;
}

FluidStateStatistics calculateFluidStateStatistics(const SPHParticleContainer& particles, const math::Vec3& gravity, cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return {};
    }
    const auto begin = thrust::make_counting_iterator(0);
    const FluidStateStatistics initial{0.0, 0.0, std::numeric_limits<math::Real>::max(), 0.0, 0};
    const readFluidState read{particles.device<pointMass::velocityField>(),
                            particles.device<pointMass::forceField>(),
                            particles.device<pointMass::inverseMassField>(),
                            particles.device<SPHParticle::densityField>(),
                            particles.device<SPHParticle::pressureField>(),
                            particles.device<SPHParticle::densityRateField>(),
                            particles.device<pointMass::positionField>(),
                            gravity};
    thrustTemporaryStorage temporary;
    const FluidStateStatistics result = thrust::transform_reduce(thrust::cuda::par(temporary.allocator()).on(stream), begin, begin + count, read, initial, combineFluidStateStatistics{});
    temporary.check();
    host_device_detail::checkCuda(cudaGetLastError(), "SPH state-statistics reduction");
    return result;
}

BoundaryMotionStatistics calculateBoundaryMotionStatistics(const virtualParticleContainer& particles, cudaStream_t stream)
{
    const int count = static_cast<int>(particles.deviceSize());
    if (count <= 0)
    {
        return {};
    }
    const auto begin = thrust::make_counting_iterator(0);
    const readBoundaryMotion read{particles.device<pointMass::velocityField>(), particles.device<virtualParticle::accelerationField>()};
    thrustTemporaryStorage temporary;
    const BoundaryMotionStatistics result =
        thrust::transform_reduce(thrust::cuda::par(temporary.allocator()).on(stream), begin, begin + count, read, BoundaryMotionStatistics{}, combineBoundaryMotionStatistics{});
    temporary.check();
    host_device_detail::checkCuda(cudaGetLastError(), "SPH kinematics-statistics reduction");
    return result;
}

} // namespace fundem::cuda
