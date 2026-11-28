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
        return evaluateBoundaryMotionStatistics(velocity_[index], acceleration_[index]);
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

struct ConstLSParticleDeviceView {
    const math::Vec3* position_{nullptr};
    const math::Quaternion* orientation_{nullptr};
    const math::Vec3* velocity_{nullptr};
    const math::Vec3* angularVelocity_{nullptr};
    const math::Vec3* force_{nullptr};
    const math::Vec3* torque_{nullptr};
    const math::Real* inverseMass_{nullptr};
    const math::Mat3* inertiaTensor_{nullptr};
    const math::Mat3* inverseInertiaTensor_{nullptr};
};

ConstVirtualParticleDeviceView makeVirtualParticleDeviceView(const virtualParticleContainer& particles) noexcept
{
    return {particles.device<virtualParticle::volumeField>(),
            particles.device<pointMass::positionField>(),
            particles.device<virtualParticle::normalField>(),
            particles.device<pointMass::velocityField>(),
            particles.device<virtualParticle::accelerationField>()};
}

ConstLSParticleDeviceView makeLSParticleDeviceView(const LSParticleContainer& particles) noexcept
{
    return {particles.device<rigidBody::positionField>(),
            particles.device<rigidBody::orientationField>(),
            particles.device<rigidBody::velocityField>(),
            particles.device<rigidBody::angularVelocityField>(),
            particles.device<rigidBody::forceField>(),
            particles.device<rigidBody::torqueField>(),
            particles.device<rigidBody::inverseMassField>(),
            particles.device<rigidBody::inertiaTensorField>(),
            particles.device<rigidBody::inverseInertiaTensorField>()};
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

__global__ void accumulateVirtualParticleKinematicsKernel(virtualParticle::device_type virtualParticles,
                                                          ConstLSParticleDeviceView LSParticles,
                                                          math::Vec3 gravity,
                                                          math::Real timeStep,
                                                          const unsigned char* prescribedOwners)
{
    const int virtualParticleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (virtualParticleIndex >= virtualParticles.size_)
    {
        return;
    }
    const int ownerIndex = virtualParticles.ownerLSParticleIndex_[virtualParticleIndex];
    const math::Real inverseMass = prescribedOwners && prescribedOwners[ownerIndex] != 0 ? 0.0 : LSParticles.inverseMass_[ownerIndex];
    if (inverseMass <= 0.0 && timeStep > 0.0)
    {
        const math::Vec3 leverArm = math::rotateUnit(LSParticles.orientation_[ownerIndex], virtualParticles.localPosition_[virtualParticleIndex]);
        const math::Vec3 velocity = execution::calculateVirtualParticleVelocity(LSParticles.velocity_[ownerIndex], LSParticles.angularVelocity_[ownerIndex], leverArm);
        execution::accumulatePrescribedSPHKinematics(virtualParticles.velocity_[virtualParticleIndex],
                                                     virtualParticles.acceleration_[virtualParticleIndex],
                                                     virtualParticles.previousKinematicsVelocity_[virtualParticleIndex],
                                                     velocity,
                                                     timeStep);
        return;
    }
    execution::accumulateVirtualParticleVelocityAndAcceleration(virtualParticles.velocity_[virtualParticleIndex],
                                                                virtualParticles.acceleration_[virtualParticleIndex],
                                                                virtualParticles.localPosition_[virtualParticleIndex],
                                                                LSParticles.orientation_[ownerIndex],
                                                                LSParticles.velocity_[ownerIndex],
                                                                LSParticles.angularVelocity_[ownerIndex],
                                                                LSParticles.force_[ownerIndex],
                                                                LSParticles.torque_[ownerIndex],
                                                                inverseMass,
                                                                LSParticles.inertiaTensor_[ownerIndex],
                                                                LSParticles.inverseInertiaTensor_[ownerIndex],
                                                                gravity);
}

__global__ void resetVirtualParticleKinematicsReferenceKernel(virtualParticle::device_type virtualParticles, ConstLSParticleDeviceView LSParticles)
{
    const int index = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (index >= virtualParticles.size_)
        return;
    const int owner = virtualParticles.ownerLSParticleIndex_[index];
    const math::Vec3 leverArm = math::rotateUnit(LSParticles.orientation_[owner], virtualParticles.localPosition_[index]);
    virtualParticles.previousKinematicsVelocity_[index] =
        execution::calculateVirtualParticleVelocity(LSParticles.velocity_[owner], LSParticles.angularVelocity_[owner], leverArm);
}

__global__ void prepareVirtualParticleKinematicsKernel(virtualParticle::device_type virtualParticles,
                                                       ConstLSParticleDeviceView LSParticles,
                                                       math::Vec3 gravity,
                                                       int completedDEMSteps,
                                                       const unsigned char* prescribedOwners)
{
    const int virtualParticleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (virtualParticleIndex >= virtualParticles.size_)
    {
        return;
    }
    const int ownerIndex = virtualParticles.ownerLSParticleIndex_[virtualParticleIndex];
    execution::calculateVirtualParticlePositionAndNormal(virtualParticles.position_[virtualParticleIndex],
                                                         virtualParticles.normal_[virtualParticleIndex],
                                                         virtualParticles.localPosition_[virtualParticleIndex],
                                                         virtualParticles.localNormal_[virtualParticleIndex],
                                                         LSParticles.position_[ownerIndex],
                                                         LSParticles.orientation_[ownerIndex]);
    if (completedDEMSteps > 0)
    {
        const math::Real inverseCompletedDEMSteps = 1.0 / math::Real(completedDEMSteps);
        virtualParticles.velocity_[virtualParticleIndex] *= inverseCompletedDEMSteps;
        virtualParticles.acceleration_[virtualParticleIndex] *= inverseCompletedDEMSteps;
    }
    else
    {
        virtualParticles.velocity_[virtualParticleIndex] = math::Vec3::zero();
        virtualParticles.acceleration_[virtualParticleIndex] = math::Vec3::zero();
        const math::Real inverseMass = prescribedOwners && prescribedOwners[ownerIndex] != 0 ? 0.0 : LSParticles.inverseMass_[ownerIndex];
        execution::accumulateVirtualParticleVelocityAndAcceleration(virtualParticles.velocity_[virtualParticleIndex],
                                                                    virtualParticles.acceleration_[virtualParticleIndex],
                                                                    virtualParticles.localPosition_[virtualParticleIndex],
                                                                    LSParticles.orientation_[ownerIndex],
                                                                    LSParticles.velocity_[ownerIndex],
                                                                    LSParticles.angularVelocity_[ownerIndex],
                                                                    LSParticles.force_[ownerIndex],
                                                                    LSParticles.torque_[ownerIndex],
                                                                    inverseMass,
                                                                    LSParticles.inertiaTensor_[ownerIndex],
                                                                    LSParticles.inverseInertiaTensor_[ownerIndex],
                                                                    gravity);
    }
}

__global__ void collectSPHHydraulicLoadsKernel(Wrench* hydraulicLoads,
                                               const int* virtualParticleOwners,
                                               const math::Vec3* virtualParticleLocalPositions,
                                               const math::Vec3* virtualParticleForces,
                                               const math::Quaternion* ownerOrientations,
                                               int virtualParticleCount)
{
    const int virtualParticleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (virtualParticleIndex >= virtualParticleCount)
        return;

    const int owner = virtualParticleOwners[virtualParticleIndex];
    const auto force = virtualParticleForces[virtualParticleIndex];
    const auto arm = math::rotateUnit(ownerOrientations[owner], virtualParticleLocalPositions[virtualParticleIndex]);
    auto& hydraulic = hydraulicLoads[owner];
    detail::atomicAddVec3(&hydraulic.force_, 0, force);
    detail::atomicAddVec3(&hydraulic.torque_, 0, math::cross(arm, force));
}

__global__ void composeSPHLoadsKernel(math::Vec3* LSForces,
                                     math::Vec3* LSTorques,
                                     Wrench* baseLoads,
                                     const Wrench* hydraulicLoads,
                                     int count,
                                     bool captureBase)
{
    const int owner = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (owner >= count)
        return;

    auto& base = baseLoads[owner];
    const auto& hydraulic = hydraulicLoads[owner];
    if (captureBase)
        base = {LSForces[owner], LSTorques[owner]};
    LSForces[owner] = base.force_ + hydraulic.force_;
    LSTorques[owner] = base.torque_ + hydraulic.torque_;
}

__global__ void updateSPHFreeSurfaceKernel(SPHParticle::device_type particles,
                                           ConstVirtualParticleDeviceView virtualParticles,
                                           spatialGridContainer::const_device_type particleSpatialGrid,
                                           spatialGridContainer::const_device_type virtualParticleSpatialGrid,
                                           const FluidInteractionParameters parameters,
                                           math::Real neighborSearchRadius)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
    {
        return;
    }
    const math::Vec3 position = particles.position_[particleIndex];
    math::Real positionDivergence = 0.0;

    uniformSpatialGridSearch particleSearch(particleSpatialGrid, position, neighborSearchRadius, parameters.periodicDomain_);
    int neighborIndex = -1;
    while (particleSearch.next(neighborIndex))
    {
        if (neighborIndex == particleIndex)
        {
            continue;
        }
        const math::Real neighborVolume = parameters.particleMass_ / execution::nonZeroDensity(particles.density_[neighborIndex]);
        positionDivergence += execution::freeSurfacePositionDivergenceContribution(parameters.periodicDomain_.minimumImage(position - particles.position_[neighborIndex]), neighborVolume, parameters.smoothingLength_);
    }

    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, parameters.periodicDomain_);
    while (wallSearch.next(neighborIndex))
    {
        positionDivergence += execution::freeSurfacePositionDivergenceContribution(parameters.periodicDomain_.minimumImage(position - virtualParticles.position_[neighborIndex]),
                                                                                   virtualParticles.volume_[neighborIndex],
                                                                                   parameters.smoothingLength_);
    }
    particles.freeSurface_[particleIndex] = execution::isFreeSurface(positionDivergence) ? 1 : 0;
}

__global__ void reinitializeSPHDensityKernel(SPHParticle::device_type particles,
                                             ConstVirtualParticleDeviceView virtualParticles,
                                             spatialGridContainer::const_device_type particleSpatialGrid,
                                             spatialGridContainer::const_device_type virtualParticleSpatialGrid,
                                             const FluidInteractionParameters parameters,
                                             math::Real neighborSearchRadius)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
    {
        return;
    }
    if (particles.constrained_[particleIndex] != 0)
    {
        return;
    }
    const math::Vec3 position = particles.position_[particleIndex];
    const math::Real supportRadius = 2.0 * parameters.smoothingLength_;
    const math::Real referenceVolume = parameters.particleMass_ / parameters.referenceDensity_;
    math::Real kernelSum = execution::wendlandKernel3D(0.0, parameters.smoothingLength_);
    uniformSpatialGridSearch particleSearch(particleSpatialGrid, position, neighborSearchRadius, parameters.periodicDomain_);
    int neighborIndex = -1;
    while (particleSearch.next(neighborIndex))
    {
        if (neighborIndex == particleIndex)
        {
            continue;
        }
        const math::Real neighborDistance = math::norm(parameters.periodicDomain_.minimumImage(position - particles.position_[neighborIndex]));
        if (neighborDistance >= supportRadius)
        {
            continue;
        }
        kernelSum += execution::wendlandKernel3D(neighborDistance, parameters.smoothingLength_);
    }

    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, parameters.periodicDomain_);
    while (wallSearch.next(neighborIndex))
    {
        kernelSum += virtualParticles.volume_[neighborIndex] / referenceVolume *
                     execution::wendlandKernel3D(math::norm(parameters.periodicDomain_.minimumImage(position - virtualParticles.position_[neighborIndex])), parameters.smoothingLength_);
    }

    const math::Real density = execution::reinitializedDensity(kernelSum, parameters.latticeKernelSum3D_, parameters.referenceDensity_);
    particles.density_[particleIndex] = density;
    particles.pressure_[particleIndex] = execution::computePressureFromDensity(density, parameters.referenceDensity_, parameters.soundSpeed_);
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
    {
        return;
    }
    if (particles.constrained_[particleIndex] != 0)
    {
        if (math::isFinite(particles.densityRate_[particleIndex]))
            particles.densityRate_[particleIndex] = 0.0;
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
    // Retain a failure across both split stages until the common state diagnostic observes it.
    if (math::isFinite(particles.densityRate_[particleIndex]))
        particles.densityRate_[particleIndex] = densityRate;
}

__global__ void integrateSPHDensityKernel(SPHParticle::device_type particles, math::Real referenceDensity, math::Real soundSpeed, math::Real timeStep)
{
    const int particleIndex = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (particleIndex >= particles.size_)
    {
        return;
    }
    if (particles.constrained_[particleIndex] != 0)
    {
        return;
    }
    execution::integrateDensityAndPressure(particles.density_[particleIndex], particles.pressure_[particleIndex], particles.densityRate_[particleIndex], referenceDensity, soundSpeed, timeStep);
}

template <bool PressureStage>
__global__ void updateSPHForcesKernel(SPHParticle::device_type particles,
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
    const auto pressure = PressureStage ? particles.pressure_[particleIndex] : 0.0;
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
        const auto neighborVelocity = particles.velocity_[neighborIndex];
        const auto neighborDensity = particles.density_[neighborIndex];
        if constexpr (PressureStage)
            acceleration += execution::calculateFluidPressureAcceleration(
                position, velocity, density, pressure, neighborPosition, neighborVelocity, neighborDensity, particles.pressure_[neighborIndex],
                mass, parameters.referenceDensity_, smoothingLength, parameters.soundSpeed_);
        else
            acceleration += execution::calculateFluidViscousAcceleration(
                position, velocity, density, neighborPosition, neighborVelocity, neighborDensity, mass, parameters.dynamicViscosity_, smoothingLength);
    }

    auto* boundaryReaction = PressureStage ? virtualParticles.force_ : virtualParticles.priorForce_;
    uniformSpatialGridSearch wallSearch(virtualParticleSpatialGrid, position, neighborSearchRadius, periodicDomain);
    while (wallSearch.next(neighborIndex))
    {
        const auto wallPosition = periodicDomain.imagePosition(virtualParticles.position_[neighborIndex], position);
        const auto wallVelocity = virtualParticles.velocity_[neighborIndex];
        const auto wallVolume = virtualParticles.volume_[neighborIndex];
        math::Vec3 wallAcceleration;
        if constexpr (PressureStage)
            wallAcceleration = execution::calculateWallPressureAcceleration(
                position, velocity, density, pressure, wallPosition, virtualParticles.normal_[neighborIndex], wallVelocity,
                virtualParticles.acceleration_[neighborIndex], wallVolume, parameters.referenceDensity_, smoothingLength,
                parameters.soundSpeed_, parameters.gravity_);
        else
            wallAcceleration = execution::calculateWallViscousAcceleration(
                position, velocity, density, wallPosition, wallVelocity, wallVolume, parameters.dynamicViscosity_, smoothingLength);
        acceleration += wallAcceleration;
        detail::atomicAddVec3(boundaryReaction, neighborIndex, execution::calculateWallForce(mass, wallAcceleration));
    }

    if constexpr (PressureStage)
        particles.force_[particleIndex] = particles.priorForce_[particleIndex] + mass * acceleration;
    else
        particles.priorForce_[particleIndex] = mass * acceleration;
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

void launchClearVirtualParticleKinematics(virtualParticleContainer& virtualParticles, cudaStream_t stream)
{
    const std::size_t byteCount = virtualParticles.deviceSize() * sizeof(math::Vec3);
    if (byteCount == 0)
    {
        return;
    }
    host_device_detail::checkCuda(cudaMemsetAsync(virtualParticles.device<pointMass::velocityField>(), 0, byteCount, stream), "cudaMemsetAsync virtual-particle velocity");
    host_device_detail::checkCuda(cudaMemsetAsync(virtualParticles.device<virtualParticle::accelerationField>(), 0, byteCount, stream), "cudaMemsetAsync virtual-particle acceleration");
}

void launchAccumulateVirtualParticleKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const math::Vec3& gravity, math::Real timeStep, cudaStream_t stream, const unsigned char* prescribedOwners)
{
    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    accumulateVirtualParticleKinematicsKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(virtualParticles),
                                                                                           makeLSParticleDeviceView(LSParticles),
                                                                                           gravity,
                                                                                           timeStep,
                                                                                           prescribedOwners);
    host_device_detail::checkCuda(cudaGetLastError(), "accumulateVirtualParticleKinematicsKernel launch");
}

void launchResetVirtualParticleKinematicsReference(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, cudaStream_t stream)
{
    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
        return;
    resetVirtualParticleKinematicsReferenceKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(virtualParticles), makeLSParticleDeviceView(LSParticles));
    host_device_detail::checkCuda(cudaGetLastError(), "resetVirtualParticleKinematicsReferenceKernel launch");
}

void launchPrepareVirtualParticleKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const math::Vec3& gravity, int completedDEMSteps, cudaStream_t stream, const unsigned char* prescribedOwners)
{
    if (completedDEMSteps < 0)
    {
        throw std::invalid_argument("The completed DEM step count for virtual-particle kinematics must be nonnegative.");
    }
    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
    {
        return;
    }
    prepareVirtualParticleKinematicsKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(virtualParticles),
                                                                                        makeLSParticleDeviceView(LSParticles),
                                                                                        gravity,
                                                                                        completedDEMSteps,
                                                                                        prescribedOwners);
    host_device_detail::checkCuda(cudaGetLastError(), "prepareVirtualParticleKinematicsKernel launch");
}

void launchCollectSPHHydraulicLoads(const virtualParticleContainer& virtualParticles,
                                   const LSParticleContainer& LSParticles,
                                   LSBoundaryLoadContainer& loads,
                                   cudaStream_t stream)
{
    loads.resizeDevice(LSParticles.deviceSize());
    if (loads.deviceSize() == 0)
        return;

    auto* hydraulicLoads = loads.device<LSBoundaryLoads::hydraulicField>();
    const auto byteCount = loads.deviceSize() * sizeof(Wrench);
    host_device_detail::checkCuda(cudaMemsetAsync(hydraulicLoads, 0, byteCount, stream), "cudaMemsetAsync SPH hydraulic loads");

    const int count = static_cast<int>(virtualParticles.deviceSize());
    if (count <= 0)
        return;

    collectSPHHydraulicLoadsKernel<<<blockCount(count), blockSize, 0, stream>>>(
        hydraulicLoads, virtualParticles.device<virtualParticle::ownerLSParticleIndexField>(),
        virtualParticles.device<virtualParticle::localPositionField>(), virtualParticles.device<pointMass::forceField>(),
        LSParticles.device<rigidBody::orientationField>(), count);
    host_device_detail::checkCuda(cudaGetLastError(), "collectSPHHydraulicLoadsKernel launch");
}

void launchComposeSPHLoads(LSParticleContainer& LSParticles, LSBoundaryLoadContainer& loads, cudaStream_t stream, bool captureBase)
{
    if (loads.deviceSize() != LSParticles.deviceSize())
        throw std::logic_error("SPH owner loads must match the LS particle count.");
    const int count = static_cast<int>(loads.deviceSize());
    if (count <= 0)
        return;

    composeSPHLoadsKernel<<<blockCount(count), blockSize, 0, stream>>>(
        LSParticles.device<rigidBody::forceField>(), LSParticles.device<rigidBody::torqueField>(),
        loads.device<LSBoundaryLoads::baseField>(), loads.device<LSBoundaryLoads::hydraulicField>(), count, captureBase);
    host_device_detail::checkCuda(cudaGetLastError(), "composeSPHLoadsKernel launch");
}

void launchUpdateSPHFreeSurface(SPHParticleContainer& particles,
                                const virtualParticleContainer& virtualParticles,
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
    updateSPHFreeSurfaceKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(particles),
                                                                            makeVirtualParticleDeviceView(virtualParticles),
                                                                            particleSpatialGrid,
                                                                            virtualParticleSpatialGrid,
                                                                            parameters,
                                                                            neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "updateSPHFreeSurfaceKernel launch");
}

void launchReinitializeSPHDensity(SPHParticleContainer& particles,
                                  const virtualParticleContainer& virtualParticles,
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
    reinitializeSPHDensityKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(particles),
                                                                              makeVirtualParticleDeviceView(virtualParticles),
                                                                              particleSpatialGrid,
                                                                              virtualParticleSpatialGrid,
                                                                              parameters,
                                                                              neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "reinitializeSPHDensityKernel launch");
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
    computeSPHDensityRateKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(particles),
                                                                             makeVirtualParticleDeviceView(virtualParticles),
                                                                             particleSpatialGrid,
                                                                             virtualParticleSpatialGrid,
                                                                             parameters,
                                                                             neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "computeSPHDensityRateKernel launch");
    integrateSPHDensityKernel<<<blockCount(count), blockSize, 0, stream>>>(deviceFields(particles), parameters.referenceDensity_, parameters.soundSpeed_, timeStep);
    host_device_detail::checkCuda(cudaGetLastError(), "integrateSPHDensityKernel launch");
}

void launchUpdateSPHPriorForceAndBoundaryForce(SPHParticleContainer& particles,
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
    updateSPHForcesKernel<false><<<blockCount(count), blockSize, 0, stream>>>(
        deviceFields(particles), deviceFields(virtualParticles), particleSpatialGrid, virtualParticleSpatialGrid, parameters, neighborSearchRadius);
    host_device_detail::checkCuda(cudaGetLastError(), "SPH viscosity and wall reaction launch");
}

void launchUpdateSPHPressureForceAndBoundaryForce(SPHParticleContainer& particles,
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
    updateSPHForcesKernel<true><<<blockCount(count), blockSize, 0, stream>>>(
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
    host_device_detail::synchronize(stream);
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
    host_device_detail::synchronize(stream);
    return result;
}

} // namespace fundem::cuda
