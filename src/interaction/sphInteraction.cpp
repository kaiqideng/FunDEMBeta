#include "sphInteraction.h"

#include "execution/cpu/parallelPolicy.h"
#include "execution/sphFunctions.h"
#include "math/Indexing.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace fundem::cpu
{
namespace
{

using math::Real;
using math::Vec3;

struct gridEntry {
    int hash_{-1};
    int particleIndex_{-1};
};

class uniformSpatialGrid
{
public:
    template <class PositionGetter>
    uniformSpatialGrid(int particleCount, PositionGetter position, Vec3 minimumBoundary, Vec3 maximumBoundary, Real cellSize, const math::periodicDomain& periodicDomain)
        : minimumBoundary_(minimumBoundary), periodicDomain_(periodicDomain)
    {
        if (!math::isFinite(cellSize) || cellSize <= 0.0)
            throw std::invalid_argument("The CPU SPH grid needs positive finite cell spacing.");
        inverseCellSize_ = Vec3{1.0 / cellSize};
        for (int axis = 0; axis < 3; ++axis)
            if (periodicDomain_.periodicAxes_[axis])
            {
                minimumBoundary_[axis] = periodicDomain_.minimum_[axis];
                maximumBoundary[axis] = periodicDomain_.minimum_[axis] + periodicDomain_.length_[axis];
            }
        const Vec3 extent = math::hadamardProduct(maximumBoundary - minimumBoundary_, inverseCellSize_);
        constexpr int maxIndex = std::numeric_limits<int>::max();
        if (!math::isFinite(extent) || extent.x < 0.0 || extent.y < 0.0 || extent.z < 0.0 || extent.x > maxIndex || extent.y > maxIndex || extent.z > maxIndex)
            throw std::length_error("The CPU SPH grid dimensions are out of range.");
        size_ = make_int3(std::max(1, static_cast<int>(std::ceil(extent.x))), std::max(1, static_cast<int>(std::ceil(extent.y))), std::max(1, static_cast<int>(std::ceil(extent.z))));
        if (size_.x > maxIndex / size_.y || size_.x * size_.y > maxIndex / size_.z)
            throw std::length_error("The CPU SPH grid has too many cells to index.");
        for (int axis = 0; axis < 3; ++axis)
            if (periodicDomain_.periodicAxes_[axis])
                inverseCellSize_[axis] = (axis == 0 ? size_.x : axis == 1 ? size_.y : size_.z) / periodicDomain_.length_[axis];

        std::vector<gridEntry> entries(static_cast<std::size_t>(particleCount));
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
        for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
        {
            entries[particleIndex] = {hash(position(particleIndex)), particleIndex};
        }
        std::sort(entries.begin(),
                  entries.end(),
                  [](const gridEntry& first, const gridEntry& second) { return first.hash_ < second.hash_ || (first.hash_ == second.hash_ && first.particleIndex_ < second.particleIndex_); });
        if (!entries.empty() && entries.front().hash_ < 0)
            throw std::runtime_error("Non-finite SPH position while building the CPU neighborhood.");

        particleIndices_.resize(entries.size());
        for (int sortedIndex = 0; sortedIndex < particleCount; ++sortedIndex)
        {
            const gridEntry& entry = entries[sortedIndex];
            particleIndices_[sortedIndex] = entry.particleIndex_;
            if (sortedIndex == 0 || entry.hash_ != entries[sortedIndex - 1].hash_)
            {
                cellHashes_.push_back(entry.hash_);
                cellOffsets_.push_back(sortedIndex);
            }
        }
        cellOffsets_.push_back(particleCount);
    }

    template <class Function> void forEachCandidate(const Vec3& position, Real searchRadius, Function function) const
    {
        const Vec3 local = math::hadamardProduct(periodicDomain_.wrapPosition(position) - minimumBoundary_, inverseCellSize_);
        const Vec3 searchExtent = searchRadius * inverseCellSize_;
        int3 begin, end;
        execution::SPHGridAxisRange(begin.x, end.x, local.x, searchExtent.x, size_.x, periodicDomain_.periodicAxes_[0]);
        execution::SPHGridAxisRange(begin.y, end.y, local.y, searchExtent.y, size_.y, periodicDomain_.periodicAxes_[1]);
        execution::SPHGridAxisRange(begin.z, end.z, local.z, searchExtent.z, size_.z, periodicDomain_.periodicAxes_[2]);
        for (int z = begin.z; z <= end.z; ++z)
        {
            for (int y = begin.y; y <= end.y; ++y)
            {
                for (int x = begin.x; x <= end.x; ++x)
                {
                    const int cellHash = math::linearIndex(execution::SPHGridCell(x, size_.x, periodicDomain_.periodicAxes_[0]),
                                                           execution::SPHGridCell(y, size_.y, periodicDomain_.periodicAxes_[1]),
                                                           execution::SPHGridCell(z, size_.z, periodicDomain_.periodicAxes_[2]),
                                                           size_.x,
                                                           size_.y);
                    const auto location = std::lower_bound(cellHashes_.begin(), cellHashes_.end(), cellHash);
                    if (location == cellHashes_.end() || *location != cellHash)
                    {
                        continue;
                    }
                    const int cellIndex = static_cast<int>(location - cellHashes_.begin());
                    for (int sortedIndex = cellOffsets_[cellIndex]; sortedIndex < cellOffsets_[cellIndex + 1]; ++sortedIndex)
                    {
                        function(particleIndices_[sortedIndex]);
                    }
                }
            }
        }
    }

private:
    static int clampCoordinate(Real coordinate, int size) noexcept
    {
        return coordinate >= size ? size - 1 : (coordinate > 0.0 ? static_cast<int>(std::floor(coordinate)) : 0);
    }

    int hash(const Vec3& position) const noexcept
    {
        if (!math::isFinite(position))
            return -1;
        const Vec3 local = math::hadamardProduct(periodicDomain_.wrapPosition(position) - minimumBoundary_, inverseCellSize_);
        const int x = clampCoordinate(local.x, size_.x);
        const int y = clampCoordinate(local.y, size_.y);
        const int z = clampCoordinate(local.z, size_.z);
        return math::linearIndex(x, y, z, size_.x, size_.y);
    }

    Vec3 minimumBoundary_{Vec3::zero()};
    Vec3 inverseCellSize_{Vec3::zero()};
    math::periodicDomain periodicDomain_{};
    int3 size_{1, 1, 1};
    std::vector<int> cellHashes_;
    std::vector<int> cellOffsets_;
    std::vector<int> particleIndices_;
};

template <class PositionGetter>
void buildNeighborList(std::vector<int>& offsets, std::vector<int>& indices, int particleCount, PositionGetter position,
                       const uniformSpatialGrid& neighborGrid, Real searchRadius, bool samePopulation)
{
    offsets.assign(static_cast<std::size_t>(particleCount) + 1, 0);
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        neighborGrid.forEachCandidate(position(particleIndex), searchRadius, [&](int neighborIndex)
        {
            if (!samePopulation || neighborIndex != particleIndex)
                ++offsets[particleIndex + 1];
        });
    }

    std::partial_sum(offsets.begin() + 1, offsets.end(), offsets.begin() + 1);
    indices.resize(static_cast<std::size_t>(offsets.back()));
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        int writeIndex = offsets[particleIndex];
        neighborGrid.forEachCandidate(position(particleIndex), searchRadius, [&](int neighborIndex)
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

void updateSPHFreeSurface(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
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
        Real positionDivergence = 0.0;
        for (const int neighbor : neighbors.fluidNeighbors(particleIndex))
        {
            const SPHParticle& neighborParticle = particleHost[neighbor];
            const Real neighborVolume = parameters.particleMass_ / execution::nonZeroDensity(neighborParticle.density());
            positionDivergence += execution::freeSurfacePositionDivergenceContribution(parameters.periodicDomain_.minimumImage(particle.position() - neighborParticle.position()),
                                                                                       neighborVolume,
                                                                                       parameters.smoothingLength_);
        }
        for (const int neighbor : neighbors.wallNeighbors(particleIndex))
        {
            const virtualParticle& wall = virtualParticleHost[neighbor];
            positionDivergence +=
                execution::freeSurfacePositionDivergenceContribution(parameters.periodicDomain_.minimumImage(particle.position() - wall.position()), wall.volume(), parameters.smoothingLength_);
        }
        particle.setFreeSurface(execution::isFreeSurface(positionDivergence));
    }
}

void reinitializeSPHDensity(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
{
    auto& particleHost = particles.host();
    const auto& virtualParticleHost = virtualParticles.host();
    const int particleCount = static_cast<int>(particleHost.size());
    const Real supportRadius = 2.0 * parameters.smoothingLength_;
    const Real referenceVolume = parameters.particleMass_ / parameters.referenceDensity_;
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
        Real kernelSum = execution::wendlandKernel3D(0.0, parameters.smoothingLength_);
        for (const int neighbor : neighbors.fluidNeighbors(particleIndex))
        {
            const Real distance = math::norm(parameters.periodicDomain_.minimumImage(particle.position() - particleHost[neighbor].position()));
            if (distance < supportRadius)
            {
                kernelSum += execution::wendlandKernel3D(distance, parameters.smoothingLength_);
            }
        }
        for (const int neighbor : neighbors.wallNeighbors(particleIndex))
        {
            const virtualParticle& wall = virtualParticleHost[neighbor];
            kernelSum +=
                wall.volume() / referenceVolume * execution::wendlandKernel3D(math::norm(parameters.periodicDomain_.minimumImage(particle.position() - wall.position())), parameters.smoothingLength_);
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

template <bool PressureStage>
static void updateSPHForceAndBoundaryForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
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
        if constexpr (PressureStage)
            wall.setForce(wall.priorForce());
        else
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
        const Real pressure = PressureStage ? particle.pressure() : 0.0;
        Vec3 acceleration = Vec3::zero();

        for (const int neighborIndex : neighbors.fluidNeighbors(particleIndex))
        {
            const SPHParticle& neighbor = particleHost[neighborIndex];
            const Vec3 neighborPosition = periodicDomain.imagePosition(neighbor.position(), position);
            if constexpr (PressureStage)
                acceleration += execution::calculateFluidPressureAcceleration(
                    position, velocity, density, pressure, neighborPosition, neighbor.velocity(), neighbor.density(), neighbor.pressure(),
                    mass, parameters.referenceDensity_, smoothingLength, parameters.soundSpeed_);
            else
                acceleration += execution::calculateFluidViscousAcceleration(
                    position, velocity, density, neighborPosition, neighbor.velocity(), neighbor.density(), mass, parameters.dynamicViscosity_, smoothingLength);
        }

        for (const int neighborIndex : neighbors.wallNeighbors(particleIndex))
        {
            virtualParticle& wall = wallHost[neighborIndex];
            const Vec3 wallPosition = periodicDomain.imagePosition(wall.position(), position);
            Vec3 wallAcceleration;
            if constexpr (PressureStage)
                wallAcceleration = execution::calculateWallPressureAcceleration(
                    position, velocity, density, pressure, wallPosition, wall.normal(), wall.velocity(), wall.acceleration(), wall.volume(),
                    parameters.referenceDensity_, smoothingLength, parameters.soundSpeed_, parameters.gravity_);
            else
                wallAcceleration = execution::calculateWallViscousAcceleration(
                    position, velocity, density, wallPosition, wall.velocity(), wall.volume(), parameters.dynamicViscosity_, smoothingLength);

            acceleration += wallAcceleration;
            Vec3& wallReaction = PressureStage ? wall.*pointMass::forceField::member : wall.*virtualParticle::priorForceField::member;
            addAtomic(wallReaction, execution::calculateWallForce(mass, wallAcceleration));
        }

        if constexpr (PressureStage)
            particle.setForce(particle.priorForce() + mass * acceleration);
        else
            particle.setPriorForce(mass * acceleration);
    }
}

void updateSPHPriorForceAndBoundaryForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
{
    updateSPHForceAndBoundaryForce<false>(neighbors, particles, virtualParticles, parameters);
}

void updateSPHPressureForceAndBoundaryForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& virtualParticles, const FluidInteractionParameters& parameters)
{
    updateSPHForceAndBoundaryForce<true>(neighbors, particles, virtualParticles, parameters);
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
        const auto sample = evaluateFluidStateStatistics(particle.velocity(), acceleration, particle.density(), particle.pressure(), particle.densityRate(), particle.position());
        maximumVelocity = std::max(maximumVelocity, sample.maximumVelocity_);
        maximumAcceleration = std::max(maximumAcceleration, sample.maximumAcceleration_);
        minimumDensity = std::min(minimumDensity, sample.minimumDensity_);
        maximumDensity = std::max(maximumDensity, sample.maximumDensity_);
        invalidValueCount += sample.invalidValueCount_;
    }
    return {maximumVelocity, maximumAcceleration, minimumDensity, maximumDensity, invalidValueCount};
}

BoundaryMotionStatistics calculateBoundaryMotionStatistics(const virtualParticleContainer& particles)
{
    const auto& particleHost = particles.host();
    const int particleCount = static_cast<int>(particleHost.size());
    Real maximumVelocity = 0.0;
    Real maximumAcceleration = 0.0;
    int invalidValueCount = 0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (particleCount >= parallelParticleThreshold) reduction(max : maximumVelocity, maximumAcceleration) reduction(+ : invalidValueCount)
#endif
    for (int particleIndex = 0; particleIndex < particleCount; ++particleIndex)
    {
        const virtualParticle& particle = particleHost[particleIndex];
        const auto sample = evaluateBoundaryMotionStatistics(particle.velocity(), particle.acceleration());
        maximumVelocity = std::max(maximumVelocity, sample.maximumVelocity_);
        maximumAcceleration = std::max(maximumAcceleration, sample.maximumAcceleration_);
        invalidValueCount += sample.invalidValueCount_;
    }
    return {maximumVelocity, maximumAcceleration, invalidValueCount};
}

} // namespace fundem::cpu

namespace fundem
{
namespace
{

math::Vec3 boundaryVelocity(const virtualParticle& sample, const LSParticle& owner)
{
    return owner.velocity() + math::cross(owner.angularVelocity(), math::rotateUnit(owner.orientation(), sample.localPosition()));
}

void accumulateBoundaryMotion(math::Vec3& velocity, math::Vec3& acceleration, const virtualParticle& sample, const LSParticle& owner, const math::Vec3& gravity, bool prescribed)
{
    const math::Real inverseMass = prescribed ? 0.0 : owner.inverseMass();
    execution::accumulateVirtualParticleVelocityAndAcceleration(velocity, acceleration, sample.localPosition(), owner.orientation(), owner.velocity(),
                                                                 owner.angularVelocity(), owner.force(), owner.torque(), inverseMass,
                                                                 owner.inertiaTensor(), owner.inverseInertiaTensor(), gravity);
}

} // namespace

void FluidNeighborhood::buildHost(const SPHParticleContainer& particles,
                                const virtualParticleContainer& walls,
                                const math::Vec3& minimumBoundary,
                                const math::Vec3& maximumBoundary,
                                math::Real cellSize,
                                math::Real searchRadius,
                                const math::periodicDomain& periodicDomain)
{
    invalidate();
    const auto& fluid = particles.host();
    const auto& boundary = walls.host();
    const int fluidCount = static_cast<int>(fluid.size());
    const int wallCount = static_cast<int>(boundary.size());
    const auto fluidPosition = [&](int index) -> const math::Vec3& { return fluid[index].position(); };
    const auto wallPosition = [&](int index) -> const math::Vec3& { return boundary[index].position(); };
    const cpu::uniformSpatialGrid fluidGrid(fluidCount, fluidPosition, minimumBoundary, maximumBoundary, cellSize, periodicDomain);
    const cpu::uniformSpatialGrid wallGrid(wallCount, wallPosition, minimumBoundary, maximumBoundary, cellSize, periodicDomain);
    cpu::buildNeighborList(fluidNeighbors_.offsets_, fluidNeighbors_.indices_, fluidCount, fluidPosition, fluidGrid, searchRadius, true);
    cpu::buildNeighborList(wallNeighbors_.offsets_, wallNeighbors_.indices_, fluidCount, fluidPosition, wallGrid, searchRadius, false);

    auto& reference = positions_.host();
    const std::size_t count = fluid.size() + boundary.size();
    reference.resize(count);
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (count >= cpu::parallelParticleThreshold)
#endif
    for (std::ptrdiff_t index = 0; index < static_cast<std::ptrdiff_t>(count); ++index)
        reference[index].position_ = index < fluidCount ? fluidPosition(static_cast<int>(index)) : wallPosition(static_cast<int>(index - fluidCount));
    valid_ = true;
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
void FluidNeighborhood::captureDevice(const SPHParticleContainer& particles, const virtualParticleContainer& boundaries, cudaStream_t stream)
{
    const auto fluidCount = particles.deviceSize();
    const auto boundaryCount = boundaries.deviceSize();
    positions_.resizeDevice(fluidCount + boundaryCount);
    auto* reference = positions_.device<NeighborReferencePosition::positionField>();
    if (fluidCount > 0)
        host_device_detail::checkCuda(cudaMemcpyAsync(reference, particles.device<pointMass::positionField>(), fluidCount * sizeof(math::Vec3), cudaMemcpyDeviceToDevice, stream), "SPH neighbor reference copy");
    if (boundaryCount > 0)
        host_device_detail::checkCuda(cudaMemcpyAsync(reference + fluidCount, boundaries.device<pointMass::positionField>(), boundaryCount * sizeof(math::Vec3), cudaMemcpyDeviceToDevice, stream), "SPH boundary reference copy");
    valid_ = true;
}
#endif

bool FluidNeighborhood::needsRebuild(const SPHParticleContainer& particles, const virtualParticleContainer& boundaries, math::Real skin, bool checkBoundary) const
{
    const auto& fluid = particles.host();
    const auto& wall = boundaries.host();
    const auto& reference = positions_.host();
    const std::size_t count = fluid.size() + wall.size();
    if (!valid_ || reference.size() != count || fluidNeighbors_.offsets_.size() != fluid.size() + 1)
        return true;
    const auto fluidCount = static_cast<std::ptrdiff_t>(fluid.size());
    const auto scanCount = static_cast<std::ptrdiff_t>(checkBoundary ? count : fluid.size());
    math::Real maximumSquaredDisplacement = 0.0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (scanCount >= cpu::parallelParticleThreshold) reduction(max : maximumSquaredDisplacement)
#endif
    for (std::ptrdiff_t index = 0; index < scanCount; ++index)
    {
        const math::Vec3& position = index < fluidCount ? fluid[index].position() : wall[index - fluidCount].position();
        const math::Real squared = finiteSPHSquaredDisplacement(position, reference[index].position_);
        maximumSquaredDisplacement = std::max(maximumSquaredDisplacement, squared);
    }
    if (!math::isFinite(maximumSquaredDisplacement))
        throw std::runtime_error("Non-finite SPH position while checking the neighborhood displacement.");
    return exceedsSkin(maximumSquaredDisplacement, skin);
}

void virtualParticleCoupling::reset() noexcept
{
    ownerOffsets_.clear();
    std::vector<SampleMotion>{}.swap(motion_);
    ownerLoads_.host().clear();
}

void virtualParticleCoupling::setPrescribedMotionMask(std::vector<unsigned char> mask, std::size_t ownerCount)
{
    if (!mask.empty() && mask.size() != ownerCount)
        throw std::invalid_argument("The prescribed LS motion mask must match the LS particle count.");
    prescribedMotionMask_ = std::move(mask);
}

bool virtualParticleCoupling::isMotionPrescribed(int ownerIndex) const noexcept
{
    const auto index = static_cast<std::size_t>(ownerIndex);
    return index < prescribedMotionMask_.size() && prescribedMotionMask_[index] != 0;
}

double virtualParticleCoupling::deviceMemoryGB() const noexcept
{
    double memory = ownerLoads_.deviceMemoryGB();
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    memory += static_cast<double>(devicePrescribedMotionCount_) / (1024.0 * 1024.0 * 1024.0);
#endif
    return memory;
}

void virtualParticleCoupling::initialize(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity)
{
    auto& virtualParticleHost = virtualParticles.host();
    const auto& LSParticleHost = LSParticles.host();
    const int ownerCount = static_cast<int>(LSParticleHost.size());

    ownerOffsets_.assign(LSParticleHost.size() + 1, 0);
    int previousOwner = -1;
    for (const auto& sample : virtualParticleHost)
    {
        const int owner = sample.ownerLSParticleIndex();
        if (owner < 0 || owner >= ownerCount || owner < previousOwner)
            throw std::invalid_argument("Virtual particles must be grouped by their LS owner.");
        ++ownerOffsets_[owner + 1];
        previousOwner = owner;
    }
    std::partial_sum(ownerOffsets_.begin(), ownerOffsets_.end(), ownerOffsets_.begin());

    std::vector<SampleMotion>{}.swap(motion_);
    ownerLoads_.host().assign(LSParticleHost.size(), {});
    prepareKinematics(virtualParticles, LSParticles, gravity, 0);
    resetKinematicsReference(virtualParticles, LSParticles);
}

void virtualParticleCoupling::accumulateKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity, math::Real timeStep)
{
    auto& virtualParticleHost = virtualParticles.host();
    const auto& LSParticleHost = LSParticles.host();
    if (motion_.size() != virtualParticleHost.size())
        motion_.assign(virtualParticleHost.size(), {});
    const int virtualParticleCount = static_cast<int>(virtualParticleHost.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (virtualParticleCount >= cpu::parallelParticleThreshold)
#endif
    for (int virtualParticleIndex = 0; virtualParticleIndex < virtualParticleCount; ++virtualParticleIndex)
    {
        virtualParticle& value = virtualParticleHost[virtualParticleIndex];
        const int ownerIndex = value.ownerLSParticleIndex();
        const LSParticle& owner = LSParticleHost[ownerIndex];
        auto& motion = motion_[virtualParticleIndex];
        const bool prescribed = isMotionPrescribed(ownerIndex);
        if ((prescribed || owner.inverseMass() <= 0.0) && timeStep > 0.0)
        {
            Vec3& previousVelocity = value.*virtualParticle::previousKinematicsVelocityField::member;
            execution::accumulatePrescribedSPHKinematics(
                motion.velocitySum_, motion.accelerationSum_, previousVelocity, boundaryVelocity(value, owner), timeStep);
            continue;
        }
        accumulateBoundaryMotion(motion.velocitySum_, motion.accelerationSum_, value, owner, gravity, prescribed);
    }
}

void virtualParticleCoupling::resetKinematicsReference(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles)
{
    const auto& owners = LSParticles.host();
    for (virtualParticle& sample : virtualParticles.host())
    {
        const LSParticle& owner = owners[sample.ownerLSParticleIndex()];
        sample.*virtualParticle::previousKinematicsVelocityField::member = boundaryVelocity(sample, owner);
    }
}

void virtualParticleCoupling::prepareKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity, int sampleCount)
{
    if (sampleCount < 0)
    {
        throw std::invalid_argument("The virtual-particle kinematics sample count must not be negative.");
    }
    auto& virtualParticleHost = virtualParticles.host();
    const auto& LSParticleHost = LSParticles.host();
    if (sampleCount > 0 && motion_.size() != virtualParticleHost.size())
        throw std::logic_error("Virtual-particle kinematics must be collected before averaging.");
    const int virtualParticleCount = static_cast<int>(virtualParticleHost.size());
    const math::Real inverseSampleCount = sampleCount > 0 ? 1.0 / math::Real(sampleCount) : 0.0;
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (virtualParticleCount >= cpu::parallelParticleThreshold)
#endif
    for (int virtualParticleIndex = 0; virtualParticleIndex < virtualParticleCount; ++virtualParticleIndex)
    {
        virtualParticle& value = virtualParticleHost[virtualParticleIndex];
        const LSParticle& owner = LSParticleHost[value.ownerLSParticleIndex()];
        Vec3 position;
        Vec3 normal;
        execution::calculateVirtualParticlePositionAndNormal(position, normal, value.localPosition(), value.localNormal(), owner.position(), owner.orientation());
        value.setPosition(position);
        value.setNormal(normal);
        if (sampleCount > 0)
        {
            const auto& motion = motion_[virtualParticleIndex];
            value.setVelocity(inverseSampleCount * motion.velocitySum_);
            value.setAcceleration(inverseSampleCount * motion.accelerationSum_);
        }
        else
        {
            Vec3 velocity = Vec3::zero();
            Vec3 acceleration = Vec3::zero();
            accumulateBoundaryMotion(velocity, acceleration, value, owner, gravity, isMotionPrescribed(value.ownerLSParticleIndex()));
            value.setVelocity(velocity);
            value.setAcceleration(acceleration);
        }
    }
}

void virtualParticleCoupling::collectForceAndTorque(const virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles)
{
    const auto& virtualParticleHost = virtualParticles.host();
    const auto& LSParticleHost = LSParticles.host();
    auto& ownerLoads = ownerLoads_.host();
    const int ownerCount = static_cast<int>(ownerLoads.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (ownerCount > 1 && static_cast<int>(virtualParticleHost.size()) >= cpu::parallelParticleThreshold)
#endif
    for (int ownerIndex = 0; ownerIndex < ownerCount; ++ownerIndex)
    {
        Wrench hydraulic;
        for (int offset = ownerOffsets_[ownerIndex]; offset < ownerOffsets_[ownerIndex + 1]; ++offset)
        {
            const virtualParticle& value = virtualParticleHost[offset];
            hydraulic.force_ += value.force();
            hydraulic.torque_ += math::cross(value.position() - LSParticleHost[ownerIndex].position(), value.force());
        }
        ownerLoads[ownerIndex].hydraulic_ = hydraulic;
    }
}

void virtualParticleCoupling::captureBaseLoads(const LSParticleContainer& LSParticles)
{
    const auto& LSParticleHost = LSParticles.host();
    auto& ownerLoads = ownerLoads_.host();
    const int ownerCount = static_cast<int>(ownerLoads.size());
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (ownerCount >= cpu::parallelParticleThreshold)
#endif
    for (int ownerIndex = 0; ownerIndex < ownerCount; ++ownerIndex)
    {
        ownerLoads[ownerIndex].base_ = {LSParticleHost[ownerIndex].force(), LSParticleHost[ownerIndex].torque()};
    }
}

void virtualParticleCoupling::composeLoads(LSParticleContainer& LSParticles) const
{
    const auto& ownerLoads = ownerLoads_.host();
    const int ownerCount = static_cast<int>(ownerLoads.size());
    auto& LSParticleHost = LSParticles.host();
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (ownerCount >= cpu::parallelParticleThreshold)
#endif
    for (int ownerIndex = 0; ownerIndex < ownerCount; ++ownerIndex)
    {
        const auto& load = ownerLoads[ownerIndex];
        LSParticleHost[ownerIndex].setForce(load.base_.force_ + load.hydraulic_.force_);
        LSParticleHost[ownerIndex].setTorque(load.base_.torque_ + load.hydraulic_.torque_);
    }
}

void virtualParticleCoupling::clearKinematics() noexcept
{
    for (auto& motion : motion_)
    {
        motion.velocitySum_ = Vec3::zero();
        motion.accelerationSum_ = Vec3::zero();
    }
}

#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA

void virtualParticleCoupling::uploadPrescribedMotionMask(cudaStream_t stream)
{
    const std::size_t count = prescribedMotionMask_.size();
    if (devicePrescribedMotionCount_ != count)
    {
        devicePrescribedMotionMask_.allocate(count);
        devicePrescribedMotionCount_ = count;
    }
    if (count > 0)
        host_device_detail::checkCuda(cudaMemcpyAsync(devicePrescribedMotionMask_.data(), prescribedMotionMask_.data(), count, cudaMemcpyHostToDevice, stream),
                                      "cudaMemcpyAsync");
}

void virtualParticleCoupling::prepareDeviceKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity, int sampleCount, cudaStream_t stream)
{
    prepareKinematics(virtualParticles, LSParticles, gravity, sampleCount);
    virtualParticles.copyHostFieldToDeviceAsync<pointMass::positionField>(stream);
    virtualParticles.copyHostFieldToDeviceAsync<virtualParticle::normalField>(stream);
    virtualParticles.copyHostFieldToDeviceAsync<pointMass::velocityField>(stream);
    virtualParticles.copyHostFieldToDeviceAsync<virtualParticle::accelerationField>(stream);
}

void virtualParticleCoupling::copyForceAndTorqueFromDevice(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, cudaStream_t stream)
{
    if (virtualParticles.deviceSize() > 0)
        virtualParticles.copyDeviceFieldToHost<pointMass::forceField>(stream);
    collectForceAndTorque(virtualParticles, LSParticles);
}

#endif

} // namespace fundem
