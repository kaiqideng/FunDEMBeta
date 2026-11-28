/**
 * @file sphInteraction.h
 * @brief Shared SPH stage parameters, search references and boundary loads.
 */
#pragma once

#include "data/HostAoSDeviceSoA.h"
#include "math/PeriodicDomain.h"
#include "particle/LSParticle.h"
#include "particle/SPHParticle.h"
#include "particle/virtualParticle.h"

#if FUNDEM_HAS_CUDA
#include "particle/spatialGrid.h"
#endif

#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

namespace fundem
{

/** Fluid-state extrema and validity counters produced by either backend. */
struct FluidStateStatistics {
    math::Real maximumVelocity_{0.0};     ///< Largest finite fluid speed.
    math::Real maximumAcceleration_{0.0}; ///< Largest finite acceleration including gravity.
    math::Real minimumDensity_{0.0};      ///< Smallest density used by the stability check.
    math::Real maximumDensity_{0.0};      ///< Largest finite density.
    int invalidValueCount_{0};            ///< Number of particles containing invalid state.
};

/** Virtual-boundary kinematic extrema and validity counters. */
struct BoundaryMotionStatistics {
    math::Real maximumVelocity_{0.0};     ///< Largest finite boundary speed.
    math::Real maximumAcceleration_{0.0}; ///< Largest finite boundary acceleration.
    int invalidValueCount_{0};            ///< Number of invalid virtual particles.
};

FUNDEM_MATH_HD inline BoundaryMotionStatistics evaluateMotionStatistics(
    const math::Vec3& velocity,
    const math::Vec3& acceleration) noexcept
{
    const bool validVelocity = math::isFinite(velocity);
    const bool validAcceleration = math::isFinite(acceleration);
    return {validVelocity ? math::norm(velocity) : 0.0,
            validAcceleration ? math::norm(acceleration) : 0.0,
            validVelocity && validAcceleration ? 0 : 1};
}

FUNDEM_MATH_HD inline FluidStateStatistics evaluateFluidStateStatistics(
    const math::Vec3& velocity,
    const math::Vec3& acceleration,
    math::Real density,
    math::Real pressure,
    math::Real densityRate,
    const math::Vec3& position) noexcept
{
    const auto kinematics = evaluateMotionStatistics(velocity, acceleration);
    const bool validDensity = math::isFinite(density);
    const math::Real finiteDensity = validDensity ? density : 0.0;
    const bool validState = kinematics.invalidValueCount_ == 0 && validDensity &&
                           math::isFinite(pressure) && math::isFinite(densityRate) && math::isFinite(position);
    return {kinematics.maximumVelocity_, kinematics.maximumAcceleration_,
            finiteDensity, finiteDensity, validState ? 0 : 1};
}

inline constexpr math::Real invalidSPHSquaredDisplacement = std::numeric_limits<math::Real>::infinity();

/** An invalid position invalidates the cached neighborhood. */
FUNDEM_MATH_HD inline math::Real finiteSPHSquaredDisplacement(
    const math::Vec3& position,
    const math::Vec3& reference) noexcept
{
    const auto displacement = position - reference;
    const math::Real squared = math::dot(displacement, displacement);
    return math::isFinite(squared) ? squared : invalidSPHSquaredDisplacement;
}

/** Immutable physical values shared by interaction stages. */
struct FluidInteractionParameters {
    math::Real smoothingLength_{0.0};        ///< Kernel smoothing length for this stage.
    math::Real particleMass_{0.0};           ///< Uniform fluid-particle mass.
    math::Real referenceDensity_{0.0};       ///< Equation-of-state reference density.
    math::Real latticeKernelSum3D_{0.0};     ///< Reference density reinitialization normalization.
    math::Real soundSpeed_{0.0};             ///< Artificial speed of sound.
    math::Real dynamicViscosity_{0.0};       ///< Uniform dynamic viscosity.
    math::Vec3 gravity_{math::Vec3::zero()}; ///< Uniform gravitational acceleration.
    math::periodicDomain periodicDomain_{};  ///< Translational images; physical particles are never duplicated.
};

/** Position at the most recent neighborhood build, independent of physical particle state. */
struct NeighborReferencePosition {
    math::Vec3 position_{math::Vec3::zero()}; ///< World position at the last search build.
    struct positionField { inline static constexpr auto member = &NeighborReferencePosition::position_; };
    using DeviceLayout = deviceLayout<positionField>;
};
using NeighborReferencePositionContainer = hostAoSDeviceSoA<NeighborReferencePosition, NeighborReferencePosition::DeviceLayout>;

/** Owns search data and reference positions for the active SPH backend. */
class FluidNeighborhood
{
public:
    struct NeighborRange
    {
        const int* first_{nullptr};
        const int* last_{nullptr};

        const int* begin() const noexcept { return first_; }
        const int* end() const noexcept { return last_; }
    };

    /** Forgets search validity while retaining allocated storage. */
    void invalidate() noexcept { valid_ = false; }
    bool valid() const noexcept { return valid_; }
    const NeighborReferencePositionContainer& positions() const noexcept { return positions_; }
    double deviceMemoryGB() const noexcept
    {
        double memory = positions_.deviceMemoryGB();
#if FUNDEM_HAS_CUDA
        memory += fluidGrid_.deviceMemoryGB() + wallGrid_.deviceMemoryGB();
        memory += static_cast<double>(deviceAdvectionDensityCapacity_) * sizeof(math::Real) / (1024.0 * 1024.0 * 1024.0);
#endif
        return memory;
    }

    /** Builds the host candidate lists and records the reference positions. */
    void buildHost(const SPHParticleContainer& particles,
                   const virtualParticleContainer& walls,
                   const math::Vec3& minimumBoundary,
                   const math::Vec3& maximumBoundary,
                   math::Real cellSize,
                   math::Real searchRadius,
                   const math::periodicDomain& periodicDomain = {});
    NeighborRange fluidNeighbors(int particleIndex) const noexcept { return fluidNeighbors_.range(particleIndex); }
    NeighborRange wallNeighbors(int particleIndex) const noexcept { return wallNeighbors_.range(particleIndex); }
    /** Reserves staged densities until the complete surface pass has read the old values. */
    math::Real* hostAdvectionDensities(std::size_t count)
    {
        advectionDensities_.resize(count);
        return advectionDensities_.data();
    }

#if FUNDEM_HAS_CUDA
    spatialGridContainer& fluidGrid() noexcept { return fluidGrid_; }
    const spatialGridContainer& fluidGrid() const noexcept { return fluidGrid_; }
    spatialGridContainer& wallGrid() noexcept { return wallGrid_; }
    const spatialGridContainer& wallGrid() const noexcept { return wallGrid_; }
    math::Real* deviceAdvectionDensities(std::size_t capacity)
    {
        if (capacity > deviceAdvectionDensityCapacity_)
        {
            deviceAdvectionDensities_.allocate(capacity);
            deviceAdvectionDensityCapacity_ = capacity;
        }
        return deviceAdvectionDensities_.data();
    }
    /** Captures device positions on the same stream as the grid build. */
    void captureDevice(const SPHParticleContainer& particles, const virtualParticleContainer& walls, cudaStream_t stream);
#endif

    /** Checks cached host neighbors. With @p checkBoundary false, wall positions must remain fixed. */
    bool needsRebuild(const SPHParticleContainer& particles, const virtualParticleContainer& walls, math::Real skin, bool checkBoundary = true) const;
    /** Tests a reduced displacement against the relative-motion allowance. */
    bool exceedsSkin(math::Real maximumSquaredDisplacement, math::Real skin) const noexcept
    {
        return !valid_ || !math::isFinite(maximumSquaredDisplacement) || skin < 0.0 || 4.0 * maximumSquaredDisplacement > skin * skin;
    }

private:
    struct NeighborList
    {
        NeighborRange range(int particleIndex) const noexcept
        {
            if (indices_.empty())
                return {};
            const auto* first = indices_.data();
            return {first + offsets_[particleIndex], first + offsets_[particleIndex + 1]};
        }

        std::vector<int> offsets_; ///< Owner-to-neighbor range offsets with one sentinel.
        std::vector<int> indices_; ///< Flattened neighbor indices.
    };

    NeighborList fluidNeighbors_;
    NeighborList wallNeighbors_;
    std::vector<math::Real> advectionDensities_;
#if FUNDEM_HAS_CUDA
    spatialGridContainer fluidGrid_;
    spatialGridContainer wallGrid_;
    host_device_detail::deviceArray<math::Real> deviceAdvectionDensities_;
    std::size_t deviceAdvectionDensityCapacity_{0};
#endif
    NeighborReferencePositionContainer positions_; ///< Fluid positions followed by wall positions.
    bool valid_{false};                     ///< Whether reference positions match the cached search.
};

/** Paired world force and torque. */
struct ForceAndTorque {
    math::Vec3 force_{math::Vec3::zero()};
    math::Vec3 torque_{math::Vec3::zero()};

    const math::Vec3& force() const noexcept { return force_; }
    const math::Vec3& torque() const noexcept { return torque_; }
    void addForce(const math::Vec3& force) noexcept { force_ += force; }
    void addTorque(const math::Vec3& torque) noexcept { torque_ += torque; }
    void setForce(const math::Vec3& force) noexcept { force_ = force; }
    void setTorque(const math::Vec3& torque) noexcept { torque_ = torque; }

    struct forceField { inline static constexpr auto member = &ForceAndTorque::force_; };
    struct torqueField { inline static constexpr auto member = &ForceAndTorque::torque_; };
    using DeviceLayout = deviceLayout<forceField, torqueField>;
};
static_assert(std::is_standard_layout_v<ForceAndTorque> && sizeof(ForceAndTorque) == 2 * sizeof(math::Vec3));
using AppliedLoadContainer = hostAoSDeviceSoA<ForceAndTorque, ForceAndTorque::DeviceLayout>;

/** Stores the fluid force and torque as one device field. */
struct PackedForceAndTorque {
    ForceAndTorque value_;
    struct valueField { inline static constexpr auto member = &PackedForceAndTorque::value_; };
    using DeviceLayout = deviceLayout<valueField>;
};
static_assert(sizeof(PackedForceAndTorque) == sizeof(ForceAndTorque));
using FluidForceAndTorqueContainer = hostAoSDeviceSoA<PackedForceAndTorque, PackedForceAndTorque::DeviceLayout>;

/** Combines mechanical and hydraulic loads for the next kick. */
void composeSPHLoads(const LSParticleContainer& particles, const FluidForceAndTorqueContainer& hydraulicLoads,
                     AppliedLoadContainer& appliedLoads);

/** Tracks virtual-particle motion and the ranges grouped by LS owner. */
class VirtualParticleMotion
{
public:
    using Vec3 = math::Vec3;

    void reset() noexcept;
    /** Builds grouped owner ranges and publishes startup kinematics. */
    void initialize(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles);
    /** Saves the first DEM left-endpoint velocity and accumulates later samples. */
    void accumulateVelocity(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, bool firstStep);
    /** Publishes endpoint geometry, mean velocity and the completed interval's velocity difference. */
    void prepareKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles,
                           int completedDEMSteps, math::Real intervalDuration);
    /** Reduces virtual-particle reaction forces and torques by LS owner. */
    void collectForceAndTorque(const virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles,
                               FluidForceAndTorqueContainer& hydraulicLoads) const;
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    /** Averages host kinematics and uploads only the fields required by Hybrid SPH. */
    void prepareDeviceKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles,
                                 int completedDEMSteps, math::Real intervalDuration, cudaStream_t stream);
#endif

private:
    std::vector<int> ownerOffsets_; ///< Virtual-particle ranges grouped by LS owner.
};

} // namespace fundem

namespace fundem::cpu
{

/** Resets forces and density rate, and computes pressure from the current density. */
void initializeSPHParticles(SPHParticleContainer& particles, math::Real referenceDensity, math::Real soundSpeed);

/** Classifies the free surface using old densities and reinitializes unconstrained densities. */
void prepareSPHDensityAndFreeSurface(FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& walls, const FluidInteractionParameters& parameters);
/** Advances density and pressure by one acoustic substep. */
void updateSPHDensity(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& walls, const FluidInteractionParameters& parameters, math::Real timeStep);
/** Evaluates viscosity, gravity-independent prior force, and wall reaction. */
void updateSPHPriorForceAndBoundaryForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& walls, const FluidInteractionParameters& parameters);
/** Evaluates pressure force and corresponding wall reaction. */
void updateSPHPressureForceAndBoundaryForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& walls, const FluidInteractionParameters& parameters);

/** Integrates fluid velocity for one acoustic substep. */
void integrateSPHVelocity(SPHParticleContainer& particles, const math::Vec3& gravity, math::Real timeStep);
/** Integrates fluid position for one acoustic substep. */
void integrateSPHPosition(SPHParticleContainer& particles, math::Real timeStep);
/** Reduces fluid extrema and invalid-state counts. */
FluidStateStatistics calculateFluidStateStatistics(const SPHParticleContainer& particles, const math::Vec3& gravity);
/** Reduces boundary kinematic extrema and invalid-state counts. */
BoundaryMotionStatistics calculateBoundaryMotionStatistics(const virtualParticleContainer& walls);

} // namespace fundem::cpu
