/**
 * @file sphInteraction.h
 * @brief Shared SPH stage parameters, neighbor data and boundary loads.
 */
#pragma once

#include "data/HostAoSDeviceSoA.h"
#include "interaction/neighborRange.h"
#include "math/PeriodicDomain.h"
#include "particle/LSParticle.h"
#include "particle/SPHParticle.h"
#include "particle/virtualParticle.h"

#if FUNDEM_HAS_CUDA
#include "particle/spatialGrid.h"
#endif

#include <cstddef>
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

FUNDEM_MATH_HD inline FluidStateStatistics evaluateFluidStateStatistics(
    const math::Vec3& velocity,
    const math::Vec3& acceleration,
    math::Real density,
    math::Real pressure,
    math::Real densityRate,
    const math::Vec3& position) noexcept
{
    const bool validVelocity = math::isFinite(velocity);
    const bool validAcceleration = math::isFinite(acceleration);
    const bool validDensity = math::isFinite(density);
    const math::Real finiteDensity = validDensity ? density : 0.0;
    const bool validState = validVelocity && validAcceleration && validDensity &&
                           math::isFinite(pressure) && math::isFinite(densityRate) && math::isFinite(position);
    return {validVelocity ? math::norm(velocity) : 0.0,
            validAcceleration ? math::norm(acceleration) : 0.0,
            finiteDensity, finiteDensity, validState ? 0 : 1};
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

/** Owns the host candidate lists and device search grids. */
class FluidNeighborhood
{
public:
    double deviceMemoryGB() const noexcept
    {
#if FUNDEM_HAS_CUDA
        return fluidGrid_.deviceMemoryGB() + wallGrid_.deviceMemoryGB();
#else
        return 0.0;
#endif
    }

    /** Builds the host candidate lists for an advection interval. */
    void buildCandidateLists(const SPHParticleContainer& particles,
                             const virtualParticleContainer& walls,
                             const math::Vec3& minimumBoundary,
                             const math::Vec3& maximumBoundary,
                             math::Real cellSize,
                             math::Real searchRadius,
                             const math::periodicDomain& periodicDomain = {});
    cpu::interactionAdjacency::Range fluidNeighbors(int particleIndex) const noexcept { return fluidNeighbors_.range(particleIndex); }
    cpu::interactionAdjacency::Range wallNeighbors(int particleIndex) const noexcept { return wallNeighbors_.range(particleIndex); }

#if FUNDEM_HAS_CUDA
    spatialGridContainer& fluidGrid() noexcept { return fluidGrid_; }
    const spatialGridContainer& fluidGrid() const noexcept { return fluidGrid_; }
    spatialGridContainer& wallGrid() noexcept { return wallGrid_; }
    const spatialGridContainer& wallGrid() const noexcept { return wallGrid_; }
#endif

private:
    cpu::interactionAdjacency fluidNeighbors_;
    cpu::interactionAdjacency wallNeighbors_;
#if FUNDEM_HAS_CUDA
    spatialGridContainer fluidGrid_;
    spatialGridContainer wallGrid_;
#endif
};

/** Paired world force and torque. */
struct ForceAndTorque {
    math::Vec3 force_{math::Vec3::zero()};
    math::Vec3 torque_{math::Vec3::zero()};
};
static_assert(std::is_standard_layout_v<ForceAndTorque> && sizeof(ForceAndTorque) == 2 * sizeof(math::Vec3));

/** Stores the fluid force and torque as one device field. */
struct PackedForceAndTorque {
    ForceAndTorque value_;
    struct valueField { inline static constexpr auto member = &PackedForceAndTorque::value_; };
    using DeviceLayout = deviceLayout<valueField>;
};
static_assert(sizeof(PackedForceAndTorque) == sizeof(ForceAndTorque));
using FluidForceAndTorqueContainer = hostAoSDeviceSoA<PackedForceAndTorque, PackedForceAndTorque::DeviceLayout>;

/** Adds the held fluid force and torque to the LS particles' mechanical loads. */
void addSPHForceAndTorque(LSParticleContainer& particles, const FluidForceAndTorqueContainer& hydraulicLoads);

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
void prepareSPHDensityAndFreeSurface(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& walls, const FluidInteractionParameters& parameters);
/** Advances density and pressure by one acoustic substep. */
void updateSPHDensity(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& walls, const FluidInteractionParameters& parameters, math::Real timeStep);
/** Updates the held viscous force and its wall reaction. */
void updateSPHViscousForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& walls, const FluidInteractionParameters& parameters);
/** Evaluates pressure force and corresponding wall reaction. */
void updateSPHPressureForce(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, virtualParticleContainer& walls, const FluidInteractionParameters& parameters);

/** Integrates fluid velocity for one acoustic substep. */
void integrateSPHVelocity(SPHParticleContainer& particles, const math::Vec3& gravity, math::Real timeStep);
/** Integrates fluid position for one acoustic substep. */
void integrateSPHPosition(SPHParticleContainer& particles, math::Real timeStep);
/** Reduces fluid extrema and invalid-state counts. */
FluidStateStatistics calculateFluidStateStatistics(const SPHParticleContainer& particles, const math::Vec3& gravity);
/** Returns the maximum predicted wall-point travel, or infinity for invalid motion. */
math::Real maximumBoundaryTravel(const virtualParticleContainer& walls, math::Real duration);

} // namespace fundem::cpu
