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
    int invalidValueCount_{0};            ///< Number of invalid boundary samples.
};

FUNDEM_MATH_HD inline BoundaryMotionStatistics evaluateBoundaryMotionStatistics(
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
    const auto kinematics = evaluateBoundaryMotionStatistics(velocity, acceleration);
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

#if FUNDEM_HAS_CUDA
    spatialGridContainer& fluidGrid() noexcept { return fluidGrid_; }
    const spatialGridContainer& fluidGrid() const noexcept { return fluidGrid_; }
    spatialGridContainer& wallGrid() noexcept { return wallGrid_; }
    const spatialGridContainer& wallGrid() const noexcept { return wallGrid_; }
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
#if FUNDEM_HAS_CUDA
    spatialGridContainer fluidGrid_;
    spatialGridContainer wallGrid_;
#endif
    NeighborReferencePositionContainer positions_; ///< Fluid positions followed by wall positions.
    bool valid_{false};                     ///< Whether reference positions match the cached search.
};

/** Paired world force and torque, transferred and cleared together. */
struct Wrench {
    math::Vec3 force_{math::Vec3::zero()};
    math::Vec3 torque_{math::Vec3::zero()};
};
static_assert(std::is_standard_layout_v<Wrench> && sizeof(Wrench) == 2 * sizeof(math::Vec3));

/** Holds the independent non-fluid and hydraulic wrenches of one LS body. */
struct LSBoundaryLoads {
    Wrench base_;
    Wrench hydraulic_;

    struct baseField { inline static constexpr auto member = &LSBoundaryLoads::base_; };
    struct hydraulicField { inline static constexpr auto member = &LSBoundaryLoads::hydraulic_; };
    using DeviceLayout = deviceLayout<baseField, hydraulicField>;
};
using LSBoundaryLoadContainer = hostAoSDeviceSoA<LSBoundaryLoads, LSBoundaryLoads::DeviceLayout>;

/** Owns host-side virtual-particle kinematics and per-LS-owner loads for both backends. */
class virtualParticleCoupling
{
public:
    using Vec3 = math::Vec3;

    /** Releases owner mappings and accumulator state while retaining the configured motion mask. */
    void reset() noexcept;
    /** Selects finite-mass owners that follow imposed motion when sampled by SPH. */
    void setPrescribedMotionMask(std::vector<unsigned char> mask, std::size_t ownerCount);
    bool isMotionPrescribed(int ownerIndex) const noexcept;
    /** Builds owner ranges and current kinematics from local samples grouped by LS owner. */
    void initialize(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity);
    /** Samples complete left-endpoint LS kinematics, before force assembly clears the loads. */
    void accumulateKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity, math::Real timeStep = 0.0);
    /** Starts the prescribed-motion difference at the complete initialized endpoint. */
    void resetKinematicsReference(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles);
    /** Refreshes the current boundary pose, using completed-interval averages or instantaneous kinematics when @p sampleCount is zero. */
    void prepareKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity, int sampleCount);
    /** Reduces virtual-particle reaction forces and torques by LS owner. */
    void collectForceAndTorque(const virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles);
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    /** Uploads the current owner mask before launching device kinematics. */
    void uploadPrescribedMotionMask(cudaStream_t stream);
    const unsigned char* devicePrescribedMotionMask() const noexcept { return devicePrescribedMotionMask_.data(); }
    /** Averages host kinematics and uploads only the fields required by device SPH. */
    void prepareDeviceKinematics(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, const Vec3& gravity, int sampleCount, cudaStream_t stream);
    /** Downloads the boundary force field and reduces it through the common host owner mapping. */
    void copyForceAndTorqueFromDevice(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, cudaStream_t stream);
#endif
    /** Captures the newly assembled non-fluid force and torque. */
    void captureBaseLoads(const LSParticleContainer& LSParticles);
    /** Sets total force and torque from the saved base and held fluid reactions. */
    void composeLoads(LSParticleContainer& LSParticles) const;
    LSBoundaryLoadContainer& ownerLoads() noexcept { return ownerLoads_; }
    const LSBoundaryLoadContainer& ownerLoads() const noexcept { return ownerLoads_; }
    double deviceMemoryGB() const noexcept;
    /** Clears kinematic sums while retaining the owner mapping and sample velocity references. */
    void clearKinematics() noexcept;

private:
    struct SampleMotion
    {
        Vec3 velocitySum_{Vec3::zero()};
        Vec3 accelerationSum_{Vec3::zero()};
    };
    std::vector<int> ownerOffsets_;     ///< Ranges in the samples grouped by LS owner.
    std::vector<SampleMotion> motion_;  ///< Velocity and acceleration sums per sample.
    LSBoundaryLoadContainer ownerLoads_; ///< World DEM and SPH loads per LS owner.
    std::vector<unsigned char> prescribedMotionMask_; ///< Nonzero for owners with imposed motion.
#if defined(FUNDEM_HAS_CUDA) && FUNDEM_HAS_CUDA
    host_device_detail::deviceArray<unsigned char> devicePrescribedMotionMask_;
    std::size_t devicePrescribedMotionCount_{0};
#endif
};

} // namespace fundem

namespace fundem::cpu
{

/** Resets forces and density rate, and computes pressure from the current density. */
void initializeSPHParticles(SPHParticleContainer& particles, math::Real referenceDensity, math::Real soundSpeed);

/** Marks free-surface particles from kernel-support deficiency. */
void updateSPHFreeSurface(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& walls, const FluidInteractionParameters& parameters);
/** Reinitializes density using the current fixed neighborhood. */
void reinitializeSPHDensity(const FluidNeighborhood& neighbors, SPHParticleContainer& particles, const virtualParticleContainer& walls, const FluidInteractionParameters& parameters);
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
