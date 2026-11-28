/**
 * @file sphInteractionKernel.cuh
 * @brief Declares streamed CUDA launches for WCSPH integration and boundary interactions.
 */
#pragma once

#include "interaction/sphInteraction.h"
#include "particle/LSParticle.h"
#include "particle/SPHParticle.h"
#include "particle/spatialGrid.h"
#include "particle/virtualParticle.h"

#include <cuda_runtime_api.h>

#include <cstddef>

namespace fundem::cuda
{

/** Reduces cached-grid displacement. Static walls may be skipped after validating the full reference layout. */
math::Real maximumSPHNeighborDisplacementSquared(const SPHParticleContainer& particles,
                                                 const virtualParticleContainer& boundaries,
                                                 const NeighborReferencePositionContainer& reference,
                                                 cudaStream_t stream,
                                                 bool checkBoundary = true);

/** Samples each wall point at the start of a solid step. The first step begins a new sum. */
void launchAccumulateVirtualParticleVelocity(virtualParticleContainer& virtualParticles,
                                             const LSParticleContainer& LSParticles,
                                             bool firstStep,
                                             cudaStream_t stream = nullptr);
/** Refreshes the wall pose, averages point velocity and derives acceleration from the interval endpoints. */
void launchPrepareVirtualParticleKinematics(virtualParticleContainer& virtualParticles,
                                            const LSParticleContainer& LSParticles,
                                            int completedDEMSteps,
                                            math::Real intervalDuration,
                                            cudaStream_t stream = nullptr);
/** Collects world hydraulic loads for device LS owners. */
void launchCollectSPHHydraulicLoads(const virtualParticleContainer& virtualParticles,
                                   const LSParticleContainer& LSParticles,
                                   FluidForceAndTorqueContainer& loads,
                                   cudaStream_t stream = nullptr);
/** Collects world hydraulic loads for Hybrid using uploaded world-space LS torque origins. */
void launchCollectSPHHydraulicLoads(const virtualParticleContainer& virtualParticles,
                                   const math::Vec3* deviceTorqueOrigins,
                                   std::size_t ownerCount,
                                   FluidForceAndTorqueContainer& loads,
                                   cudaStream_t stream = nullptr);
/** Combines the solid and fluid forces and torques for the next kick. */
void launchComposeSPHLoads(const LSParticleContainer& particles, const FluidForceAndTorqueContainer& hydraulicLoads,
                           AppliedLoadContainer& appliedLoads, cudaStream_t stream = nullptr);

/** Classifies the free surface and reinitializes unconstrained fluid densities. */
void launchPrepareSPHDensityAndFreeSurface(SPHParticleContainer& particles,
                                           const virtualParticleContainer& virtualParticles,
                                           FluidNeighborhood& neighbors,
                                           const FluidInteractionParameters& parameters,
                                           math::Real neighborSearchRadius,
                                           cudaStream_t stream = nullptr);
/** Advances density with the Riemann continuity rate and refreshes pressure. */
void launchUpdateSPHDensity(SPHParticleContainer& particles,
                            const virtualParticleContainer& virtualParticles,
                            const spatialGridContainer::const_device_type& particleSpatialGrid,
                            const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                            const FluidInteractionParameters& parameters,
                            math::Real neighborSearchRadius,
                            math::Real timeStep,
                            cudaStream_t stream = nullptr);
/** Evaluates viscous/prior acceleration and the matching boundary reaction. */
void launchUpdateSPHPriorForceAndBoundaryForce(SPHParticleContainer& particles,
                                               virtualParticleContainer& virtualParticles,
                                               const spatialGridContainer::const_device_type& particleSpatialGrid,
                                               const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                                               const FluidInteractionParameters& parameters,
                                               math::Real neighborSearchRadius,
                                               cudaStream_t stream = nullptr);
/** Evaluates pressure acceleration and the matching boundary reaction. */
void launchUpdateSPHPressureForceAndBoundaryForce(SPHParticleContainer& particles,
                                                  virtualParticleContainer& virtualParticles,
                                                  const spatialGridContainer::const_device_type& particleSpatialGrid,
                                                  const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                                                  const FluidInteractionParameters& parameters,
                                                  math::Real neighborSearchRadius,
                                                  cudaStream_t stream = nullptr);
/** Integrates SPH velocity using the current split-force state. */
void launchIntegrateSPHVelocity(SPHParticleContainer& particles, const math::Vec3& gravity, math::Real timeStep, cudaStream_t stream = nullptr);
/** Integrates SPH particle positions on @p stream. */
void launchIntegrateSPHPosition(SPHParticleContainer& particles, math::Real timeStep, cudaStream_t stream = nullptr);
/** Reduces current fluid statistics and synchronizes only the returned host result. */
FluidStateStatistics calculateFluidStateStatistics(const SPHParticleContainer& particles, const math::Vec3& gravity, cudaStream_t stream = nullptr);
/** Reduces current boundary statistics and synchronizes only the returned host result. */
BoundaryMotionStatistics calculateBoundaryMotionStatistics(const virtualParticleContainer& particles, cudaStream_t stream = nullptr);

} // namespace fundem::cuda
