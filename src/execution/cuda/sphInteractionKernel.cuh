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

namespace fundem::cuda
{

/** Reduces cached-grid displacement. Static walls may be skipped after validating the full reference layout. */
math::Real maximumSPHNeighborDisplacementSquared(const SPHParticleContainer& particles,
                                                 const virtualParticleContainer& boundaries,
                                                 const NeighborReferencePositionContainer& reference,
                                                 cudaStream_t stream,
                                                 bool checkBoundary = true);

/** Clears virtual-particle velocity and acceleration sums. */
void launchClearVirtualParticleKinematics(virtualParticleContainer& virtualParticles, cudaStream_t stream = nullptr);
/** Accumulates owner-body kinematics. An optional device mask identifies prescribed LS owners. */
void launchAccumulateVirtualParticleKinematics(virtualParticleContainer& virtualParticles,
                                               const LSParticleContainer& LSParticles,
                                               const math::Vec3& gravity,
                                               math::Real timeStep,
                                               cudaStream_t stream = nullptr,
                                               const unsigned char* prescribedOwners = nullptr);
/** Resets the prescribed-motion difference after initial external motion hooks have run. */
void launchResetVirtualParticleKinematicsReference(virtualParticleContainer& virtualParticles, const LSParticleContainer& LSParticles, cudaStream_t stream = nullptr);
/** Refreshes boundary pose and averaged motion. Instantaneous prescribed motion uses the optional device owner mask. */
void launchPrepareVirtualParticleKinematics(virtualParticleContainer& virtualParticles,
                                            const LSParticleContainer& LSParticles,
                                            const math::Vec3& gravity,
                                            int completedDEMSteps,
                                            cudaStream_t stream = nullptr,
                                            const unsigned char* prescribedOwners = nullptr);
/** Collects world hydraulic loads for the current acoustic interval. */
void launchCollectSPHHydraulicLoads(const virtualParticleContainer& virtualParticles,
                                   const LSParticleContainer& LSParticles,
                                   LSBoundaryLoadContainer& loads,
                                   cudaStream_t stream = nullptr);
/** Sets LS totals from the saved base and held hydraulic loads. Captures newly assembled base loads when requested. */
void launchComposeSPHLoads(LSParticleContainer& LSParticles, LSBoundaryLoadContainer& loads, cudaStream_t stream = nullptr, bool captureBase = false);

/** Detects free-surface SPH particles using fluid and boundary neighborhoods. */
void launchUpdateSPHFreeSurface(SPHParticleContainer& particles,
                                const virtualParticleContainer& virtualParticles,
                                const spatialGridContainer::const_device_type& particleSpatialGrid,
                                const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
                                const FluidInteractionParameters& parameters,
                                math::Real neighborSearchRadius,
                                cudaStream_t stream = nullptr);
/** Applies kernel-summation density reinitialization and updates pressure. */
void launchReinitializeSPHDensity(SPHParticleContainer& particles,
                                  const virtualParticleContainer& virtualParticles,
                                  const spatialGridContainer::const_device_type& particleSpatialGrid,
                                  const spatialGridContainer::const_device_type& virtualParticleSpatialGrid,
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
