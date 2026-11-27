/**
 * @file spatialGridKernel.cuh
 * @brief Declares streamed CUDA launch interfaces for spatial-grid construction.
 */
#pragma once

#include "particle/rigidBody.h"
#include "particle/SPHParticle.h"
#include "particle/spatialGrid.h"
#include "particle/virtualParticle.h"
#include "math/PeriodicDomain.h"

#include <cuda_runtime_api.h>

namespace fundem::cuda
{
namespace detail
{

/** Builds and sorts a spatial grid. SPH position validation checks the first sorted key on the supplied stream. */
void launchBuildSpatialGrid(spatialGridContainer& spatialGrid, const math::Vec3* particlePositions, int particleCount,
                            const math::periodicDomain& periodicDomain, cudaStream_t stream, bool validatePositions = false);
inline void launchBuildSpatialGrid(spatialGridContainer& spatialGrid, const math::Vec3* particlePositions, int particleCount, cudaStream_t stream)
{
    launchBuildSpatialGrid(spatialGrid, particlePositions, particleCount, {}, stream);
}

} // namespace detail

/** Builds a rigid-particle grid from a device-backed particle storage. */
template <class ParticleStorage> void launchBuildSpatialGrid(spatialGridContainer& spatialGrid, const ParticleStorage& particles, cudaStream_t stream = nullptr)
{
    detail::launchBuildSpatialGrid(spatialGrid, particles.template device<rigidBody::positionField>(), static_cast<int>(particles.deviceSize()), stream);
}

/** Builds the SPH background grid on @p stream. */
inline void launchBuildSPHSpatialGrid(spatialGridContainer& spatialGrid, const SPHParticleContainer& particles, cudaStream_t stream = nullptr)
{
    detail::launchBuildSpatialGrid(spatialGrid, particles.device<pointMass::positionField>(), static_cast<int>(particles.deviceSize()), {}, stream, true);
}

/** Builds canonical periodic grid keys without moving the fluid particles. */
inline void launchBuildSPHSpatialGrid(spatialGridContainer& spatialGrid, const SPHParticleContainer& particles, const math::periodicDomain& periodicDomain, cudaStream_t stream)
{
    detail::launchBuildSpatialGrid(spatialGrid, particles.device<pointMass::positionField>(), static_cast<int>(particles.deviceSize()), periodicDomain, stream, true);
}

/** Builds the virtual-boundary-particle background grid on @p stream. */
inline void launchBuildVirtualParticleSpatialGrid(spatialGridContainer& spatialGrid, const virtualParticleContainer& particles, cudaStream_t stream = nullptr)
{
    detail::launchBuildSpatialGrid(spatialGrid, particles.device<pointMass::positionField>(), static_cast<int>(particles.deviceSize()), {}, stream, true);
}

/** Builds periodic boundary-sample keys while retaining each original owner and torque arm. */
inline void launchBuildVirtualParticleSpatialGrid(spatialGridContainer& spatialGrid, const virtualParticleContainer& particles, const math::periodicDomain& periodicDomain, cudaStream_t stream)
{
    detail::launchBuildSpatialGrid(spatialGrid, particles.device<pointMass::positionField>(), static_cast<int>(particles.deviceSize()), periodicDomain, stream, true);
}

} // namespace fundem::cuda
