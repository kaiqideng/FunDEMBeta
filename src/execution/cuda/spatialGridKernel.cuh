/**
 * @file spatialGridKernel.cuh
 * @brief CUDA spatial-grid traversal and streamed construction interfaces.
 */
#pragma once

#include "particle/rigidBody.h"
#include "particle/SPHParticle.h"
#include "particle/spatialGrid.h"
#include "particle/virtualParticle.h"
#include "math/Indexing.h"
#include "math/PeriodicDomain.h"

#include <cuda_runtime_api.h>

namespace fundem::cuda
{
namespace detail
{

#if defined(__CUDACC__)
/** Traverses a sparse multilevel contact grid or a dense single-level fluid grid. */
class spatialGridSearch
{
public:
    __device__ spatialGridSearch(const spatialGridContainer::const_device_type& spatialGrid,
                                 const math::Vec3& position, math::Real queryRadius, int firstLevel) noexcept
        : spatialGrid_(spatialGrid), position_(position), queryRadius_(queryRadius), nextLevel_(firstLevel)
    {}

    __device__ spatialGridSearch(const spatialGridContainer::const_device_type& spatialGrid,
                                 const math::Vec3& position, math::Real queryRadius, const math::periodicDomain& periodicDomain) noexcept
        : spatialGrid_(spatialGrid), periodicDomain_(&periodicDomain), nextLevel_(spatialGrid.levelCount_)
    {
        setCellRange(periodicDomain.wrapPosition(position), queryRadius);
    }

    __device__ __forceinline__ bool next(int& particleIndex) noexcept
    {
        for (;;)
        {
            if (sortedIndex_ < sortedEnd_)
            {
                particleIndex = spatialGrid_.particleIndex_[sortedIndex_++];
                return true;
            }
            if (!loadNextOccupiedCell() && !beginNextLevel())
            {
                return false;
            }
        }
    }

    // Preserve the call boundary: the sm_120 regression exposed an incorrectly
    // uniformized per-thread write counter when this traversal was inlined.
    __device__ __noinline__ bool next(int& particleIndex, int& levelIndex) noexcept
    {
        if (!next(particleIndex))
        {
            return false;
        }
        levelIndex = currentLevel_;
        return true;
    }

private:
    __device__ bool beginNextLevel() noexcept
    {
        if (nextLevel_ >= spatialGrid_.levelCount_)
        {
            return false;
        }
        currentLevel_ = nextLevel_++;
        setCellRange(position_, queryRadius_ + 0.5 * spatialGrid_.levels_[currentLevel_].maximumDiameter_);
        return true;
    }

    __device__ void setCellRange(const math::Vec3& position, math::Real radius) noexcept
    {
        const spatialGridLevel& level = spatialGrid_.levels_[currentLevel_];
        const math::Vec3 local = math::hadamardProduct(position - spatialGrid_.minimumBoundary_, level.inverseCellSize_);
        const math::Vec3 extent = radius * level.inverseCellSize_;
        math::gridAxisRange(cellPositionBegin_.x, cellPositionEnd_.x, local.x, extent.x, level.size_.x, periodicDomain_ && periodicDomain_->periodicAxes_[0]);
        math::gridAxisRange(cellPositionBegin_.y, cellPositionEnd_.y, local.y, extent.y, level.size_.y, periodicDomain_ && periodicDomain_->periodicAxes_[1]);
        math::gridAxisRange(cellPositionBegin_.z, cellPositionEnd_.z, local.z, extent.z, level.size_.z, periodicDomain_ && periodicDomain_->periodicAxes_[2]);
        cellPosition_ = cellPositionBegin_;
        cellPositionValid_ = true;
    }

    __device__ bool loadNextOccupiedCell() noexcept
    {
        while (cellPositionValid_)
        {
            const spatialGridLevel& level = spatialGrid_.levels_[currentLevel_];
            int3 cell = cellPosition_;
            if (periodicDomain_)
            {
                cell.x = math::gridCell(cell.x, level.size_.x, periodicDomain_->periodicAxes_[0]);
                cell.y = math::gridCell(cell.y, level.size_.y, periodicDomain_->periodicAxes_[1]);
                cell.z = math::gridCell(cell.z, level.size_.z, periodicDomain_->periodicAxes_[2]);
            }
            const int hash = math::linearIndex(cell.x, cell.y, cell.z, level.size_.x, level.size_.y);
            advanceCellPosition();

            // Fluid grids store a range for each hash. Rigid grids store only occupied cells.
            const int cellIndex = periodicDomain_ ? level.occupiedCellBegin_ + hash : findOccupiedCell(level, hash);
            if (cellIndex >= 0)
            {
                const int begin = spatialGrid_.cellSortedParticleIndexBegin_[cellIndex];
                const int end = spatialGrid_.cellSortedParticleIndexEnd_[cellIndex];
                if (begin >= 0 && end > begin)
                {
                    sortedIndex_ = begin;
                    sortedEnd_ = end;
                    return true;
                }
            }
        }
        return false;
    }

    __device__ int findOccupiedCell(const spatialGridLevel& level, int hash) const noexcept
    {
        int begin = level.occupiedCellBegin_;
        int end = level.occupiedCellEnd_;
        while (begin < end)
        {
            const int middle = begin + (end - begin) / 2;
            if (spatialGrid_.cellHash_[middle] < hash)
            {
                begin = middle + 1;
            }
            else
            {
                end = middle;
            }
        }
        return begin < level.occupiedCellEnd_ && spatialGrid_.cellHash_[begin] == hash ? begin : -1;
    }

    __device__ void advanceCellPosition() noexcept
    {
        if (cellPosition_.x < cellPositionEnd_.x)
        {
            ++cellPosition_.x;
            return;
        }
        cellPosition_.x = cellPositionBegin_.x;
        if (cellPosition_.y < cellPositionEnd_.y)
        {
            ++cellPosition_.y;
            return;
        }
        cellPosition_.y = cellPositionBegin_.y;
        if (cellPosition_.z < cellPositionEnd_.z)
        {
            ++cellPosition_.z;
            return;
        }
        cellPositionValid_ = false;
    }

    const spatialGridContainer::const_device_type& spatialGrid_;
    const math::periodicDomain* periodicDomain_{nullptr}; ///< Set for dense fluid grids, including nonperiodic domains.
    math::Vec3 position_{};
    math::Real queryRadius_{0.0};
    int nextLevel_{0};
    int currentLevel_{0};
    int3 cellPositionBegin_{0, 0, 0};
    int3 cellPositionEnd_{0, 0, 0};
    int3 cellPosition_{0, 0, 0};
    int sortedIndex_{0};
    int sortedEnd_{0};
    bool cellPositionValid_{false};
};
#endif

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
