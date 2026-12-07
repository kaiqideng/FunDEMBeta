/**
 * @file LSGeometry.h
 * @brief Defines reusable level-set geometry records and their combined container.
 */
#pragma once

#include "data/HostAoSDeviceSoA.h"
#include "data/myLSObject.h"
#include "math/Matrix3.h"
#include "math/Vector3.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace fundem
{

/** One descriptor per reusable level-set geometry. */
class LSGeometryDescriptor
{
public:
    using Real = math::Real;
    using Vec3 = math::Vec3;
    using Mat3 = math::Mat3;

    Vec3 gridNodeOrigin_{Vec3::zero()};           ///< First grid-node position in the centered local frame.
    Real gridNodeInverseSpacing_{0.0};            ///< Reciprocal uniform grid spacing.
    int3 gridNodeSize_{0, 0, 0};                  ///< Node counts along x, y, and z.
    int signedDistanceOffset_{0};                 ///< First signed-distance sample in the combined node array.
    int surfaceNodeOffset_{0};                    ///< First node in the combined surface-node array.
    int surfaceTriangleOffset_{0};                ///< First triangle in the combined connectivity array.
    Real boundingRadius_{0.0};                    ///< Maximum local surface-node radius.
    Real volume_{0.0};                            ///< Integrated solid volume; zero for fixed geometry.
    Mat3 unitDensityInertiaTensor_{Mat3::zero()}; ///< Centroidal inertia tensor at unit density.

    Real searchBoundingRadius_{0.0};              ///< Conservative radius for distance-field and surface-node searches.

    /** Read-only structure-of-arrays view passed to device algorithms. */
    struct const_device_type {
        const Vec3* gridNodeOrigin_{nullptr};           ///< First local grid-node positions.
        const Real* gridNodeInverseSpacing_{nullptr};   ///< Reciprocal grid spacings.
        const int3* gridNodeSize_{nullptr};             ///< Grid dimensions.
        const int* signedDistanceOffset_{nullptr};      ///< Signed-distance array offsets.
        const int* surfaceNodeOffset_{nullptr};         ///< Surface-node array offsets.
        const int* surfaceTriangleOffset_{nullptr};     ///< Surface-triangle array offsets.
        const Real* boundingRadius_{nullptr};           ///< Local bounding radii.
        const Real* volume_{nullptr};                   ///< Integrated geometry volumes.
        const Mat3* unitDensityInertiaTensor_{nullptr}; ///< Unit-density inertia tensors.
        const Real* searchBoundingRadius_{nullptr};     ///< Conservative search radii.
    };

    struct gridNodeOriginField {
        inline static constexpr auto member = &LSGeometryDescriptor::gridNodeOrigin_;
    };
    struct gridNodeInverseSpacingField {
        inline static constexpr auto member = &LSGeometryDescriptor::gridNodeInverseSpacing_;
    };
    struct gridNodeSizeField {
        inline static constexpr auto member = &LSGeometryDescriptor::gridNodeSize_;
    };
    struct signedDistanceOffsetField {
        inline static constexpr auto member = &LSGeometryDescriptor::signedDistanceOffset_;
    };
    struct surfaceNodeOffsetField {
        inline static constexpr auto member = &LSGeometryDescriptor::surfaceNodeOffset_;
    };
    struct surfaceTriangleOffsetField {
        inline static constexpr auto member = &LSGeometryDescriptor::surfaceTriangleOffset_;
    };
    struct boundingRadiusField {
        inline static constexpr auto member = &LSGeometryDescriptor::boundingRadius_;
    };
    struct volumeField {
        inline static constexpr auto member = &LSGeometryDescriptor::volume_;
    };
    struct unitDensityInertiaTensorField {
        inline static constexpr auto member = &LSGeometryDescriptor::unitDensityInertiaTensor_;
    };

    struct searchBoundingRadiusField {
        inline static constexpr auto member = &LSGeometryDescriptor::searchBoundingRadius_;
    };

    using DeviceLayout = deviceLayout<gridNodeOriginField,
                                      gridNodeInverseSpacingField,
                                      gridNodeSizeField,
                                      signedDistanceOffsetField,
                                      surfaceNodeOffsetField,
                                      surfaceTriangleOffsetField,
                                      boundingRadiusField,
                                      volumeField,
                                      unitDensityInertiaTensorField,
                                      searchBoundingRadiusField>;
};

/** One entry per signed-distance grid node. */
class LSGridNode
{
public:
    using Real = math::Real;

    Real signedDistance_{0.0}; ///< Signed distance at one Cartesian grid node.

    /** Read-only signed-distance array view. */
    struct const_device_type {
        const Real* signedDistance_{nullptr}; ///< Flattened signed-distance samples.
    };

    struct signedDistanceField {
        inline static constexpr auto member = &LSGridNode::signedDistance_;
    };

    using DeviceLayout = deviceLayout<signedDistanceField>;
};

/** One entry per level-set surface node. */
class LSSurfaceNode
{
public:
    using Real = math::Real;
    using Vec3 = math::Vec3;

    Vec3 position_{Vec3::zero()}; ///< Geometry-local surface-node position.
    Real area_{0.0};              ///< Tributary surface area represented by this node.

    /** Read-only surface-node array view. */
    struct const_device_type {
        const Vec3* position_{nullptr}; ///< Geometry-local positions.
        const Real* area_{nullptr};     ///< Tributary nodal areas.
    };

    struct positionField {
        inline static constexpr auto member = &LSSurfaceNode::position_;
    };
    struct areaField {
        inline static constexpr auto member = &LSSurfaceNode::area_;
    };

    using DeviceLayout = deviceLayout<positionField, areaField>;
};

/** One entry per level-set surface triangle. */
class LSSurfaceTriangle
{
public:
    int3 connectivity_{-1, -1, -1}; ///< Three local surface-node indices.

    /** Read-only triangle-connectivity array view. */
    struct const_device_type {
        const int3* connectivity_{nullptr}; ///< Three local node indices per triangle.
    };

    struct connectivityField {
        inline static constexpr auto member = &LSSurfaceTriangle::connectivity_;
    };

    using DeviceLayout = deviceLayout<connectivityField>;
};

using LSGeometryDescriptorContainer = hostAoSDeviceSoA<LSGeometryDescriptor, LSGeometryDescriptor::DeviceLayout>;
using LSGridNodeContainer = hostAoSDeviceSoA<LSGridNode, LSGridNode::DeviceLayout>;
using LSSurfaceNodeContainer = hostAoSDeviceSoA<LSSurfaceNode, LSSurfaceNode::DeviceLayout>;
using LSSurfaceTriangleContainer = hostAoSDeviceSoA<LSSurfaceTriangle, LSSurfaceTriangle::DeviceLayout>;

namespace geometry_detail
{
/** Validates the dimensions before multiplying an int-indexed Cartesian grid. */
inline std::size_t checkedGridNodeCount(const int3& size)
{
    if (size.x < 2 || size.y < 2 || size.z < 2)
        throw std::invalid_argument("Invalid level-set grid size.");
    constexpr auto maximum = static_cast<std::size_t>(std::numeric_limits<int>::max());
    std::size_t count = 1;
    for (int extent : {size.x, size.y, size.z})
    {
        if (count > maximum / static_cast<std::size_t>(extent))
            throw std::length_error("Level-set grid exceeds the supported index range.");
        count *= static_cast<std::size_t>(extent);
    }
    return count;
}

/** Checks the combined index range before reserving storage or narrowing an offset. */
inline std::size_t checkedAppendCount(std::size_t current, std::size_t additional)
{
    constexpr auto maximum = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (current > maximum || additional > maximum - current)
        throw std::length_error("Combined level-set storage exceeds the supported index range.");
    return current + additional;
}
/** Bounds the interpolated signed-distance field in the geometry's final local frame. */
inline math::Real fieldSearchRadius(const levelset::LSInfo& geometry)
{
    using math::Real;
    const auto& samples = geometry.gridNodeSFD();
    const auto& size = geometry.gridNodeSize3D();
    const auto& origin = geometry.gridNodeOrigin();
    const Real spacing = geometry.gridNodeSpacing();
    Real gridRadius = 0.0;
    Real maximumRadiusMinusDistance = std::numeric_limits<Real>::lowest();
    std::size_t index = 0;
    for (int z = 0; z < size.z; ++z)
    {
        for (int y = 0; y < size.y; ++y)
        {
            for (int x = 0; x < size.x; ++x)
            {
                const Real signedDistance = samples[index++];
                if (!math::isFinite(signedDistance))
                    throw std::invalid_argument("Level-set signed distances must be finite.");
                const math::Vec3 position{origin.x + x * spacing, origin.y + y * spacing, origin.z + z * spacing};
                const Real radius = math::norm(position);
                gridRadius = std::max(gridRadius, radius);
                maximumRadiusMinusDistance = std::max(maximumRadiusMinusDistance, radius - signedDistance);
            }
        }
    }
    // Position and distance share the trilinear weights: |p| - d(p) <= max_i(|p_i| - d_i).
    // The farthest grid node also bounds every point in the interpolation domain. Use the grid
    // scale for the rounding allowance because the difference of radius and distance can be small.
    return std::min(gridRadius, maximumRadiusMinusDistance) + 16 * std::numeric_limits<Real>::epsilon() * gridRadius;
}
} // namespace geometry_detail

/**
 * Owns the four combined arrays that describe all reusable level-set geometries.
 * Geometry indices and offsets remain stable because insertion is append-only.
 */
class LSGeometryContainer
{
public:
    using Real = math::Real;
    using Vec3 = math::Vec3;
    using Mat3 = math::Mat3;

    LSGeometryContainer() = default;
    LSGeometryContainer(const LSGeometryContainer&) = delete;
    LSGeometryContainer& operator=(const LSGeometryContainer&) = delete;
    LSGeometryContainer(LSGeometryContainer&&) noexcept = default;
    LSGeometryContainer& operator=(LSGeometryContainer&&) noexcept = default;

    const std::vector<LSGeometryDescriptor>& hostDescriptors() const noexcept { return descriptors_.host(); }

    const std::vector<LSGridNode>& hostGridNodes() const noexcept { return gridNodes_.host(); }

    const std::vector<LSSurfaceNode>& hostSurfaceNodes() const noexcept { return surfaceNodes_.host(); }

    const std::vector<LSSurfaceTriangle>& hostSurfaceTriangles() const noexcept { return surfaceTriangles_.host(); }

    /**
     * Appends an LSInfo geometry whose grid and integral properties are already built.
     * Positions and cached mass properties are copied without further centroid correction.
     * @param value Built geometry in its final local frame; fixed geometry keeps its input frame.
     * @return Stable descriptor index of the appended geometry.
     * @throws std::invalid_argument for malformed input arrays.
     * @throws std::domain_error when a surface node has no positive area.
     * @throws std::length_error when grid dimensions or combined storage exceed int-indexed capacity.
     */
    int add(const levelset::LSInfo& value)
    {
        const Vec3& gridNodeOrigin = value.gridNodeOrigin();
        const Real gridNodeSpacing = value.gridNodeSpacing();
        const int3& gridNodeSize = value.gridNodeSize3D();
        const auto& gridNodeSignedDistance = value.gridNodeSFD();
        const auto& surfaceNodePositions = value.surfaceNodePosition();
        const auto& connectivities = value.surfaceNodeConnectivity();
        const std::size_t gridNodeCount = geometry_detail::checkedGridNodeCount(gridNodeSize);
        if (!math::isFinite(gridNodeOrigin) || !math::isFinite(gridNodeSpacing) || gridNodeSpacing <= 0.0 || gridNodeCount != gridNodeSignedDistance.size())
        {
            throw std::invalid_argument("Invalid level-set grid definition.");
        }
        const Real inverseSpacing = 1.0 / gridNodeSpacing;
        if (!math::isFinite(inverseSpacing))
        {
            throw std::invalid_argument("Level-set grid spacing has an unsupported reciprocal.");
        }

        auto& descriptorHost = descriptors_.host();
        auto& gridNodeHost = gridNodes_.host();
        auto& surfaceNodeHost = surfaceNodes_.host();
        auto& surfaceTriangleHost = surfaceTriangles_.host();
        const auto descriptorCount = geometry_detail::checkedAppendCount(descriptorHost.size(), 1);
        const auto gridStorageCount = geometry_detail::checkedAppendCount(gridNodeHost.size(), gridNodeSignedDistance.size());
        const auto surfaceStorageCount = geometry_detail::checkedAppendCount(surfaceNodeHost.size(), surfaceNodePositions.size());
        const auto triangleStorageCount = geometry_detail::checkedAppendCount(surfaceTriangleHost.size(), connectivities.size());

        const Real fieldRadius = geometry_detail::fieldSearchRadius(value);

        if (surfaceNodePositions.empty())
        {
            throw std::invalid_argument("Invalid level-set surface storage size.");
        }
        Real surfaceRadius = value.boundingRadius();
        for (const Vec3& position : surfaceNodePositions)
        {
            if (!math::isFinite(position))
            {
                throw std::invalid_argument("Level-set surface node positions must be finite.");
            }
            surfaceRadius = std::max(surfaceRadius, math::norm(position));
        }
        const Real searchRadius = std::nextafter(std::max(fieldRadius, surfaceRadius + 16 * std::numeric_limits<Real>::epsilon() * surfaceRadius),
                                                 std::numeric_limits<Real>::infinity());

        const int surfaceNodeCount = static_cast<int>(surfaceNodePositions.size());
        for (const int3& connectivity : connectivities)
        {
            if (connectivity.x < 0 || connectivity.x >= surfaceNodeCount || connectivity.y < 0 || connectivity.y >= surfaceNodeCount || connectivity.z < 0 || connectivity.z >= surfaceNodeCount)
            {
                throw std::invalid_argument("Level-set triangle connectivity is invalid.");
            }
        }

        const Real volume = value.volume();
        const Mat3& unitDensityInertiaTensor = value.unitDensityInertiaTensor();
        const Real boundingRadius = value.boundingRadius();

        std::vector<LSGridNode> preparedGridNodes;
        preparedGridNodes.reserve(gridNodeSignedDistance.size());
        for (Real signedDistance : gridNodeSignedDistance)
        {
            preparedGridNodes.push_back({signedDistance});
        }

        std::vector<LSSurfaceNode> preparedSurfaceNodes;
        preparedSurfaceNodes.reserve(surfaceNodePositions.size());
        for (const Vec3& position : surfaceNodePositions)
        {
            preparedSurfaceNodes.push_back({position, 0.0});
        }
        if (!math::isFinite(boundingRadius) || boundingRadius <= 0.0)
        {
            throw std::domain_error("Level-set bounding radius must be positive.");
        }

        if (connectivities.empty())
        {
            const Real fallbackArea = 4.0 * math::pi * boundingRadius * boundingRadius / surfaceNodeCount;
            for (LSSurfaceNode& node : preparedSurfaceNodes)
            {
                node.area_ = fallbackArea;
            }
        }
        else
        {
            for (const int3& connectivity : connectivities)
            {
                const Vec3& a = preparedSurfaceNodes[connectivity.x].position_;
                const Vec3& b = preparedSurfaceNodes[connectivity.y].position_;
                const Vec3& c = preparedSurfaceNodes[connectivity.z].position_;
                const Real nodalArea = math::norm(math::cross(b - a, c - a)) / 6.0;

                preparedSurfaceNodes[connectivity.x].area_ += nodalArea;
                preparedSurfaceNodes[connectivity.y].area_ += nodalArea;
                preparedSurfaceNodes[connectivity.z].area_ += nodalArea;
            }
        }

        for (const LSSurfaceNode& node : preparedSurfaceNodes)
        {
            if (!math::isFinite(node.area_) || node.area_ <= 0.0)
            {
                throw std::domain_error("Level-set surface node areas must be finite and positive.");
            }
        }

        const int geometryIndex = static_cast<int>(descriptorHost.size());
        const int signedDistanceOffset = static_cast<int>(gridNodeHost.size());
        const int surfaceNodeOffset = static_cast<int>(surfaceNodeHost.size());
        const int surfaceTriangleOffset = static_cast<int>(surfaceTriangleHost.size());

        descriptorHost.reserve(descriptorCount);
        gridNodeHost.reserve(gridStorageCount);
        surfaceNodeHost.reserve(surfaceStorageCount);
        surfaceTriangleHost.reserve(triangleStorageCount);

        gridNodeHost.insert(gridNodeHost.end(), preparedGridNodes.begin(), preparedGridNodes.end());
        surfaceNodeHost.insert(surfaceNodeHost.end(), preparedSurfaceNodes.begin(), preparedSurfaceNodes.end());
        for (const int3& connectivity : connectivities)
        {
            surfaceTriangleHost.push_back({connectivity});
        }
        descriptorHost.push_back({gridNodeOrigin,
                                  inverseSpacing,
                                  gridNodeSize,
                                  signedDistanceOffset,
                                  surfaceNodeOffset,
                                  surfaceTriangleOffset,
                                  boundingRadius,
                                  volume,
                                  unitDensityInertiaTensor,
                                  searchRadius});

        return geometryIndex;
    }

    LSGeometryDescriptor::const_device_type descriptors() const noexcept
    {
        return {descriptors_.device<LSGeometryDescriptor::gridNodeOriginField>(),
                descriptors_.device<LSGeometryDescriptor::gridNodeInverseSpacingField>(),
                descriptors_.device<LSGeometryDescriptor::gridNodeSizeField>(),
                descriptors_.device<LSGeometryDescriptor::signedDistanceOffsetField>(),
                descriptors_.device<LSGeometryDescriptor::surfaceNodeOffsetField>(),
                descriptors_.device<LSGeometryDescriptor::surfaceTriangleOffsetField>(),
                descriptors_.device<LSGeometryDescriptor::boundingRadiusField>(),
                descriptors_.device<LSGeometryDescriptor::volumeField>(),
                descriptors_.device<LSGeometryDescriptor::unitDensityInertiaTensorField>(),
                descriptors_.device<LSGeometryDescriptor::searchBoundingRadiusField>()};
    }

    LSGridNode::const_device_type gridNodes() const noexcept { return {gridNodes_.device<LSGridNode::signedDistanceField>()}; }

    LSSurfaceNode::const_device_type surfaceNodes() const noexcept { return {surfaceNodes_.device<LSSurfaceNode::positionField>(), surfaceNodes_.device<LSSurfaceNode::areaField>()}; }

    LSSurfaceTriangle::const_device_type surfaceTriangles() const noexcept { return {surfaceTriangles_.device<LSSurfaceTriangle::connectivityField>()}; }

    /** Returns allocated device memory for all four arrays in GiB. */
    double deviceMemoryGB() const noexcept { return descriptors_.deviceMemoryGB() + gridNodes_.deviceMemoryGB() + surfaceNodes_.deviceMemoryGB() + surfaceTriangles_.deviceMemoryGB(); }

    /**
     * Enqueues all four host-to-device copies on @p stream.
     * @param stream CUDA stream receiving the copy operations.
     */
    void copyHostToDeviceAsync(cudaStream_t stream = nullptr)
    {
        descriptors_.copyHostToDeviceAsync(stream);
        gridNodes_.copyHostToDeviceAsync(stream);
        surfaceNodes_.copyHostToDeviceAsync(stream);
        surfaceTriangles_.copyHostToDeviceAsync(stream);
    }

    /** Copies all geometry arrays to the device and waits for @p stream. */
    void copyHostToDevice(cudaStream_t stream = nullptr)
    {
        copyHostToDeviceAsync(stream);
        host_device_detail::synchronize(stream);
    }

private:
    LSGeometryDescriptorContainer descriptors_;   ///< Per-geometry metadata.
    LSGridNodeContainer gridNodes_;               ///< Combined signed-distance samples.
    LSSurfaceNodeContainer surfaceNodes_;         ///< Combined local surface nodes and areas.
    LSSurfaceTriangleContainer surfaceTriangles_; ///< Combined local triangle connectivity.
};

} // namespace fundem
