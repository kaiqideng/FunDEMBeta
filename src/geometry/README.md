# `src/geometry/`

> **Purpose:** Store compact level-set geometry that can be shared by multiple `LSParticle` objects.

## Core Contents

| Type | Responsibility |
| --- | --- |
| `LSGeometryDescriptor` | Store grid origin, inverse spacing, `int3` size, three offsets, physical and search bounding radii, volume, and unit-density inertia |
| `LSGridNode` | Store one signed-distance value |
| `LSSurfaceNode` | Store a local position and nodal area |
| `LSSurfaceTriangle` | Store local `int3` connectivity |
| `LSGeometryContainer` | Combine the four Host AoS/Device SoA containers above |

## Key Rules

- `LSInfo::buildLSGrid(..., isFixed=false)` integrates volume, centroid, and unit-density inertia, shifts both the grid origin and surface nodes into the centroid frame, and caches the resulting bounding radius and mass properties.
- `LSInfo::buildLSGrid(..., isFixed=true)` preserves the input local frame and stores zero volume and inertia; an `LSParticle` using this geometry has infinite mass.
- Without an explicit `isFixed` argument, particle shapes default to movable geometry and wall types default to fixed geometry, including through `LSInfo&`. `BoxParticle` defaults to movable despite inheriting from `BoxWall`; passing `false` explicitly allows movable wall geometry.
- `add(const levelset::LSInfo&)` validates and copies the built geometry and its cached metadata, then computes nodal areas in the accepted local frame.
- Geometry import computes a conservative search radius covering the supplied physical radius, the surface nodes and the sampled distance field. For a sphere of radius `r`, a trilinear sample that reports distance at most `r` lies within `searchBoundingRadius + r` of the local origin. Search bounds include a floating-point allowance at tangency.
- Grid products and combined descriptor, SDF-node, surface-node and triangle counts are checked against the existing `int` index range before multiplication, offset conversion or reserve. Grid spacing also requires a finite reciprocal. Rejection preserves the accepted arrays and stable geometry indices.
- With triangles, one third of each triangle area is accumulated into each of its three nodes.
- Without triangles, the bounding-sphere area is distributed uniformly as a fallback nodal area.
- Device geometry is read-only; host geometry changes require another host-to-device copy.
- Geometry indices and offsets depend on insertion order. Do not reorder or erase geometry after particles reference it.

Prepared geometry can enter the same pipeline through
`LSInfo::fromPreparedData(...)`: accepted surface points, SDF samples and origin,
radius, volume, and unit-density inertia are restored without another centroid
correction. Zero-volume fixed geometry is supported. Its saved grid is the
distance representation; it cannot be rebuilt from an inferred analytic shape.

## Extension Guide

`data/myLSObject.*` generates `levelset::LSInfo`, which owns the geometry arrays, local frame, bounding radius, volume, and unit-density inertia. The solver's `addGeometry(const levelset::LSInfo&)` passes that built input to `LSGeometryContainer::add()` for compact storage. Neither insertion API takes a fixed flag; `buildLSGrid()` selects the shape's default mode or an explicit override.

## Four-Array Layout

```text
descriptor[i]
    signedDistanceOffset_  -> gridNodes[]
    surfaceNodeOffset_     -> surfaceNodes[]
    surfaceTriangleOffset_ -> surfaceTriangles[]
```

The next descriptor's offset, or the end of the corresponding array for the
final geometry, defines each range end. Separate range-count fields are not
stored. Grid dimensions are still retained as `gridNodeSize_` for interpolation.
This gives CPU and GPU code the same range convention.

`gridNodeSize_` is an `int3`; signed-distance storage is x-major and uses `linearIndex(x, y, z, sizeX, sizeY)`. Grid spacing is stored as its inverse because contact detection performs interpolation repeatedly. Surface triangles store local `int3` node connectivity, while each surface node stores a local position and its integration area.

## Insertion Pipeline

1. Validate grid dimensions, spacing, signed distances, surface nodes, and connectivity.
2. Read the already-built local frame and cached `boundingRadius()`, `volume()`, and `unitDensityInertiaTensor()` from `LSInfo`.
3. Accumulate triangle area to nodes, or use the documented fallback when triangles are absent.
4. Append one descriptor followed by the three variable-length ranges, preserving the input coordinates and mass properties.

The returned geometry index is stable. `LSParticle::setGeometry()` copies the host ranges required by CPU contact detection and stores the central geometry index used by device kernels.

## Resolution Guidance

The signed-distance grid must contain at least two nodes per axis. Finer spacing improves interpolation, volume, inertia, and contact accuracy but increases host copies, device memory, and LS-LS search work. For SPH walls, the boundary grid spacing must not exceed the configured smoothing length. Inspect a generated grid with `LSInfo::outputGridVTI()` before running an expensive case when sign convention or padding is uncertain.

Fixed geometry deliberately keeps zero volume and inertia. Use the `isFixed` flag in `LSInfo::buildLSGrid()` only for prescribed or infinite-mass boundaries; using it for a movable body prevents mass construction. For example, use `wall.buildLSGrid(50, true)` for resolution-based construction or `wall.buildLSGrid(spacing, 2, true)` for explicit spacing and padding, then call `simulation.addGeometry(wall)`.

The complete generated-shape catalog and dimension conventions are documented in
[`data/`](../data/README.md#closed-primitive-geometries). Shapes with a cavity,
such as `Torus` and `Link`, use closed surfaces that preserve the hole rather
than a radial deformation of a sphere. `LSInfo::surfaceAABBMin/Max()` compute
the AABB of the current surface points, without padding or another centroid
shift. Native and prepared geometry use the same public contract; invalid or
empty surfaces reject these queries with `std::logic_error`.

SDF generation instead uses internal native-frame sampling bounds. A
`PlaneWall` retains a finite three-dimensional sampling region even when the
surface itself has zero thickness. Call `estimateGridNodeSize(spacing, padding)`
to inspect the dimensions before allocating a native shape's grid; it shares
the builder's dimension calculation and does not mutate the geometry. A
data-only prepared geometry cannot estimate or rebuild native grid dimensions.
Its saved grid extent is read directly from its origin through
`origin + spacing * (size - 1)` componentwise, including existing padding.
Surface refinement spacing and Cartesian SDF spacing remain independent inputs;
these interfaces do not change the centroid or mass-integration algorithm.
