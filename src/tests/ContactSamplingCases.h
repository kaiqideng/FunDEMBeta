/** Shared host/CUDA tests for signed-distance cell-domain rejection and boundary semantics. */
#pragma once

#include "execution/contactDetection.h"

#include <limits>

namespace fundem::test
{

/** Returns the first failed case, with zero denoting a complete pass. */
FUNDEM_MATH_HD inline int contactSamplingDomainCases()
{
    using math::Real;
    using math::Vec3;
    const Real samples[8]{-.5, .5, -.5, .5, -.5, .5, -.5, .5};
    Real overlap = 7;
    Vec3 gradient{1, 2, 3};
    const auto dimensions = make_int3(2, 2, 2);
    if (!execution::sampleLevelSetContact(overlap, gradient, samples, {.25, .5, .5}, {}, 1, dimensions, 0) || overlap != .25 || gradient != Vec3{1, 0, 0})
        return 1;
    if (!execution::sampleLevelSetContact(overlap, gradient, samples, {0, .5, .5}, {}, 1, dimensions, 0) || overlap != .5 || gradient != Vec3{1, 0, 0})
        return 2;
    if (!execution::sampleLevelSetContact(overlap, gradient, samples, {.5, .5, .5}, {}, 1, dimensions, 0) || overlap != 0 || gradient != Vec3{1, 0, 0})
        return 3;
    if (!execution::sampleLevelSetContact(overlap, gradient, samples, {10.125, 20.25, 30.25}, {10, 20, 30}, 2, dimensions, 0) || overlap != .25 || gradient != Vec3{2, 0, 0})
        return 4;
    if (!execution::detectLevelSetContact(overlap, gradient, samples, {.25, .5, .5}, {}, math::Quaternion::identity(), {}, 1, dimensions, 0) || overlap != .25 || gradient != Vec3{1, 0, 0})
        return 5;

    const Real outside[]{std::numeric_limits<Real>::quiet_NaN(),
                         std::numeric_limits<Real>::infinity(),
                         -std::numeric_limits<Real>::infinity(),
                         1.e300,
                         -1.e300,
                         -1.0,
                         -std::numeric_limits<Real>::min(),
                         1.0,
                         1.0 + std::numeric_limits<Real>::epsilon()};
    for (int axis = 0; axis < 3; ++axis)
        for (int index = 0; index < static_cast<int>(sizeof(outside) / sizeof(outside[0])); ++index)
        {
            Vec3 query{.25, .5, .5};
            if (axis == 0)
                query.x = outside[index];
            else if (axis == 1)
                query.y = outside[index];
            else
                query.z = outside[index];
            overlap = 7;
            gradient = {1, 2, 3};
            // A rejected cell-domain query has no grid access. A null sample pointer
            // makes this promise observable on both the host and the device.
            if (execution::sampleLevelSetContact(overlap, gradient, static_cast<const Real*>(nullptr), query, {}, 1, dimensions, 0) || overlap != 0 || gradient != Vec3::zero())
                return 100 + 10 * axis + index;
        }
    const int invalidSizes[]{1, 0, std::numeric_limits<int>::min()};
    for (int axis = 0; axis < 3; ++axis)
        for (int index = 0; index < 3; ++index)
        {
            auto shape = make_int3(2, 2, 2);
            if (axis == 0)
                shape.x = invalidSizes[index];
            else if (axis == 1)
                shape.y = invalidSizes[index];
            else
                shape.z = invalidSizes[index];
            overlap = 7;
            gradient = {1, 2, 3};
            if (execution::sampleLevelSetContact(overlap, gradient, static_cast<const Real*>(nullptr), {.25, .5, .5}, {}, 1, shape, 0) || overlap != 0 || gradient != Vec3::zero())
                return 200 + 10 * axis + index;
        }
    overlap = 7;
    gradient = {1, 2, 3};
    if (execution::sampleLevelSetContact(overlap, gradient, static_cast<const Real*>(nullptr), {2, 2, 2}, {}, std::numeric_limits<Real>::max(), dimensions, 0) || overlap != 0 ||
        gradient != Vec3::zero())
        return 300;
    return 0;
}

} // namespace fundem::test
