/**
 * @file Indexing.h
 * @brief Provides grid coordinate and multidimensional index helpers.
 */
#pragma once

#include "Constants.h"

#include <climits>

namespace fundem::math
{

/** Converts a 3D grid coordinate to an x-major linear index. */
FUNDEM_MATH_HD constexpr int linearIndex(int x, int y, int z, int sizeX, int sizeY) noexcept { return (z * sizeY + y) * sizeX + x; }

/** Maps a visited cell back into its periodic axis, without duplicating cells. */
FUNDEM_MATH_HD inline int gridCell(int coordinate, int size, bool periodic) noexcept
{
    if (!periodic)
        return coordinate;
    const int cell = coordinate % size;
    return cell < 0 ? cell + size : cell;
}

/** Returns a finite cell span; a wide periodic query visits the entire axis once. */
FUNDEM_MATH_HD inline void gridAxisRange(int& begin, int& end, Real coordinate, Real extent, int size, bool periodic) noexcept
{
    if (periodic)
    {
        if (2.0 * extent + 1.0 >= size)
        {
            begin = 0;
            end = size - 1;
            return;
        }
        if (!isFinite(coordinate) || extent != extent || extent < 0.0)
        {
            begin = end = 0;
            return;
        }
        if (coordinate < 0.0 || coordinate >= size)
        {
            coordinate = ::fmod(coordinate, static_cast<Real>(size));
            if (coordinate < 0.0)
                coordinate += size;
        }
        Real lower = detail::floor(coordinate - extent);
        Real upper = detail::floor(coordinate + extent);
        if (upper >= static_cast<Real>(INT_MAX))
        {
            // Translate the entire wrapped range to equivalent indices before narrowing.
            lower -= size;
            upper -= size;
        }
        begin = static_cast<int>(lower);
        end = static_cast<int>(upper);
        if (end - begin >= size)
            end = begin + size - 1;
        return;
    }
    const Real lower = coordinate - extent, upper = coordinate + extent;
    begin = lower >= size ? size - 1 : (lower > 0.0 ? static_cast<int>(detail::floor(lower)) : 0);
    end = upper >= size ? size - 1 : (upper > 0.0 ? static_cast<int>(detail::floor(upper)) : 0);
}

} // namespace fundem::math
