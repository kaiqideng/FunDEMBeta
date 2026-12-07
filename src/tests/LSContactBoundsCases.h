/**
 * @file LSContactBoundsCases.h
 * @brief Geometry and expected contacts shared by the CPU and CUDA broad-phase regressions.
 */
#pragma once

#include "data/myLSObject.h"
#include "interaction/contact.h"
#include "particle/LSParticle.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <vector>

namespace fundem::test
{

inline void addCapsuleTipPair(const materialContainer& materials, LSGeometryContainer& geometries, LSParticleContainer& levelSets, particleContainer& spheres)
{
    using math::Real;
    using math::Vec3;
    // The ring samples miss the tips at ±1.625. The sphere center is on the positive tip of the sampled SDF.
    std::vector<Vec3> nodes;
    for (Real x : {-1.375, 1.375})
        nodes.insert(nodes.end(), {{x, .5, 0}, {x, 0, .5}, {x, -.5, 0}, {x, 0, -.5}});

    std::vector<int3> triangles{{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}};
    for (int i = 0; i < 4; ++i)
    {
        const int next = (i + 1) % 4;
        triangles.push_back({i, next, 4 + i});
        triangles.push_back({next, 4 + next, 4 + i});
    }
    std::vector<Real> distances;
    for (int z = -16; z <= 16; ++z)
        for (int y = -16; y <= 16; ++y)
            for (int x = -16; x <= 16; ++x)
                distances.push_back(math::norm(Vec3{std::max(0.0, std::abs(.125 * x) - 1.0), .125 * y, .125 * z}) - .625);

    const auto geometry = levelset::LSInfo::fromPreparedData({-2, -2, -2}, .125, make_int3(33, 33, 33), distances, nodes, triangles, math::norm(nodes.front()), 0, math::Mat3::zero());
    LSParticle capsule;
    capsule.setGeometry(geometries, geometries.add(*geometry));
    capsule.setMaterial(materials, 0);
    capsule.setInfiniteMass();
    levelSets.host().push_back(capsule);

    particle sphere;
    sphere.setRadius(.0625);
    sphere.setMaterial(materials, 0);
    sphere.setPosition({1.625, 0, 0});
    spheres.host().push_back(sphere);
}

inline void checkCapsuleTipContacts(const contactContainer& contacts)
{
    if (contacts.hostSize() != 1 || contacts.host().front().overlap() != .0625)
        throw std::runtime_error("The sphere must contact the unsampled capsule tip with overlap 0.0625.");
}

inline void addTouchingBoxes(const materialContainer& materials, LSGeometryContainer& geometries, LSParticleContainer& particles)
{
    for (math::Real side : {.5, 2.0})
    {
        levelset::BoxParticle box({side, side, side});
        box.buildLSGrid(.25, 2, false);
        LSParticle body;
        body.setGeometry(geometries, geometries.add(box));
        body.setMaterial(materials, 0);
        if (side == .5)
            body.setPosition({1.25, .75, .75});
        particles.host().push_back(body);
    }
}

inline void checkTouchingBoxContacts(const contactContainer& contacts, const LSParticle& master)
{
    // Four nodes of the small box touch the plane x = 1, including the slave's farthest corner (1,1,1).
    std::set<int> touched;
    for (const auto& c : contacts.host())
    {
        const int node = c.particleSurfaceNodeIndex();
        if (c.masterParticleIndex() != 0 || c.slaveParticleIndex() != 1 || c.overlap() != 0 || node < 0 ||
            static_cast<std::size_t>(node) >= master.surfaceNodes().size() ||
            master.position().x + master.surfaceNodes()[node].position_.x != 1 || !touched.insert(node).second)
            throw std::runtime_error("Unexpected box-face contact or duplicate master node.");
    }
    if (touched.size() != 4)
        throw std::runtime_error("All four tangent box-face nodes must survive broad-phase filtering.");
}

} // namespace fundem::test
