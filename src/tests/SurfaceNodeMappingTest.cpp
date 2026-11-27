#include "interaction/surfaceNodeMapping.h"
#include "data/myLSObject.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
using namespace fundem;

void require(bool value, const char* message)
{
    if (!value)
        throw std::runtime_error(message);
}

int linearLookup(const surfaceNodeMappingContainer& mappings, int owner, int node)
{
    if (owner < 0 || node < 0)
        return -1;
    const auto& rows = mappings.host();
    for (std::size_t index = 0; index < rows.size(); ++index)
        if (rows[index].ownerParticleIndex_ == owner && rows[index].particleSurfaceNodeIndex_ == node)
            return static_cast<int>(index);
    return -1;
}

void requireEquivalent(const surfaceNodeMappingContainer& mappings, int owner, int node)
{
    require(mappings.mappingIndex(owner, node) == linearLookup(mappings, owner, node), "Mapping lookup differs from the ordered-table reference.");
}

std::unique_ptr<levelset::LSInfo> geometry(int surfaceCount)
{
    std::vector<math::Vec3> points;
    std::vector<int3> triangles;
    for (int index = 0; index < surfaceCount; ++index)
    {
        const math::Real angle = 2.0 * math::pi * index / surfaceCount;
        points.push_back({0.5 * std::cos(angle), 0.5 * std::sin(angle), 0.0});
    }
    for (int index = 1; index + 1 < surfaceCount; ++index)
        triangles.push_back({0, index, index + 1});
    return levelset::LSInfo::fromPreparedData({-1.0, -1.0, -1.0}, 2.0, {2, 2, 2}, std::vector<math::Real>(8, 1.0), points, triangles, 1.0, 0.0,
                                              math::Mat3::zero());
}

void generatedAndRegeneratedTables()
{
    LSGeometryContainer geometries;
    const auto small = geometry(3), large = geometry(7);
    const int smallIndex = geometries.add(*small), largeIndex = geometries.add(*large);
    LSParticleContainer particles;
    surfaceNodeMappingContainer mappings;
    mappings.generate(particles, geometries);
    require(mappings.nodeCount() == 0 && mappings.mappingIndex(0, 0) == -1, "An empty generated table returned a mapping.");

    const auto append = [&](int geometryIndex)
    {
        LSParticle particle;
        particle.setGeometry(geometries, geometryIndex);
        particles.host().push_back(particle);
    };
    append(smallIndex);
    append(largeIndex);
    append(smallIndex);
    mappings.generate(particles, geometries);
    require(mappings.nodeCount() == 13, "Mixed geometry surface counts produced the wrong expanded table size.");
    for (int owner = -1; owner <= 4; ++owner)
        for (int node = -1; node <= 9; ++node)
            requireEquivalent(mappings, owner, node);
    require(mappings.mappingIndex(1, 6) == 9 && mappings.mappingIndex(2, 0) == 10, "Owner-local surface indices lost their generated offsets.");
    const int extreme = std::numeric_limits<int>::max();
    for (const int negative : {-1, std::numeric_limits<int>::min()})
    {
        requireEquivalent(mappings, negative, 0);
        requireEquivalent(mappings, 0, negative);
    }
    requireEquivalent(mappings, extreme, 0);
    requireEquivalent(mappings, 0, extreme);
    requireEquivalent(mappings, extreme, extreme);

    particles.host()[0].setGeometry(geometries, largeIndex);
    particles.host().resize(2);
    mappings.generate(particles, geometries);
    require(mappings.nodeCount() == 14 && mappings.mappingIndex(1, 0) == 7 && mappings.mappingIndex(2, 0) == -1,
            "Regeneration retained obsolete geometry offsets or a removed owner.");
    for (int owner = 0; owner <= 2; ++owner)
        for (int node = 0; node <= 8; ++node)
            requireEquivalent(mappings, owner, node);
    particles.host().clear();
    mappings.generate(particles, geometries);
    require(mappings.nodeCount() == 0 && mappings.mappingIndex(1, 6) == -1, "Regenerating an empty population retained an old mapping.");
}

void sortedManualTable()
{
    surfaceNodeMappingContainer mappings;
    mappings.host() = {{91, 2, 3}, {94, 2, 7}, {97, 2, 7}, {12, 5, 0}, {17, 5, 9}, {25, 20, 2}};
    for (int owner = 0; owner <= 22; ++owner)
        for (int node = 0; node <= 11; ++node)
            requireEquivalent(mappings, owner, node);
    require(mappings.mappingIndex(2, 7) == 1, "An ordered duplicate did not return the first matching row.");
    require(mappings.mappingIndex(3, 0) == -1 && mappings.mappingIndex(5, 8) == -1, "A missing owner or sparse local node produced a false match.");
}

surfaceNodeMappingContainer millionRowTable()
{
    surfaceNodeMappingContainer mappings;
    auto& rows = mappings.host();
    rows.reserve(1000000);
    for (int owner = 0; owner < 1000; ++owner)
        for (int node = 0; node < 1000; ++node)
            rows.push_back({node, owner, node});
    return mappings;
}

void millionRowQueries(bool benchmark)
{
    auto mappings = millionRowTable();
    for (const auto query : {std::pair<int, int>{0, 0}, {500, 500}, {999, 999}, {1000, 0}, {999, 1000}})
        requireEquivalent(mappings, query.first, query.second);
    if (!benchmark)
        return;
    constexpr int queries = 2000;
    volatile std::int64_t checksum = 0;
    const auto start = std::chrono::steady_clock::now();
    for (int index = 0; index < queries; ++index)
    {
        const int owner = 996 + (index % 4), node = 968 + (index % 32);
        const int result = mappings.mappingIndex(owner, node);
        require(result == owner * 1000 + node, "A repeated tail query returned the wrong mapping.");
        checksum += result;
    }
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    std::cout << "MAPPING_BENCHMARK rows=" << mappings.hostSize() << " queries=" << queries << " milliseconds=" << elapsed << " checksum=" << checksum << '\n';
}
} // namespace

int main(int argc, char** argv)
{
    try
    {
        generatedAndRegeneratedTables();
        sortedManualTable();
        millionRowQueries(argc == 2 && std::string(argv[1]) == "--benchmark");
        std::cout << "Surface-node mapping checks passed.\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "Surface-node mapping checks failed: " << error.what() << '\n';
        return 1;
    }
}
