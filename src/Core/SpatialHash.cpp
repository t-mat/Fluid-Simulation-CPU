#include <algorithm>
#include <ranges>
#include "SpatialHash.h"

uint32_t SpatialHash::hashFunction_3d(int x, int y, int z) {
    uint32_t h = (static_cast<uint32_t>(x) * 92837111) ^
                 (static_cast<uint32_t>(y) * 68928749) ^
                 (static_cast<uint32_t>(z) * 28392348);
    return h & (TABLE_SIZE - 1);
}

uint32_t SpatialHash::hashFunction_2d(int x, int y) {
    uint32_t h = (static_cast<uint32_t>(x) * 92837111) ^
                 (static_cast<uint32_t>(y) * 68928749);
    return h & (TABLE_SIZE - 1);
}

void SpatialHash::build_3D(const std::vector<Particle_3D>& particles) {
    if (entries.size() != particles.size()) entries.resize(particles.size());
    std::ranges::fill(cellStarts.begin(), cellStarts.end(), EMPTY_CELL);

    const float invH = 1 / cellSize;

    for (uint32_t i = 0; i < particles.size(); ++i) {
        const int ix = static_cast<int>((particles[i].position.x() + 10.0) * invH);
        const int iy = static_cast<int>((particles[i].position.y() + 10.0) * invH);
        const int iz = static_cast<int>((particles[i].position.z() + 10.0) * invH);

        const uint32_t h_val = hashFunction_3d(ix, iy, iz);
        entries[i] = {h_val, i};
    }

    std::ranges::sort(entries, [](const Entry& a, const Entry& b) {
        return a.hash < b.hash;
    });

    for (uint32_t i = 0; i < entries.size(); ++i) {
        if (i == 0 || entries[i].hash != entries[i - 1].hash) {
            cellStarts[entries[i].hash] = i;
        }
    }
}

void SpatialHash::build_2D(const std::vector<Particle_2D>& particles) {
    if (entries.size() != particles.size()) entries.resize(particles.size());
    std::ranges::fill(cellStarts.begin(), cellStarts.end(), EMPTY_CELL);

    const float invH = 1 / cellSize;

    for (uint32_t i = 0; i < particles.size(); ++i) {
        const int ix = static_cast<int>((particles[i].position.x() + 10.0) * invH);
        const int iy = static_cast<int>((particles[i].position.y() + 10.0) * invH);

        const uint32_t h_val = hashFunction_2d(ix, iy);
        entries[i] = {h_val, i};
    }

    std::ranges::sort(entries, [](const Entry& a, const Entry& b) {
        return a.hash < b.hash;
    });

    for (uint32_t i = 0; i < entries.size(); ++i) {
        if (i == 0 || entries[i].hash != entries[i - 1].hash) {
            cellStarts[entries[i].hash] = i;
        }
    }
}

void SpatialHash::queryNeighbors_3D(const int ix,
                                    const int iy,
                                    const int iz,
                                    std::vector<uint32_t>& outNeighbors) const {
    for (int dx = -1; dx <= 1; dx++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dz = -1; dz <= 1; dz++) {
                const uint32_t h = hashFunction_3d(ix + dx, iy + dy, iz + dz);
                uint32_t index = cellStarts[h];

                if (index == EMPTY_CELL) continue;

                while (index < entries.size() && entries[index].hash == h) {
                    outNeighbors.push_back(entries[index].particleIdx);
                    index++;
                }
            }
        }
    }
}

void SpatialHash::queryNeighbors_2D(const int ix,
                                    const int iy,
                                    std::vector<uint32_t>& outNeighbors) const {
    for (int dx = -1; dx <= 1; dx++) {
        for (int dy = -1; dy <= 1; dy++) {
            const uint32_t h = hashFunction_2d(ix + dx, iy + dy);
            uint32_t index = cellStarts[h];

            if (index == EMPTY_CELL) continue;

            while (index < entries.size() && entries[index].hash == h) {
                outNeighbors.push_back(entries[index].particleIdx);
                index++;
            }
        }
    }
}


