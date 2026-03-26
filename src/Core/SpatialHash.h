#ifndef FLUID_SIMULATION_CPU_SPATIALHASH_H
#define FLUID_SIMULATION_CPU_SPATIALHASH_H

#include <vector>
#include "Particle.h"

struct SpatialHash {

    struct Entry {
        uint32_t hash;
        uint32_t particleIdx;
    };

    std::vector<Entry> entries;
    std::vector<uint32_t> cellStarts;

    void queryNeighbors_3D(int ix, int iy, int iz, std::vector<uint32_t>& outNeighbors) const;
    void queryNeighbors_2D(int ix, int iy, std::vector<uint32_t>& outNeighbors) const;
    void build_3D(const std::vector<Particle_3D>& particles);
    void build_2D(const std::vector<Particle_2D>& particles);

    explicit SpatialHash(const double h) : cellSize(h) {
        cellStarts.resize(TABLE_SIZE, EMPTY_CELL);
    }

private:
    static constexpr uint32_t EMPTY_CELL = 0xFFFFFFFF;
    static constexpr uint32_t TABLE_SIZE = 131072;

    float cellSize;
    static uint32_t hashFunction_3d(int x, int y, int z);
    static uint32_t hashFunction_2d(int x, int y);

};


#endif //FLUID_SIMULATION_CPU_SPATIALHASH_H