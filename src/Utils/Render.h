#ifndef FLUID_SIMULATION_CPU_RENDERLINES_H
#define FLUID_SIMULATION_CPU_RENDERLINES_H

#include "../Physics/SPHSolver.h"
#include "../IO/tgaimage.h"
#include "../Math/Vec.h"
#include <iomanip>
#include <sstream>
#include <algorithm>
#include <numeric>

template <int Dim>
struct RenderContext {
    const SPHSolver<Dim> &solver;
    TGAImage &image;
    std::vector<float> &potential;
    std::vector<float> &pixelZ;
    int &frameNumber;
    std::vector<uint32_t> &particleIndices;
};

inline void renderFrame(RenderContext<3> &context) {
    std::fill(context.potential.begin(), context.potential.end(), 0.0f);
    std::fill(context.pixelZ.begin(), context.pixelZ.end(), -1000.0f);
    context.image.clear();

    const auto& particles = context.solver.getParticles();

    if (context.particleIndices.size() != particles.size()) {
        context.particleIndices.resize(particles.size());
    }
    std::iota(context.particleIndices.begin(), context.particleIndices.end(), 0);

    std::sort(context.particleIndices.begin(), context.particleIndices.end(),
        [&particles](uint32_t a, uint32_t b) {
            return particles[a].position.z() < particles[b].position.z();
        });

    constexpr int radius = 6;
    constexpr auto radiusSq = static_cast<float>(radius * radius);

    for (uint32_t idx : context.particleIndices) {
        const auto& p = particles[idx];

        const float proj_x = p.position.x() + p.position.z() * 0.4f;
        const float proj_y = p.position.y() + p.position.z() * 0.3f;
        const float z_depth = p.position.z();

        const int screen_x = static_cast<int>((proj_x + 3.5f) / 7.0f * context.image.width());
        const int screen_y = context.image.height() - 1 - static_cast<int>((proj_y + 2.0f) / 12.0f * context.image.height());

        for (int iy = screen_y - radius; iy <= screen_y + radius; ++iy) {
            for (int ix = screen_x - radius; ix <= screen_x + radius; ++ix) {
                if (ix < 0 || ix >= context.image.width() || iy < 0 || iy >= context.image.height()) continue;

                auto
                    dx = static_cast<float>(ix - screen_x),
                    dy = static_cast<float>(iy - screen_y),
                    d2 = dx * dx + dy * dy;

                if (d2 < radiusSq) {
                    float weight = 1.0f - (d2 / radiusSq);
                    int pIdx = iy * context.image.width() + ix;
                    context.potential[pIdx] += weight * weight;

                    if (weight > 0.05f) {
                        context.pixelZ[pIdx] = z_depth;
                    }
                }
            }
        }
    }

    constexpr float threshold = 0.25f;
    for (int y = 0; y < context.image.height(); ++y) {
        for (int x = 0; x < context.image.width(); ++x) {
            int idx = y * context.image.width() + x;
            float val = context.potential[idx];

            if (val > threshold) {
                float z = context.pixelZ[idx];

                float depth_factor = std::clamp((z + 1.0f) / 2.0f, 0.0f, 1.0f);

                auto r = static_cast<uint8_t>(10.0f + depth_factor * 40.0f);
                auto g = static_cast<uint8_t>(60.0f + depth_factor * 120.0f);
                auto b = static_cast<uint8_t>(150.0f + depth_factor * 105.0f);

                if (val < threshold + 0.15f) {
                    r = static_cast<uint8_t>(r * 0.6f);
                    g = static_cast<uint8_t>(g * 0.6f);
                    b = static_cast<uint8_t>(b * 0.6f);
                }

                context.image.set(x, y, TGAColor{b, g, r, 255});
            }
        }
    }

    std::ostringstream filename;
    filename << "frame_" << std::setw(4) << std::setfill('0') << context.frameNumber << ".tga";
    context.image.write_tga_file(filename.str(), false, true);

    context.frameNumber++;
}

void renderFrame2D(RenderContext<2> &context) {
    std::fill(context.potential.begin(), context.potential.end(), 0.0f);
    context.image.clear();

    const auto& particles = context.solver.getParticles();

    constexpr int radius = 13;
    constexpr float radiusSq = static_cast<float>(radius * radius);

    for (const auto& p : particles) {
        const int screen_x = static_cast<int>((p.position.x() + 5.0f) / 10.0f * context.image.width());
        const int screen_y = context.image.height() - 1 - static_cast<int>(p.position.y() / 10.0f * context.image.height());

        for (int iy = screen_y - radius; iy <= screen_y + radius; ++iy) {
            for (int ix = screen_x - radius; ix <= screen_x + radius; ++ix) {
                if (ix < 0 || ix >= context.image.width() || iy < 0 || iy >= context.image.height()) continue;

                float dx = static_cast<float>(ix - screen_x);
                float dy = static_cast<float>(iy - screen_y);
                float d2 = dx * dx + dy * dy;

                if (d2 < radiusSq) {
                    float weight = 1.0f - (d2 / radiusSq);
                    context.potential[iy * context.image.width() + ix] += weight * weight;
                }
            }
        }
    }

    constexpr float threshold = 0.4f;
    for (int y = 0; y < context.image.height(); ++y) {
        for (int x = 0; x < context.image.width(); ++x) {
            float val = context.potential[y * context.image.width() + x];
            if (val > threshold) {
                uint8_t blue = static_cast<uint8_t>(std::min(255.0f, 180.0f + val * 15.0f));
                uint8_t green = static_cast<uint8_t>(std::min(255.0f, 100.0f + val * 10.0f));
                TGAColor waterColor{blue, green, 30, 255};

                context.image.set(x, y, waterColor);
            }
        }
    }

    std::ostringstream filename;
    filename << "frame_" << std::setw(4) << std::setfill('0') << context.frameNumber << ".tga";
    context.image.write_tga_file(filename.str(), false, true);

    context.frameNumber++;
}

#endif //FLUID_SIMULATION_CPU_RENDERLINES_H