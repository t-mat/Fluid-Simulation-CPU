#ifndef FLUID_SIMULATION_CPU_RENDERLINES_H
#define FLUID_SIMULATION_CPU_RENDERLINES_H

#include "../Physics/SPHSolver.h"
#include "../IO/tgaimage.h"
#include "../Math/Vec.h"
#include <iomanip>
#include <sstream>
#include <algorithm>

inline void renderFrame(const SPHSolver<3>& solver, int frame_number) {
    constexpr int width = 800;
    constexpr int height = 800;
    TGAImage image(width, height, TGAImage::RGB);

    std::vector<float> potential(width * height, 0.0f);
    std::vector<float> pixel_z(width * height, -1000.0f);

    auto particles = solver.getParticles();

    std::sort(particles.begin(), particles.end(), [](const Particle_3D& a, const Particle_3D& b) {
        return a.position.z() < b.position.z();
    });

    constexpr int radius = 6.5;
    constexpr auto radiusSq = static_cast<float>(radius * radius);

    for (const auto& p : particles) {
        const float proj_x = p.position.x() + p.position.z() * 0.4f;
        const float proj_y = p.position.y() + p.position.z() * 0.3f;
        const float z_depth = p.position.z();

        const int screen_x = static_cast<int>((proj_x + 3.5f) / 7.0f * width);
        const int screen_y = static_cast<int>((proj_y + 2.0f) / 12.0f * height);

        for (int iy = screen_y - radius; iy <= screen_y + radius; ++iy) {
            for (int ix = screen_x - radius; ix <= screen_x + radius; ++ix) {
                if (ix < 0 || ix >= width || iy < 0 || iy >= height) continue;

                auto
                    dx = static_cast<float>(ix - screen_x),
                    dy = static_cast<float>(iy - screen_y),
                    d2 = dx * dx + dy * dy;

                if (d2 < radiusSq) {
                    float weight = 1.0f - (d2 / radiusSq);
                    int idx = iy * width + ix;
                    potential[idx] += weight * weight;

                    if (weight > 0.05f) {
                        pixel_z[idx] = z_depth;
                    }
                }
            }
        }
    }

    constexpr float threshold = 0.25f;
    for (int y = 0; y < height; ++y) {
        for (int x = 0; x < width; ++x) {
            int idx = y * width + x;
            float val = potential[idx];

            if (val > threshold) {
                float z = pixel_z[idx];

                float depth_factor = std::clamp((z + 1.0f) / 2.0f, 0.0f, 1.0f);

                auto r = static_cast<uint8_t>(10.0f + depth_factor * 40.0f);
                auto g = static_cast<uint8_t>(60.0f + depth_factor * 120.0f);
                auto b = static_cast<uint8_t>(150.0f + depth_factor * 105.0f);

                if (val < threshold + 0.15f) {
                    r = static_cast<uint8_t>(r * 0.6f);
                    g = static_cast<uint8_t>(g * 0.6f);
                    b = static_cast<uint8_t>(b * 0.6f);
                }

                image.set(x, y, TGAColor{b, g, r, 255});
            }
        }
    }

    std::ostringstream filename;

    filename << "frame_" << std::setw(4) << std::setfill('0') << frame_number << ".tga";
    image.write_tga_file(filename.str(), true, false);
}

void renderFrame2D(const SPHSolver<2>& solver, int frame_number) {
    constexpr int width = 800;
    constexpr int height = 800;
    TGAImage image(width, height, TGAImage::RGB);

    std::vector<float> potential(width * height, 0.0f);

    auto particles = solver.getParticles();

    const int radius = 13;
    const float radiusSq = static_cast<float>(radius * radius);

    for (const auto& p : particles) {
        const int screen_x = static_cast<int>((p.position.x() + 5.0f) / 10.0f * width);
        const int screen_y = static_cast<int>(p.position.y() / 10.0f * height);

        for (int iy = screen_y - radius; iy <= screen_y + radius; ++iy) {
            for (int ix = screen_x - radius; ix <= screen_x + radius; ++ix) {
                if (ix < 0 || ix >= width || iy < 0 || iy >= height) continue;

                float dx = static_cast<float>(ix - screen_x);
                float dy = static_cast<float>(iy - screen_y);
                float d2 = dx * dx + dy * dy;

                if (d2 < radiusSq) {
                    float weight = 1.0f - (d2 / radiusSq);
                    potential[iy * width + ix] += weight * weight;
                }
            }
        }
    }

    constexpr float threshold = 0.4f;
    for (int y = 0; y < height; ++y) {
        for (int x = 0; x < width; ++x) {
            float val = potential[y * width + x];
            if (val > threshold) {
                uint8_t blue = static_cast<uint8_t>(std::min(255.0f, 180.0f + val * 15.0f));
                uint8_t green = static_cast<uint8_t>(std::min(255.0f, 100.0f + val * 10.0f));
                TGAColor waterColor{blue, green, 30, 255};
                image.set(x, y, waterColor);
            }
        }
    }

    std::ostringstream filename;
    filename << "frame_" << std::setw(4) << std::setfill('0') << frame_number << ".tga";
    image.write_tga_file(filename.str(), true, false);
}

#endif //FLUID_SIMULATION_CPU_RENDERLINES_H