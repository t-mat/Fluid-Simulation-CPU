#ifndef FLUID_SIMULATION_CPU_SPHSOLVER_H
#define FLUID_SIMULATION_CPU_SPHSOLVER_H

#include <complex>

#include "../Utils/ThreadPool.h"
#include "../Core/SpatialHash.h"
#include "../Core/Particle.h"
#include "../Math/Vec.h"

#include <vector>
#include <random>
#include <type_traits>

template <int Dim>
struct SPHSolver {
public:
    static constexpr int MAX_NEIGHBORS_RESERVED_2D = 1024;
    static constexpr int MAX_NEIGHBORS_RESERVED_3D = 1024;

    using TVec = std::conditional_t<Dim == 2, Vec2f, Vec3f>;
    using TParticle = std::conditional_t<Dim == 2, Particle_2D, Particle_3D>;

    float h;
    float mass;
    float restDensity;
    float gasConstant;
    float viscosity;
    TVec gravity;

    float h2;
    constexpr static float sigma = 0.4f;
    constexpr static float tensionThreshold = 4.0f;

    SPHSolver(const float h_val, const float m_val, const float r_density,
              const float gas_const, const float visc, const TVec grav)
        : h(h_val), mass(m_val), restDensity(r_density), gasConstant(gas_const), viscosity(visc), gravity(grav), hash(h_val) {
        updateKernelConstants();
    }

    void updateKernelConstants() {
        h2 = h * h;

        if constexpr (Dim == 2) {
            const float h5 = std::pow(h, 5);
            const float h8 = std::pow(h, 8);

            poly6Coef = 4.0f / (GraphicsUtils::PI * h8);
            poly6GradCoef = -24.0f / (GraphicsUtils::PI * h8);
            poly6LapCoef = -48.0f / (GraphicsUtils::PI * h8);
            spikyGradCoef = -30.0f / (GraphicsUtils::PI * h5);
            viscosityLapCoef = 40.0f / (GraphicsUtils::PI * h5);
        } else if (Dim == 3) {
            const float h6 = std::pow(h, 6);
            const float h9 = std::pow(h, 9);

            poly6Coef = 315.0f / (64.0f * GraphicsUtils::PI * h9);
            poly6GradCoef = -945.0f / (32.0f * GraphicsUtils::PI * h9);
            poly6LapCoef = poly6GradCoef;
            spikyGradCoef = -45.0f / (GraphicsUtils::PI * h6);
            viscosityLapCoef = 45.0f / (GraphicsUtils::PI * h6);
        } else {
            // TODO: Throw an error.
            exit(0);
        }
    }

    const std::vector<TParticle>& getParticles() const { return particles; }

    void init(const int xParticles, const int yParticles, const int zParticles, const float spacing) {
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_real_distribution dis(-0.008f, 0.008f);

        const float offsetX = static_cast<float>(xParticles - 1) * spacing * 0.5f;

        if constexpr (Dim == 2) {
            for (int x = 0 ; x < xParticles; x++) {
                for (int y = 0; y < yParticles; y++) {
                    const float px = (static_cast<float>(x) * spacing) - offsetX + dis(gen);
                    const float py = 0.2f + (static_cast<float>(y) * spacing) + dis(gen);
                    particles.emplace_back(Point2(px, py), mass);
                }
            }
        } else if (Dim == 3) {
            const float offsetZ = static_cast<float>(zParticles - 1) * spacing * 0.5f;
            for (int x = 0 ; x < xParticles; x++) {
                for (int y = 0; y < yParticles; y++) {
                    for (int z = 0 ; z < zParticles; z++) {
                        const float px = (static_cast<float>(x) * spacing) - offsetX + dis(gen);
                        const float py = 1.7f + (static_cast<float>(y) * spacing) + dis(gen);
                        const float pz = (static_cast<float>(z) * spacing) - offsetZ + dis(gen);
                        particles.emplace_back(Point3(px, py, pz), mass);
                    }
                }
            }
        }
    }

    void update(const float dt) {
        if constexpr (Dim == 2) {
            hash.build_2D(particles);
        } else if (Dim == 3) {
            hash.build_3D(particles);
        }

        computeDensityAndPressure();
        computeForces();
        integrate(dt);
    }

private:
    float poly6Coef;
    float poly6GradCoef;
    float poly6LapCoef;
    float spikyGradCoef;
    float viscosityLapCoef;

    std::vector<TParticle> particles;
    SpatialHash hash;

    float Poly6(const TVec& r, const float r2) const {
        if (r2 >= h2) return 0.0f;

        const float term = h2 - r2;
        return poly6Coef * term * term * term;
    }

    TVec Poly6Gradient(const TVec& r, const float r2) const {
        if (r2 <= 0.0f || r2 >= h2) return TVec{};

        const float term = h2 - r2;
        return poly6GradCoef * term * term * r;
    }

    float Poly6Laplacian(const TVec& r, const float r2) const {
        if (r2 >= h2) return 0.0f;

        const float term = h2 - r2;
        if constexpr (Dim == 2)
            return poly6LapCoef * term * (h2 - 3.0f * r2);
        return poly6LapCoef * term * (3.0f * h2 - 7.0f * r2);
    }

    TVec SpikyGradient(const TVec& r, float rLength) const {
        TVec rSafe = r;
        if (rLength <= GraphicsUtils::EPSILON) {
            if constexpr (Dim == 2) {
                rSafe = { 0.001f, 0.001f };
            } else if (Dim == 3) {
                rSafe = { 0.001f, 0.001f, 0.001f };
            }
        } else if (rLength >= h) {
            return TVec{};
        }

        const double term = h - rLength;
        if constexpr (Dim == 2) {
            return (rSafe / rLength) * spikyGradCoef * term;
        } else if (Dim == 3) {
            return (rSafe / rLength) * spikyGradCoef * term * term;
        }
        return TVec{};
    }

    [[nodiscard]] float ViscosityLaplacian(const float &rLength) const {
        if (rLength <= 0 || rLength >= h) return 0.0f;
        return viscosityLapCoef * (h - rLength);
    }

    void computeDensityAndPressure() {
        const int numParticles = particles.size();
        const u_int numThreads = std::thread::hardware_concurrency();
        const int chunkSize = (numParticles + numThreads - 1) / numThreads;

        for (int t = 0; t < numThreads; ++t) {
            ThreadPool::instance().enqueue([this, t, chunkSize, numParticles]() {
                const int startIdx = t * chunkSize;
                const int endIdx = std::min(startIdx + chunkSize, numParticles);

                std::vector<uint32_t> localNeighbors;
                if constexpr (Dim == 2) {
                    localNeighbors.reserve(MAX_NEIGHBORS_RESERVED_2D);
                } else if (Dim == 3) {
                    localNeighbors.reserve(MAX_NEIGHBORS_RESERVED_3D);
                }
                std::vector<uint8_t> seen(numParticles, 0);

                for (int i = startIdx; i < endIdx; ++i) {
                    auto &p_i = particles[i];
                    p_i.density = 0.0f;
                    localNeighbors.clear();
                    getNeighborsIds(p_i, localNeighbors);

                    for (const auto &neighborIdx: localNeighbors) {
                        if (seen[neighborIdx]) continue;
                        seen[neighborIdx] = 1;

                        const auto &neighbor = particles[neighborIdx];
                        const TVec rVec = neighbor.position - p_i.position;
                        const float r2 = rVec.lengthSquared();
                        p_i.density += (neighbor.mass * Poly6(rVec, r2));
                    }

                    // TODO: Consider clear seen?
                    for (const auto &neighborIdx : localNeighbors) {
                        seen[neighborIdx] = 0;
                    }

                    p_i.pressure = std::max(0.0f, gasConstant * (p_i.density - restDensity));
                }
            });
        }
        ThreadPool::instance().waitFinished();
    }

    void computeForces() {
        // TODO: Consider saving as part of the struct.

        const int numParticles = particles.size();
        const u_int numThreads = std::thread::hardware_concurrency();
        const int chunkSize = (numParticles + numThreads - 1) / numThreads;

        for (int t = 0 ; t < numThreads; ++t) {
            ThreadPool::instance().enqueue([this, t, chunkSize, numParticles]() {
                const int startIdx = t * chunkSize;
                const int endIdx = std::min(startIdx + chunkSize, numParticles);

                std::vector<uint32_t> localNeighbors;
                if constexpr (Dim == 2) {
                    localNeighbors.reserve(MAX_NEIGHBORS_RESERVED_2D);
                } else if (Dim == 3) {
                    localNeighbors.reserve(MAX_NEIGHBORS_RESERVED_3D);
                }
                std::vector<uint8_t> seen(numParticles, 0);

                for (int i = startIdx; i < endIdx; ++i) {
                    TVec pressureForce{}, viscosityForce{}, normal{};
                    float laplacianC = 0.0f;

                    auto &p_i = particles[i];
                    const float rho_i = p_i.density;
                    const float pressure_i = p_i.pressure;

                    localNeighbors.clear();
                    getNeighborsIds(p_i, localNeighbors);

                    for (const auto &neighborIdx : localNeighbors) {
                        // TODO: Check if this is the correct way to avoid duplications.
                        if (i == neighborIdx || seen[neighborIdx]) continue;
                        seen[neighborIdx] = 1;

                        const auto &neighbor = particles[neighborIdx];
                        const TVec rVec = p_i.position - neighbor.position;

                        const float r2 = rVec.lengthSquared();

                        if (r2 >= h2 ) continue;
                        const float rho_j = neighbor.density;
                        const float pressure_j = neighbor.pressure;

                        const float rLength = std::sqrt(r2);
                        pressureForce -= neighbor.mass * (pressure_i / (rho_i * rho_j) + pressure_j / (rho_j * rho_j)) * SpikyGradient(rVec, rLength);
                        viscosityForce += viscosity * neighbor.mass * (neighbor.velocity - p_i.velocity) / (rho_i * rho_j) * ViscosityLaplacian(rLength);

                        normal += (neighbor.mass / rho_j) * Poly6Gradient(rVec, r2);
                        laplacianC += (neighbor.mass / rho_j) * Poly6Laplacian(rVec, r2);
                    }

                    for (const auto &neighborIdx : localNeighbors) {
                        seen[neighborIdx] = 0;
                    }

                    TVec tensionForce{};
                    const float normalLen = normal.length();

                    if (normalLen >= tensionThreshold) {
                        tensionForce = -sigma * laplacianC * normal / (normalLen * rho_i);
                    }

                    p_i.force = pressureForce + viscosityForce + tensionForce + gravity;
                }
            });
        }
        ThreadPool::instance().waitFinished();
    }

    void integrate(float dt) {
        const int numParticles = particles.size();
        const unsigned int numThreads = std::thread::hardware_concurrency();
        const int chunkSize = (numParticles + numThreads - 1) / numThreads;

        for (int t = 0 ; t < numThreads; ++t) {
            float MAX_VELOCITY = 1.0f;
            if constexpr (Dim == 2) {
                MAX_VELOCITY = 10.0f;
            } else if (Dim == 3) {
                MAX_VELOCITY = 4.0f;
            }
            ThreadPool::instance().enqueue([this, t, chunkSize, numParticles, dt, MAX_VELOCITY]() {
                const int startIdx = t * chunkSize;
                const int endIdx = std::min(startIdx + chunkSize, numParticles);

                for (int i = startIdx; i < endIdx; ++i) {
                    auto &p = particles[i];

                    p.velocity += p.force * dt;
                    p.velocity = p.velocity * 0.999f;

                    // TODO: Avoid length?
                    const double speed = p.velocity.length();
                    if (speed > MAX_VELOCITY) {
                        p.velocity = (p.velocity / speed) * MAX_VELOCITY;
                    }
                    p.position += p.velocity * dt;
                    resolveBoundaries(p);
                }
            });
        }
        ThreadPool::instance().waitFinished();
    }

    static void resolveBoundaries(TParticle &p) {
        if constexpr (Dim == 2) {
            const Vec2f boxMin = {-5.0f, 0.0f};
            const Vec2f boxMax = {5.0f, 10.0f};

            constexpr float d = -0.3f;
            for (int i = 0; i < 2 ; ++i) {
                if (p.position[i] < boxMin[i]) {
                    p.position[i] = boxMin[i];
                    p.velocity[i] *= d;
                }

                if (p.position[i] > boxMax[i]) {
                    p.position[i] = boxMax[i];
                    p.velocity[i] *= d;
                }
            }
        } else if (Dim == 3) {
            const Vec3f boxMin = { -1.2f, 0.0f, -1.2f };
            const Vec3f boxMax = { 1.2f, 10.0f, 1.2f };

            constexpr float wallDamping = -0.5f;
            constexpr float floorDamping = -0.1f;

            if (p.position.x() < boxMin.x()) {
                p.position.x() = boxMin.x();
                p.velocity.x() *= wallDamping;
            } else if (p.position.x() > boxMax.x()) {
                p.position.x() = boxMax.x();
                p.velocity.x() *= wallDamping;
            }

            if (p.position.y() < boxMin.y()) {
                p.position.y() = boxMin.y();
                p.velocity.y() *= floorDamping;
            } else if (p.position.y() > boxMax.y()) {
                p.position.y() = boxMax.y();
                p.velocity.y() *= floorDamping;
            }

            if (p.position.z() < boxMin.z()) {
                p.position.z() = boxMin.z();
                p.velocity.z() *= wallDamping;
            } else if (p.position.z() > boxMax.z()) {
                p.position.z() = boxMax.z();
                p.velocity.z() *= wallDamping;
            }
        }
    }

    void getNeighborsIds(const TParticle& p, std::vector<uint32_t> &neighbors) const {
        const int ix = static_cast<int>(std::floor((p.position.x() + 10.0f) / h));
        const int iy = static_cast<int>(std::floor((p.position.y() + 10.0f) / h));

        if constexpr (Dim == 2) {
            hash.queryNeighbors_2D(ix, iy, neighbors);
        } else if (Dim == 3) {
            const int iz = static_cast<int>(std::floor((p.position.z() + 10.0f) / h));
            hash.queryNeighbors_3D(ix, iy, iz, neighbors);
        }
    }
};


#endif //FLUID_SIMULATION_CPU_SPHSOLVER_H