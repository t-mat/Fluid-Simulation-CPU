#include <iostream>
#include "src/Utils/Render.h"

int main() {
    std::cout << "Initializing SPH Solver..." << std::endl;

    constexpr float hVal = 0.12f;

    int framenumber = 0;
    constexpr int width = 800;
    constexpr int height = 800;
    TGAImage image(width, height, TGAImage::RGB);

    std::vector potential(width * height, 0.0f);
    std::vector pixelZ(width * height, -1000.0f);
    std::vector<uint32_t> particleIndices(width * height, 0);

    /// Init 3D parameters based on experiments done.
    SPHSolver<3> solver3D(hVal, 0.125f, 800.0f, 350.0f, 25.0f, Vec3f(0.0f, -9.8f, 0.0f));
    solver3D.init(48, 75, 12, 0.055f); // 24x50x24 = 28,800

    /// Init 2D parameters based on experiments done.
    // SPHSolver<2> solver2D(hVal, 0.125f, 37.0f, 12.0f, 1.72f, Vec2f(0.0f, -9.8f));
    // solver2D.init(60, 100, 0, 0.055f); // x, y, z=0, spacing

    // RenderContext<2> context = {solver2D, image, potential, pixelZ, framenumber, particleIndices};
    RenderContext<3> context = {solver3D, image, potential, pixelZ, framenumber, particleIndices};

    constexpr int numFrames = 270;
    constexpr float frameTime = 1.0f / 60.0f;

    for (int frame = 0; frame < numFrames; frame++) {
        float currentTime = 0.0f;

        auto physStart = std::chrono::high_resolution_clock::now();

        while (currentTime < frameTime) {
            constexpr float
                MAX_DT = 0.005f,
                MIN_DT = 0.0001f,
                CFL_FACTOR = 0.4f;

            float maxVelocitySquared = 0.000001f;
            for (const auto &p: solver3D.getParticles()) {
                const float particleVelocitySquared = p.velocity.lengthSquared();
                if (maxVelocitySquared < particleVelocitySquared) {
                    maxVelocitySquared = particleVelocitySquared;
                }
            }
            const float maxVelocityLength = std::sqrt(maxVelocitySquared);

            /// CFL Condition
            float physicsDT = CFL_FACTOR * hVal / maxVelocityLength;
            physicsDT = std::clamp(physicsDT, MIN_DT, MAX_DT);
            physicsDT = std::min(physicsDT, frameTime - currentTime);

            solver3D.update(physicsDT);
            currentTime += physicsDT;
        }

        auto physEnd = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double, std::milli> framePhysTime = physEnd - physStart;

        if (frame % 10 == 0) {
            std::cout << "Frame " << frame << " physics calculated in " << framePhysTime.count() << " ms" << std::endl;
        }

        // renderFrame2D(context);
        renderFrame(context);
    }

    std::cout << "Simulation finished successfully!" << std::endl;
    return 0;
}