cmake_minimum_required(VERSION 4.1)
project(Fluid_Simulation_CPU)

set(CMAKE_CXX_STANDARD 20)

add_executable(Fluid_Simulation_CPU
        main.cpp
        src/Core/Particle.h
        src/Physics/SPHSolver.h
        src/Core/SpatialHash.cpp
        src/IO/tgaimage.cpp
        src/Utils/ThreadPool.cpp
        src/Utils/Render.h
)