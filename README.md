# C++ Multi-Threaded SPH Fluid Simulation Based on the 2003 Article 🌊
Original article link: [Müller et al. (2003)](https://www.researchgate.net/publication/231514052_Particle-Based_Fluid_Simulation_for_Interactive_Applications)

A high-performance, multi-threaded 2D and 3D fluid simulation engine built entirely from scratch in modern C++. This project implements the Smoothed-Particle Hydrodynamics (SPH) method, focusing on extreme CPU performance, zero-allocation critical paths, and mathematical stability.

<p align="center">
  <img src="output2D.gif" width="45%" alt="2D Fluid Splash" />
  <img src="output3D.gif" width="45%" alt="3D Fluid Dam Break" />
</p>

## 🚀 Engineering Highlights

As a developer focused on low-level system performance, I designed this engine to overcome traditional physics simulation bottlenecks:

* **Zero Heap Allocations in Critical Path:** The physics update loop runs with absolutely zero runtime memory allocations. Implemented a `ThreadContext` architecture with pre-allocated memory pools (`std::vector` capacity reservations) for each thread, eliminating heap fragmentation and cache-miss overheads.
* **Adaptive Time-Stepping (CFL):** Fixed time-steps cause physics explosions in rigid fluids. Implemented dynamic time-step ($\Delta t$) calculation based on the Courant-Friedrichs-Lewy (CFL) condition, analyzing $v_{max}$ per frame to ensure mathematical stability without sacrificing performance.
* **Spatial Hashing (Linear $O(n)$ Scaling):** Replaced the naive $O(n^2)$ neighbor search with a 3D prime-number spatial hash table. By partitioning space into a grid, the per-particle neighbor lookup is reduced to $O(1)$ average time, ensuring that the force computation pass scales linearly ($O(n)$) with the particle count.
* **Multi-Threading Execution:** Built a custom Thread Pool to parallelize the simulation workload. Physics chunks are distributed evenly across all available hardware cores (`std::thread::hardware_concurrency()`) for maximum CPU utilization.
* **Performance Math Optimization:** Eliminated costly square root operations (`std::sqrt`) within inner loops by comparing squared magnitudes (`lengthSquared()`), utilizing compile-time assertions (`static_assert`) for template safety, and optimizing kernel derivations.

## 🛠️ Technical Specs
* **Language:** C++20
* **Equation of State:** Weakly Compressible SPH (WCSPH) based on Müller et al. (2003).
* **Integration:** Semi-implicit Euler integration.
* **Rendering:** Custom TGA image writer (No external graphics libraries used).

## 🏃‍♂️ Getting Started

### Prerequisites
* A C++ compiler supporting C++20.
* CMake (Version 3.10 or higher).

### Build Instructions
```bash
git clone [https://github.com/meitarBass/Fluid-Simulation-CPU](https://github.com/meitarBass/Fluid-Simulation-CPU)
cd Fluid-Simulation-CPU
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
./FluidSim