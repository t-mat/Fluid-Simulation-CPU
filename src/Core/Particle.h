#ifndef FLUID_SIMULATION_CPU_PARTICLE_H
#define FLUID_SIMULATION_CPU_PARTICLE_H

#include "../Math/Vec.h"

struct Particle_3D {

    Point3 position;
    Vec3f velocity;
    Vec3f force;

    float density;
    float pressure;
    float mass;

    Particle_3D(const Point3 &position, const float mass = 1.0f)
        : position(position), velocity(0, 0, 0), force(0, 0, 0),
          density(0.0f), pressure(0.0f), mass(mass)
    {}
};

struct Particle_2D {

    Point2 position;
    Vec2f velocity;
    Vec2f force;

    float density;
    float pressure;
    float mass;

    Particle_2D(const Point2 &position, const float mass = 1.0f)
        : position(position), velocity(0, 0), force(0, 0),
          density(0.0f), pressure(0.0f), mass(mass)
    {}
};



#endif //FLUID_SIMULATION_CPU_PARTICLE_H