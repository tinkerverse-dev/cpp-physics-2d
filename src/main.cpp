#include "physics2d.hpp"

#include <iostream>

int main() {
    phys::PhysicsWorld world;
    world.add_body(phys::RigidBody::make_static_obb({0.0, -1.0}, {20.0, 1.0}, 0.0));
    size_t box = world.add_body(phys::RigidBody::make_obb({0.0, 3.0}, {1.0, 0.5}, 0.35, 2.0, 0.3));
    for (int step = 0; step < 60; step++) {
        world.step(1.0 / 60.0);
    }
    std::cout << "After 1s: box y=" << world.bodies[box].pos.y
              << " angle=" << world.bodies[box].angle << "\n";
    return 0;
}
