#include "physics2d.hpp"

#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc == 2) {
        std::string arg = argv[1];
        if (arg == "-h" || arg == "--help") {
            std::cout << "Usage: physics_2d\n";
            return 0;
        }
        std::cerr << "Unknown option: " << arg << "\n";
        return 1;
    } else if (argc > 2) {
        std::cerr << "Usage: physics_2d\n";
        return 1;
    }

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
