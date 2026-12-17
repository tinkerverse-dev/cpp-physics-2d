#include "physics2d.hpp"

#include <cassert>
#include <cmath>
#include <iostream>

static void test_elastic_circle_momentum() {
    phys::PhysicsWorld world;
    world.gravity = {0.0, 0.0};
    auto a = phys::RigidBody::make_circle({-1.5, 0.0}, 1.0, 2.0, 1.0);
    a.vel = {4.0, 0.0};
    auto b = phys::RigidBody::make_circle({0.4, 0.0}, 1.0, 2.0, 1.0);
    b.vel = {0.0, 0.0};

    world.add_body(a);
    world.add_body(b);
    double p_before = a.mass * a.vel.x + b.mass * b.vel.x;
    world.step(1.0 / 60.0, 4);
    double p_after = world.bodies[0].mass * world.bodies[0].vel.x + world.bodies[1].mass * world.bodies[1].vel.x;
    assert(std::fabs(p_before - p_after) < 1e-6);
    assert(world.bodies[1].vel.x > 2.0);
}

static void test_rotated_obb_sat_induces_angular_rotation() {
    phys::PhysicsWorld world;
    world.gravity = {0.0, 0.0};
    auto target = phys::RigidBody::make_obb({0.0, 0.0}, {1.2, 0.6}, 0.4, 4.0, 0.5);
    auto striker = phys::RigidBody::make_obb({0.9, 1.15}, {0.6, 0.6}, 0.25, 2.0, 0.5);
    striker.vel = {0.0, -3.0};

    world.add_body(target);
    world.add_body(striker);
    world.step(1.0 / 60.0, 8);
    assert(std::fabs(world.bodies[0].omega) > 1e-3 || std::fabs(world.bodies[1].omega) > 1e-3);
}

static void test_coulomb_friction_broadphase_and_raycast() {
    phys::PhysicsWorld world;
    world.add_body(phys::RigidBody::make_static_obb({0.0, -1.0}, {50.0, 1.0}, 0.0, 0.0));
    auto slider = phys::RigidBody::make_obb({0.0, 0.49}, {0.5, 0.5}, 0.0, 1.0, 0.0);
    slider.vel = {5.0, 0.0};
    world.add_body(slider);

    for (int i = 0; i < 40; i++) {
        world.step(1.0 / 60.0);
    }
    assert(world.bodies[1].vel.x < 4.5 && world.bodies[1].vel.x >= -0.05);

    auto rotated = phys::RigidBody::make_obb({10.0, 5.0}, {2.0, 1.0}, 0.78539816, 1.0);
    size_t idx = world.add_body(rotated);
    auto hit = world.raycast({5.0, 5.0}, {1.0, 0.0}, 20.0);
    assert(hit.hit && hit.body_idx == idx);
    assert(hit.t > 2.5 && hit.t < 5.0);
}

int main() {
    test_elastic_circle_momentum();
    test_rotated_obb_sat_induces_angular_rotation();
    test_coulomb_friction_broadphase_and_raycast();
    std::cout << "cpp-physics-2d: 3/3 suites passed\n";
    return 0;
}
