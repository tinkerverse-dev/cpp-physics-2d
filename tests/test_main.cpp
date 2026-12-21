#include "physics2d.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

namespace {

int g_tests_run = 0;

void require(bool cond, const char* expr, int line) {
    if (!cond) {
        std::cerr << "FAIL at line " << line << ": " << expr << "\n";
        std::exit(1);
    }
}

#define CHECK(cond) require((cond), #cond, __LINE__)

void test_vec2_aabb_and_body_geometry() {
    phys::Vec2 a{3.0, 4.0};
    phys::Vec2 b{-4.0, 3.0};
    CHECK(std::fabs(a.length() - 5.0) < 1e-9);
    CHECK(std::fabs(a.dot(b)) < 1e-9);
    CHECK(std::fabs(a.cross(b) - 25.0) < 1e-9);

    phys::Vec2 z{0.0, 0.0};
    CHECK(std::fabs(z.normalized().length() - 1.0) < 1e-9);

    phys::Vec2 tang = phys::cross_sv(2.0, {1.0, 0.0});
    CHECK(std::fabs(tang.x) < 1e-9 && std::fabs(tang.y - 2.0) < 1e-9);

    phys::Aabb box1{{0.0, 0.0}, {2.0, 2.0}};
    phys::Aabb box2{{2.0, 1.0}, {4.0, 3.0}};
    phys::Aabb box3{{2.1, 1.0}, {4.0, 3.0}};
    CHECK(box1.overlaps(box2));
    CHECK(!box1.overlaps(box3));

    // 90-degree rotated OBB swaps its half extents in world AABB.
    constexpr double half_pi = 3.14159265358979323846 * 0.5;
    auto obb = phys::RigidBody::make_obb({1.0, 2.0}, {3.0, 1.0}, half_pi, 2.0);
    auto bb = obb.compute_aabb();
    CHECK(std::fabs(bb.min.x - 0.0) < 1e-6 && std::fabs(bb.max.x - 2.0) < 1e-6);
    CHECK(std::fabs(bb.min.y - (-1.0)) < 1e-6 && std::fabs(bb.max.y - 5.0) < 1e-6);

    auto floor = phys::RigidBody::make_static_obb({0.0, -1.0}, {10.0, 1.0});
    CHECK(floor.inv_mass == 0.0 && floor.inv_inertia == 0.0);
}

void test_circle_circle_collision_and_momentum() {
    auto c1 = phys::RigidBody::make_circle({0.0, 0.0}, 1.0, 2.0, 1.0);
    auto c2 = phys::RigidBody::make_circle({2.5, 0.0}, 1.0, 2.0, 1.0);
    phys::Contact contact;
    CHECK(!phys::detect_collision(c1, c2, contact));

    // Coincident centers must not produce NaN.
    auto same = phys::RigidBody::make_circle({0.0, 0.0}, 1.0, 2.0, 1.0);
    CHECK(phys::detect_collision(c1, same, contact));
    CHECK(std::isfinite(contact.normal.x) && std::isfinite(contact.penetration));
    CHECK(std::fabs(contact.penetration - 2.0) < 1e-9);

    // Elastic head-on collision conserves momentum and kinetic energy.
    phys::PhysicsWorld world;
    world.gravity = {0.0, 0.0};
    auto a = phys::RigidBody::make_circle({-1.5, 0.0}, 1.0, 2.0, 1.0);
    a.vel = {4.0, 0.0};
    auto b = phys::RigidBody::make_circle({0.4, 0.0}, 1.0, 2.0, 1.0);
    b.vel = {0.0, 0.0};

    world.add_body(a);
    world.add_body(b);
    double p_before = a.mass * a.vel.x + b.mass * b.vel.x;
    double ke_before = 0.5 * a.mass * a.vel.length_squared() + 0.5 * b.mass * b.vel.length_squared();
    world.step(1.0 / 60.0, 4);
    double p_after = world.bodies[0].mass * world.bodies[0].vel.x + world.bodies[1].mass * world.bodies[1].vel.x;
    double ke_after = 0.5 * world.bodies[0].mass * world.bodies[0].vel.length_squared() +
                      0.5 * world.bodies[1].mass * world.bodies[1].vel.length_squared();
    CHECK(std::fabs(p_before - p_after) < 1e-6);
    CHECK(std::fabs(ke_before - ke_after) < 1e-5);
    CHECK(world.bodies[1].vel.x > 3.5);
}

void test_circle_obb_collision_and_symmetry() {
    auto circ = phys::RigidBody::make_circle({0.0, 1.4}, 0.5, 1.0);
    auto box = phys::RigidBody::make_obb({0.0, 0.0}, {1.0, 1.0}, 0.0, 2.0);
    phys::Contact c_ab, c_ba;
    CHECK(phys::detect_collision(circ, box, c_ab));
    CHECK(phys::detect_collision(box, circ, c_ba));
    // Normals must point A -> B in both directions.
    CHECK(std::fabs(c_ab.normal.x + c_ba.normal.x) < 1e-9);
    CHECK(std::fabs(c_ab.normal.y + c_ba.normal.y) < 1e-9);
    CHECK(c_ab.normal.y < -0.99);
    CHECK(std::fabs(c_ab.penetration - 0.1) < 1e-9);
    CHECK(std::fabs(c_ab.penetration - c_ba.penetration) < 1e-9);

    // Circle center strictly inside OBB resolves with valid finite face contact.
    auto inner = phys::RigidBody::make_circle({0.2, 0.8}, 0.5, 1.0);
    phys::Contact inside_c;
    CHECK(phys::detect_collision(inner, box, inside_c));
    CHECK(std::isfinite(inside_c.normal.x) && std::isfinite(inside_c.normal.y));
    CHECK(inside_c.penetration > 0.5);
    CHECK(std::fabs(inside_c.point.y - 1.0) < 1e-6);

    // Negative half extents passed to make_obb are sanitized without std::clamp UB.
    auto neg_box = phys::RigidBody::make_obb({0.0, 0.0}, {-1.0, -1.0}, 0.0, 2.0);
    phys::Contact neg_c;
    CHECK(phys::detect_collision(inner, neg_box, neg_c));
    CHECK(neg_c.penetration > 0.5);
}

void test_obb_obb_sat_and_wide_static_floor_contact() {
    // Wide static floor vs small dynamic box: contact point must lie under the dynamic box, not at floor corners.
    auto wide_floor = phys::RigidBody::make_static_obb({0.0, -1.0}, {100.0, 1.0}, 0.0, 0.0);
    auto small_box = phys::RigidBody::make_obb({2.0, 0.45}, {0.5, 0.5}, 0.0, 1.0, 0.0);
    phys::Contact floor_c;
    CHECK(phys::detect_collision(wide_floor, small_box, floor_c));
    CHECK(std::fabs(floor_c.point.x - small_box.pos.x) <= small_box.half_extents.x + 1e-3);
    CHECK(floor_c.normal.y > 0.99);

    // Off-center rotated OBB-OBB impact induces angular velocity.
    phys::PhysicsWorld world;
    world.gravity = {0.0, 0.0};
    auto target = phys::RigidBody::make_obb({0.0, 0.0}, {1.2, 0.6}, 0.4, 4.0, 0.5);
    auto striker = phys::RigidBody::make_obb({0.9, 1.15}, {0.6, 0.6}, 0.25, 2.0, 0.5);
    striker.vel = {0.0, -3.0};
    world.add_body(target);
    world.add_body(striker);
    world.step(1.0 / 60.0, 8);
    CHECK(std::fabs(world.bodies[0].omega) > 1e-3 || std::fabs(world.bodies[1].omega) > 1e-3);

    // 3-box vertical stack settles in order above static floor without tunneling or NaN.
    phys::PhysicsWorld stack_w;
    stack_w.add_body(phys::RigidBody::make_static_obb({0.0, -1.0}, {20.0, 1.0}, 0.0, 0.0));
    size_t b1 = stack_w.add_body(phys::RigidBody::make_obb({0.0, 0.5}, {1.0, 0.5}, 0.0, 1.0, 0.0));
    size_t b2 = stack_w.add_body(phys::RigidBody::make_obb({0.0, 1.5}, {1.0, 0.5}, 0.0, 1.0, 0.0));
    size_t b3 = stack_w.add_body(phys::RigidBody::make_obb({0.0, 2.5}, {1.0, 0.5}, 0.0, 1.0, 0.0));
    for (int i = 0; i < 120; i++) stack_w.step(1.0 / 60.0, 10);
    CHECK(std::isfinite(stack_w.bodies[b3].pos.y));
    CHECK(stack_w.bodies[b1].pos.y > 0.3 && stack_w.bodies[b2].pos.y > stack_w.bodies[b1].pos.y + 0.8);
    CHECK(stack_w.bodies[b3].pos.y > stack_w.bodies[b2].pos.y + 0.8);
}

void test_static_static_zero_inv_mass_guard() {
    phys::PhysicsWorld world;
    world.add_body(phys::RigidBody::make_static_obb({0.0, 0.0}, {2.0, 1.0}, 0.0));
    world.add_body(phys::RigidBody::make_static_obb({0.5, 0.5}, {2.0, 1.0}, 0.2));
    for (int i = 0; i < 10; i++) {
        world.step(1.0 / 60.0, 8);
    }
    CHECK(world.bodies[0].pos.x == 0.0 && world.bodies[0].pos.y == 0.0);
    CHECK(world.bodies[1].pos.x == 0.5 && world.bodies[1].pos.y == 0.5);
    CHECK(world.bodies[0].vel.length_squared() == 0.0 && world.bodies[1].vel.length_squared() == 0.0);
}

void test_coulomb_friction_and_restitution_energy_bounds() {
    // Coulomb friction decelerates sliding box without reversing sign.
    phys::PhysicsWorld fric_world;
    fric_world.add_body(phys::RigidBody::make_static_obb({0.0, -1.0}, {50.0, 1.0}, 0.0, 0.0));
    auto slider = phys::RigidBody::make_obb({0.0, 0.49}, {0.5, 0.5}, 0.0, 1.0, 0.0);
    slider.vel = {5.0, 0.0};
    fric_world.add_body(slider);
    for (int i = 0; i < 40; i++) {
        fric_world.step(1.0 / 60.0);
    }
    CHECK(fric_world.bodies[1].vel.x < 4.5 && fric_world.bodies[1].vel.x >= -0.05);

    // Inelastic bounce (e=0.6) strictly dissipates kinetic energy.
    phys::PhysicsWorld bounce_world;
    bounce_world.gravity = {0.0, 0.0};
    bounce_world.add_body(phys::RigidBody::make_static_obb({0.0, -1.0}, {20.0, 1.0}, 0.0, 0.6));
    auto ball = phys::RigidBody::make_circle({0.0, 0.95}, 1.0, 1.0, 0.6);
    ball.vel = {0.0, -5.0};
    bounce_world.add_body(ball);
    double ke0 = 0.5 * ball.vel.length_squared();
    bounce_world.step(1.0 / 60.0, 8);
    double ke1 = 0.5 * bounce_world.bodies[1].vel.length_squared();
    CHECK(bounce_world.bodies[1].vel.y > 0.0);
    CHECK(ke1 < ke0 && std::fabs(bounce_world.bodies[1].vel.y - 3.0) < 1e-6);
}

void test_angular_impulse_and_damping() {
    phys::PhysicsWorld world;
    world.gravity = {0.0, 0.0};
    auto spinner = phys::RigidBody::make_obb({0.0, 0.0}, {1.0, 0.5}, 0.0, 2.0);
    spinner.vel = {6.0, 0.0};
    spinner.omega = 4.0;
    spinner.linear_damping = 2.0;
    spinner.angular_damping = 3.0;
    world.add_body(spinner);

    // Non-positive dt must be a no-op.
    world.step(0.0);
    world.step(-0.1);
    CHECK(world.bodies[0].vel.x == 6.0 && world.bodies[0].omega == 4.0);

    double prev_vx = world.bodies[0].vel.x;
    double prev_w = world.bodies[0].omega;
    for (int i = 0; i < 30; i++) {
        world.step(1.0 / 60.0);
        CHECK(world.bodies[0].vel.x >= 0.0 && world.bodies[0].vel.x < prev_vx);
        CHECK(world.bodies[0].omega >= 0.0 && world.bodies[0].omega < prev_w);
        prev_vx = world.bodies[0].vel.x;
        prev_w = world.bodies[0].omega;
    }
    CHECK(world.bodies[0].angle > 0.0);
}

void test_broadphase_sweep_and_prune_matches_bruteforce() {
    std::vector<phys::RigidBody> bodies;
    for (int i = 0; i < 24; i++) {
        double x = static_cast<double>((i * 7) % 13) - 6.0;
        double y = static_cast<double>((i * 5) % 9) - 4.0;
        if (i % 2 == 0) {
            bodies.push_back(phys::RigidBody::make_circle({x, y}, 0.85, 1.0));
        } else {
            bodies.push_back(phys::RigidBody::make_obb({x, y}, {0.9, 0.55}, 0.3 * i, 1.0));
        }
    }

    auto sap = phys::broadphase_sweep_and_prune(bodies);
    std::sort(sap.begin(), sap.end());

    std::vector<std::pair<size_t, size_t>> brute;
    for (size_t i = 0U; i < bodies.size(); i++) {
        auto bi = bodies[i].compute_aabb();
        for (size_t j = i + 1U; j < bodies.size(); j++) {
            if (bi.overlaps(bodies[j].compute_aabb())) {
                brute.emplace_back(i, j);
            }
        }
    }
    CHECK(sap == brute);
    CHECK(!sap.empty());
}

void test_raycast_2d_edge_cases() {
    phys::PhysicsWorld world;
    size_t c_idx = world.add_body(phys::RigidBody::make_circle({4.0, 0.0}, 1.0, 1.0));
    size_t b_idx = world.add_body(phys::RigidBody::make_obb({10.0, 5.0}, {2.0, 1.0}, 0.78539816, 1.0));

    // Hits circle at t=3.0 with normal (-1, 0).
    auto h1 = world.raycast({0.0, 0.0}, {1.0, 0.0}, 20.0);
    CHECK(h1.hit && h1.body_idx == c_idx);
    CHECK(std::fabs(h1.t - 3.0) < 1e-6);
    CHECK(std::fabs(h1.normal.x - (-1.0)) < 1e-6);

    // Hits rotated OBB.
    auto h2 = world.raycast({5.0, 5.0}, {1.0, 0.0}, 20.0);
    CHECK(h2.hit && h2.body_idx == b_idx);
    CHECK(h2.t > 2.5 && h2.t < 5.0);
    CHECK(std::fabs(h2.normal.length() - 1.0) < 1e-6);

    // Ray origin inside rotated OBB returns finite normal opposing ray at t == 0.
    auto h_in = phys::raycast_body(world.bodies[b_idx], {10.0, 5.0}, {1.0, 0.0}, 10.0);
    CHECK(h_in.hit && std::fabs(h_in.t) < 1e-9);
    CHECK(std::fabs(h_in.normal.x - (-1.0)) < 1e-6);

    // Ray starting right on an OBB face with diagonal direction returns exact face normal (-1, 0).
    auto aa_box = phys::RigidBody::make_obb({0.0, 0.0}, {1.0, 1.0}, 0.0, 1.0);
    auto h_face = phys::raycast_body(aa_box, {-1.0, 0.0}, {1.0, 1.0}, 10.0);
    CHECK(h_face.hit && std::fabs(h_face.t) < 1e-9);
    CHECK(std::fabs(h_face.normal.x - (-1.0)) < 1e-6 && std::fabs(h_face.normal.y) < 1e-6);

    // Infinite max_dist raycast works without best.t overflow/tie issues.
    auto h_inf = world.raycast({0.0, 0.0}, {1.0, 0.0}, std::numeric_limits<double>::infinity());
    CHECK(h_inf.hit && h_inf.body_idx == c_idx && std::fabs(h_inf.t - 3.0) < 1e-6);

    // Max distance cutoff, miss, zero-dir, negative max_dist.
    CHECK(!world.raycast({0.0, 0.0}, {1.0, 0.0}, 2.5).hit);
    CHECK(!world.raycast({0.0, 20.0}, {1.0, 0.0}, 50.0).hit);
    CHECK(!world.raycast({0.0, 0.0}, {0.0, 0.0}, 50.0).hit);
    CHECK(!world.raycast({0.0, 0.0}, {1.0, 0.0}, -1.0).hit);
}

#define RUN_TEST(fn)                                       \
    do {                                                   \
        fn();                                              \
        g_tests_run++;                                     \
        std::cout << "  [PASS] " << #fn << "\n";           \
    } while (false)

}  // namespace

int main() {
    RUN_TEST(test_vec2_aabb_and_body_geometry);
    RUN_TEST(test_circle_circle_collision_and_momentum);
    RUN_TEST(test_circle_obb_collision_and_symmetry);
    RUN_TEST(test_obb_obb_sat_and_wide_static_floor_contact);
    RUN_TEST(test_static_static_zero_inv_mass_guard);
    RUN_TEST(test_coulomb_friction_and_restitution_energy_bounds);
    RUN_TEST(test_angular_impulse_and_damping);
    RUN_TEST(test_broadphase_sweep_and_prune_matches_bruteforce);
    RUN_TEST(test_raycast_2d_edge_cases);
    std::cout << "cpp-physics-2d: " << g_tests_run << "/" << g_tests_run << " tests passed\n";
    return 0;
}
