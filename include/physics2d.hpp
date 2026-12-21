#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace phys {

struct Vec2 {
    double x{0.0};
    double y{0.0};

    constexpr Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    constexpr Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    constexpr Vec2 operator-() const { return {-x, -y}; }
    constexpr Vec2 operator*(double s) const { return {x * s, y * s}; }
    constexpr Vec2 operator/(double s) const { return {x / s, y / s}; }

    double dot(const Vec2& o) const { return x * o.x + y * o.y; }
    double cross(const Vec2& o) const { return x * o.y - y * o.x; }
    double length_squared() const { return dot(*this); }
    double length() const { return std::sqrt(length_squared()); }
    Vec2 normalized() const {
        double l = length();
        return (l > 1e-12) ? Vec2{x / l, y / l} : Vec2{1.0, 0.0};
    }
};

inline Vec2 operator*(double s, const Vec2& v) { return v * s; }
inline Vec2 cross_sv(double s, const Vec2& v) { return {-s * v.y, s * v.x}; }

struct Aabb {
    Vec2 min;
    Vec2 max;
    bool overlaps(const Aabb& o) const {
        return !(max.x < o.min.x || min.x > o.max.x || max.y < o.min.y || min.y > o.max.y);
    }
};

enum class ShapeKind {
    Circle,
    Obb
};

struct RigidBody {
    ShapeKind kind{ShapeKind::Circle};
    Vec2 pos{};
    Vec2 vel{};
    double angle{0.0};
    double omega{0.0};
    double radius{1.0};
    Vec2 half_extents{1.0, 1.0};
    double mass{1.0};
    double inv_mass{1.0};
    double inv_inertia{1.0};
    double restitution{0.5};
    double static_friction{0.5};
    double dynamic_friction{0.35};
    double linear_damping{0.0};
    double angular_damping{0.0};

    static RigidBody make_circle(Vec2 p, double r, double m, double rest = 0.5);
    static RigidBody make_obb(Vec2 p, Vec2 half_ext, double theta, double m, double rest = 0.3);
    static RigidBody make_static_obb(Vec2 p, Vec2 half_ext, double theta = 0.0, double rest = 0.2);

    std::array<Vec2, 4> obb_corners() const;
    Aabb compute_aabb() const;
};

struct Contact {
    size_t a{0};
    size_t b{0};
    Vec2 normal{0.0, 1.0};
    double penetration{0.0};
    Vec2 point{};
};

struct RayHit2D {
    bool hit{false};
    double t{0.0};
    Vec2 point{};
    Vec2 normal{};
    size_t body_idx{0};
};

bool detect_collision(const RigidBody& a, const RigidBody& b, Contact& out);
std::vector<std::pair<size_t, size_t>> broadphase_sweep_and_prune(const std::vector<RigidBody>& bodies);
RayHit2D raycast_body(const RigidBody& b, Vec2 origin, Vec2 dir, double max_dist);

class PhysicsWorld {
public:
    Vec2 gravity{0.0, -9.81};
    std::vector<RigidBody> bodies;

    size_t add_body(const RigidBody& b);
    void step(double dt, int velocity_iters = 8);
    RayHit2D raycast(Vec2 origin, Vec2 dir, double max_dist) const;
};

}  // namespace phys
