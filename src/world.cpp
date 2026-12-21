#include "physics2d.hpp"

#include <algorithm>

namespace phys {

size_t PhysicsWorld::add_body(const RigidBody& b) {
    bodies.push_back(b);
    return bodies.size() - 1U;
}

void PhysicsWorld::step(double dt, int velocity_iters) {
    if (dt <= 0.0) {
        return;
    }
    velocity_iters = std::max(1, velocity_iters);

    for (auto& b : bodies) {
        if (b.inv_mass > 0.0) {
            b.vel = b.vel + gravity * dt;
            double lin_mul = std::clamp(1.0 - b.linear_damping * dt, 0.0, 1.0);
            double ang_mul = std::clamp(1.0 - b.angular_damping * dt, 0.0, 1.0);
            b.vel = b.vel * lin_mul;
            b.omega *= ang_mul;
        }
    }

    auto pairs = broadphase_sweep_and_prune(bodies);
    std::vector<Contact> contacts;
    for (auto [ia, ib] : pairs) {
        if (bodies[ia].inv_mass == 0.0 && bodies[ib].inv_mass == 0.0) {
            continue;
        }
        Contact c;
        if (detect_collision(bodies[ia], bodies[ib], c)) {
            c.a = ia;
            c.b = ib;
            contacts.push_back(c);
        }
    }

    for (int iter = 0; iter < velocity_iters; iter++) {
        for (const auto& c : contacts) {
            RigidBody& a = bodies[c.a];
            RigidBody& b = bodies[c.b];
            Vec2 ra = c.point - a.pos;
            Vec2 rb = c.point - b.pos;

            Vec2 va = a.vel + cross_sv(a.omega, ra);
            Vec2 vb = b.vel + cross_sv(b.omega, rb);
            Vec2 rv = vb - va;

            double vel_along_n = rv.dot(c.normal);
            if (vel_along_n > 0.0) {
                continue;
            }

            double e = std::min(a.restitution, b.restitution);
            double ra_cn = ra.cross(c.normal);
            double rb_cn = rb.cross(c.normal);
            double denom = a.inv_mass + b.inv_mass + (ra_cn * ra_cn) * a.inv_inertia + (rb_cn * rb_cn) * b.inv_inertia;
            if (denom <= 1e-12) {
                continue;
            }

            double j = -(1.0 + e) * vel_along_n / denom;
            Vec2 impulse = j * c.normal;
            a.vel = a.vel - a.inv_mass * impulse;
            a.omega -= a.inv_inertia * ra.cross(impulse);
            b.vel = b.vel + b.inv_mass * impulse;
            b.omega += b.inv_inertia * rb.cross(impulse);

            // Recompute relative velocity for Coulomb friction along tangent.
            va = a.vel + cross_sv(a.omega, ra);
            vb = b.vel + cross_sv(b.omega, rb);
            rv = vb - va;
            Vec2 tangent = rv - rv.dot(c.normal) * c.normal;
            double tlen = tangent.length();
            if (tlen > 1e-9) {
                tangent = tangent / tlen;
                double ra_ct = ra.cross(tangent);
                double rb_ct = rb.cross(tangent);
                double t_denom = a.inv_mass + b.inv_mass + (ra_ct * ra_ct) * a.inv_inertia + (rb_ct * rb_ct) * b.inv_inertia;
                if (t_denom > 1e-12) {
                    double jt = -rv.dot(tangent) / t_denom;
                    double mu_s = 0.5 * (a.static_friction + b.static_friction);
                    double mu_d = 0.5 * (a.dynamic_friction + b.dynamic_friction);
                    Vec2 fric = (std::fabs(jt) < j * mu_s) ? (jt * tangent) : (-j * mu_d * tangent);
                    a.vel = a.vel - a.inv_mass * fric;
                    a.omega -= a.inv_inertia * ra.cross(fric);
                    b.vel = b.vel + b.inv_mass * fric;
                    b.omega += b.inv_inertia * rb.cross(fric);
                }
            }
        }
    }

    for (auto& b : bodies) {
        if (b.inv_mass > 0.0) {
            b.pos = b.pos + b.vel * dt;
            b.angle += b.omega * dt;
        }
    }

    for (const auto& c : contacts) {
        RigidBody& a = bodies[c.a];
        RigidBody& b = bodies[c.b];
        double inv_sum = a.inv_mass + b.inv_mass;
        if (inv_sum <= 1e-12) {
            continue;
        }
        double corr_mag = std::max(c.penetration - 0.01, 0.0) / inv_sum * 0.4;
        Vec2 corr = corr_mag * c.normal;
        a.pos = a.pos - a.inv_mass * corr;
        b.pos = b.pos + b.inv_mass * corr;
    }
}

RayHit2D PhysicsWorld::raycast(Vec2 origin, Vec2 dir, double max_dist) const {
    RayHit2D best;
    best.t = max_dist + 1.0;
    for (size_t i = 0U; i < bodies.size(); i++) {
        RayHit2D h = raycast_body(bodies[i], origin, dir, max_dist);
        if (h.hit && h.t < best.t) {
            best = h;
            best.body_idx = i;
        }
    }
    return best;
}

}  // namespace phys
