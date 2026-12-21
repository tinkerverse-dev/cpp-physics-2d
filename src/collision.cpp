#include "physics2d.hpp"

#include <algorithm>
#include <limits>

namespace phys {

RigidBody RigidBody::make_circle(Vec2 p, double r, double m, double rest) {
    RigidBody b;
    b.kind = ShapeKind::Circle;
    b.pos = p;
    double safe_r = std::max(0.0, r);
    b.radius = safe_r;
    b.mass = (m > 0.0) ? m : 0.0;
    b.inv_mass = (m > 0.0) ? (1.0 / m) : 0.0;
    double inertia = 0.5 * b.mass * safe_r * safe_r;
    b.inv_inertia = (inertia > 1e-12) ? (1.0 / inertia) : 0.0;
    b.restitution = rest;
    return b;
}

RigidBody RigidBody::make_obb(Vec2 p, Vec2 half_ext, double theta, double m, double rest) {
    RigidBody b;
    b.kind = ShapeKind::Obb;
    b.pos = p;
    Vec2 safe_ext{std::fabs(half_ext.x), std::fabs(half_ext.y)};
    b.half_extents = safe_ext;
    b.angle = theta;
    b.mass = (m > 0.0) ? m : 0.0;
    b.inv_mass = (m > 0.0) ? (1.0 / m) : 0.0;
    double w = 2.0 * safe_ext.x;
    double h = 2.0 * safe_ext.y;
    double inertia = (1.0 / 12.0) * b.mass * (w * w + h * h);
    b.inv_inertia = (inertia > 1e-12) ? (1.0 / inertia) : 0.0;
    b.restitution = rest;
    return b;
}

RigidBody RigidBody::make_static_obb(Vec2 p, Vec2 half_ext, double theta, double rest) {
    RigidBody b = make_obb(p, half_ext, theta, 0.0, rest);
    b.mass = 0.0;
    b.inv_mass = 0.0;
    b.inv_inertia = 0.0;
    return b;
}

std::array<Vec2, 4> RigidBody::obb_corners() const {
    double c = std::cos(angle);
    double s = std::sin(angle);
    auto rot = [c, s](double lx, double ly) -> Vec2 {
        return {lx * c - ly * s, lx * s + ly * c};
    };
    return {
        pos + rot(-half_extents.x, -half_extents.y),
        pos + rot(half_extents.x, -half_extents.y),
        pos + rot(half_extents.x, half_extents.y),
        pos + rot(-half_extents.x, half_extents.y),
    };
}

Aabb RigidBody::compute_aabb() const {
    if (kind == ShapeKind::Circle) {
        return {{pos.x - radius, pos.y - radius}, {pos.x + radius, pos.y + radius}};
    }
    auto pts = obb_corners();
    Vec2 mn = pts[0], mx = pts[0];
    for (const auto& p : pts) {
        mn.x = std::min(mn.x, p.x);
        mn.y = std::min(mn.y, p.y);
        mx.x = std::max(mx.x, p.x);
        mx.y = std::max(mx.y, p.y);
    }
    return {mn, mx};
}

namespace {

void project_poly(const std::array<Vec2, 4>& pts, const Vec2& axis, double& min_p, double& max_p) {
    min_p = max_p = pts[0].dot(axis);
    for (size_t i = 1U; i < 4U; i++) {
        double p = pts[i].dot(axis);
        min_p = std::min(min_p, p);
        max_p = std::max(max_p, p);
    }
}

bool sat_obb_obb(const RigidBody& a, const RigidBody& b, Contact& out) {
    auto ca = a.obb_corners();
    auto cb = b.obb_corners();
    std::array<Vec2, 4> axes = {
        Vec2{std::cos(a.angle), std::sin(a.angle)},
        Vec2{-std::sin(a.angle), std::cos(a.angle)},
        Vec2{std::cos(b.angle), std::sin(b.angle)},
        Vec2{-std::sin(b.angle), std::cos(b.angle)},
    };

    double best_overlap = std::numeric_limits<double>::max();
    Vec2 best_axis{1.0, 0.0};
    for (const auto& axis : axes) {
        double min_a, max_a, min_b, max_b;
        project_poly(ca, axis, min_a, max_a);
        project_poly(cb, axis, min_b, max_b);
        double overlap = std::min(max_a, max_b) - std::max(min_a, min_b);
        if (overlap <= 0.0) {
            return false;
        }
        if (overlap < best_overlap) {
            best_overlap = overlap;
            best_axis = axis;
        }
    }

    if ((b.pos - a.pos).dot(best_axis) < 0.0) {
        best_axis = -best_axis;
    }

    auto point_in_obb = [](const RigidBody& box, Vec2 pt) -> bool {
        double c = std::cos(-box.angle);
        double s = std::sin(-box.angle);
        Vec2 rel = pt - box.pos;
        Vec2 loc{rel.x * c - rel.y * s, rel.x * s + rel.y * c};
        return std::fabs(loc.x) <= box.half_extents.x + 1e-4 &&
               std::fabs(loc.y) <= box.half_extents.y + 1e-4;
    };

    double min_b = cb[0].dot(best_axis);
    Vec2 deep_b = cb[0];
    for (size_t i = 1U; i < 4U; i++) {
        double proj = cb[i].dot(best_axis);
        if (proj < min_b) {
            min_b = proj;
            deep_b = cb[i];
        }
    }
    double max_a = ca[0].dot(best_axis);
    Vec2 deep_a = ca[0];
    for (size_t i = 1U; i < 4U; i++) {
        double proj = ca[i].dot(best_axis);
        if (proj > max_a) {
            max_a = proj;
            deep_a = ca[i];
        }
    }

    Vec2 sum_pt{0.0, 0.0};
    int hits = 0;
    for (const auto& pt : cb) {
        if (std::fabs(pt.dot(best_axis) - min_b) <= 1e-3 && point_in_obb(a, pt)) {
            sum_pt = sum_pt + pt;
            hits++;
        }
    }
    for (const auto& pt : ca) {
        if (std::fabs(pt.dot(best_axis) - max_a) <= 1e-3 && point_in_obb(b, pt)) {
            sum_pt = sum_pt + pt;
            hits++;
        }
    }

    out.normal = best_axis;
    out.penetration = best_overlap;
    out.point = (hits > 0) ? (sum_pt / static_cast<double>(hits)) : (0.5 * (deep_a + deep_b));
    return true;
}

bool detect_circle_obb(const RigidBody& circ, const RigidBody& box, bool flip, Contact& out) {
    double c = std::cos(-box.angle);
    double s = std::sin(-box.angle);
    Vec2 rel = circ.pos - box.pos;
    Vec2 local{rel.x * c - rel.y * s, rel.x * s + rel.y * c};

    Vec2 clamped{
        std::clamp(local.x, -box.half_extents.x, box.half_extents.x),
        std::clamp(local.y, -box.half_extents.y, box.half_extents.y),
    };
    Vec2 diff = local - clamped;
    double d2 = diff.length_squared();
    if (d2 >= circ.radius * circ.radius) {
        return false;
    }

    Vec2 local_norm;
    Vec2 local_contact = clamped;
    double pen = 0.0;
    if (d2 > 1e-12) {
        double d = std::sqrt(d2);
        local_norm = diff / d;
        pen = circ.radius - d;
    } else {
        double dx = box.half_extents.x - std::fabs(local.x);
        double dy = box.half_extents.y - std::fabs(local.y);
        if (dx < dy) {
            double sign = (local.x >= 0.0) ? 1.0 : -1.0;
            local_norm = {sign, 0.0};
            local_contact = {sign * box.half_extents.x, local.y};
            pen = dx + circ.radius;
        } else {
            double sign = (local.y >= 0.0) ? 1.0 : -1.0;
            local_norm = {0.0, sign};
            local_contact = {local.x, sign * box.half_extents.y};
            pen = dy + circ.radius;
        }
    }

    double cw = std::cos(box.angle);
    double sw = std::sin(box.angle);
    Vec2 world_norm{local_norm.x * cw - local_norm.y * sw, local_norm.x * sw + local_norm.y * cw};
    Vec2 world_contact = box.pos + Vec2{local_contact.x * cw - local_contact.y * sw,
                                        local_contact.x * sw + local_contact.y * cw};

    out.normal = flip ? world_norm : -world_norm;
    out.penetration = pen;
    out.point = world_contact;
    return true;
}

}  // namespace

bool detect_collision(const RigidBody& a, const RigidBody& b, Contact& out) {
    if (a.kind == ShapeKind::Circle && b.kind == ShapeKind::Circle) {
        Vec2 d = b.pos - a.pos;
        double r = a.radius + b.radius;
        double d2 = d.length_squared();
        if (d2 >= r * r) {
            return false;
        }
        double dist = std::sqrt(d2);
        Vec2 norm = (dist > 1e-12) ? (d / dist) : Vec2{1.0, 0.0};
        out.normal = norm;
        out.penetration = r - dist;
        out.point = a.pos + norm * a.radius;
        return true;
    }
    if (a.kind == ShapeKind::Obb && b.kind == ShapeKind::Obb) {
        return sat_obb_obb(a, b, out);
    }
    if (a.kind == ShapeKind::Circle && b.kind == ShapeKind::Obb) {
        return detect_circle_obb(a, b, false, out);
    }
    return detect_circle_obb(b, a, true, out);
}

std::vector<std::pair<size_t, size_t>> broadphase_sweep_and_prune(const std::vector<RigidBody>& bodies) {
    struct Entry {
        size_t id;
        Aabb box;
    };
    std::vector<Entry> items;
    items.reserve(bodies.size());
    for (size_t i = 0U; i < bodies.size(); i++) {
        items.push_back({i, bodies[i].compute_aabb()});
    }
    std::sort(items.begin(), items.end(), [](const Entry& a, const Entry& b) {
        return a.box.min.x < b.box.min.x;
    });

    std::vector<std::pair<size_t, size_t>> pairs;
    for (size_t i = 0U; i < items.size(); i++) {
        for (size_t j = i + 1U; j < items.size(); j++) {
            if (items[j].box.min.x > items[i].box.max.x) {
                break;
            }
            if (items[i].box.overlaps(items[j].box)) {
                size_t id_a = items[i].id;
                size_t id_b = items[j].id;
                if (id_a > id_b) std::swap(id_a, id_b);
                pairs.emplace_back(id_a, id_b);
            }
        }
    }
    return pairs;
}

RayHit2D raycast_body(const RigidBody& b, Vec2 origin, Vec2 dir, double max_dist) {
    if (dir.length_squared() <= 1e-24 || max_dist < 0.0) {
        return {};
    }
    Vec2 d = dir.normalized();
    if (b.kind == ShapeKind::Circle) {
        if (b.radius <= 0.0) {
            return {};
        }
        Vec2 oc = origin - b.pos;
        double hb = oc.dot(d);
        double c = oc.length_squared() - b.radius * b.radius;
        double disc = hb * hb - c;
        if (disc < 0.0) {
            return {};
        }
        double sq = std::sqrt(disc);
        double t = -hb - sq;
        if (t < 0.0) {
            t = -hb + sq;
        }
        if (t < 0.0 || t > max_dist) {
            return {};
        }
        Vec2 pt = origin + d * t;
        return {true, t, pt, (pt - b.pos).normalized(), 0U};
    }

    double c = std::cos(-b.angle);
    double s = std::sin(-b.angle);
    Vec2 rel = origin - b.pos;
    Vec2 lo{rel.x * c - rel.y * s, rel.x * s + rel.y * c};
    Vec2 ld{d.x * c - d.y * s, d.x * s + d.y * c};

    double tmin = -std::numeric_limits<double>::infinity();
    double tmax = max_dist;
    Vec2 lnorm{0.0, 0.0};

    auto slab = [&](double o, double v, double ext, Vec2 axis) -> bool {
        if (std::fabs(v) < 1e-10) {
            return o >= -ext && o <= ext;
        }
        double t1 = (-ext - o) / v;
        double t2 = (ext - o) / v;
        Vec2 n = (v > 0.0) ? -axis : axis;
        if (t1 > t2) {
            std::swap(t1, t2);
        }
        if (t1 > tmin) {
            tmin = t1;
            lnorm = n;
        }
        tmax = std::min(tmax, t2);
        return tmin <= tmax;
    };

    if (!slab(lo.x, ld.x, b.half_extents.x, {1.0, 0.0}) ||
        !slab(lo.y, ld.y, b.half_extents.y, {0.0, 1.0})) {
        return {};
    }

    if (tmax < 0.0 || tmin > max_dist) {
        return {};
    }
    if (tmin < 0.0) {
        tmin = 0.0;
        lnorm = -ld;
    } else if (lnorm.length_squared() <= 1e-12) {
        lnorm = -ld;
    }

    double cw = std::cos(b.angle);
    double sw = std::sin(b.angle);
    Vec2 wnorm{lnorm.x * cw - lnorm.y * sw, lnorm.x * sw + lnorm.y * cw};
    return {true, tmin, origin + d * tmin, wnorm.normalized(), 0U};
}

}  // namespace phys
