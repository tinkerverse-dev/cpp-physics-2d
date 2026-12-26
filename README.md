# cpp-physics-2d

[![CI](https://github.com/tinkerverse-dev/cpp-physics-2d/actions/workflows/ci.yml/badge.svg)](https://github.com/tinkerverse-dev/cpp-physics-2d/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

A deterministic 2D rigid-body physics engine written in C++20 using only the C++ standard library. It simulates circles and rotated oriented bounding boxes (`OBB`) using Separating Axis Theorem (`SAT`) narrow-phase contact generation, sequential linear and angular impulse resolution with Coulomb friction, linear/angular damping, X-axis sweep-and-prune broadphase, and 2D raycasting.

## Architecture

```text
  PhysicsWorld::step(dt, velocity_iters)
           |
           v
  [1] Integrate gravity + linear/angular damping (inv_mass > 0)
           |
           v
  [2] Broadphase: X-axis Sweep-and-Prune on world AABBs
           |
           v
  [3] Narrowphase: Circle-Circle / Circle-OBB / OBB-OBB SAT
      (filters static-static pairs, selects penetrating manifold vertices)
           |
           v
  [4] Sequential Impulse Solver (velocity_iters passes)
      - Normal restitution impulse + angular torque (ra x j*n)
      - Tangent Coulomb static/dynamic friction impulse
           |
           v
  [5] Semi-implicit Euler position & angle integration
           |
           v
  [6] Baumgarte-style positional slop correction (penetration > 0.01)
```

## Module Layout

- `include/physics2d.hpp`: `Vec2`, `Aabb`, `RigidBody`, `Contact`, `RayHit2D`, and `PhysicsWorld` declarations
- `src/collision.cpp`: shape builders, `OBB` corner/AABB transforms, `SAT` OBB-OBB & Circle-OBB manifolds, sweep-and-prune broadphase, and 2D raycasting
- `src/world.cpp`: `PhysicsWorld::step` solver loop, damping, Coulomb friction, positional correction, and scene raycast
- `src/main.cpp`: headless 60 Hz falling-box demo binary
- `tests/test_main.cpp`: 9 unit tests covering geometry, momentum/energy bounds, wide-floor SAT manifolds, static guards, damping, broadphase parity, and raycast edge cases

## Build, Run, and Test

```sh
make all
./build/physics_2d
make test
make sanitize
```

Sample output:

```text
After 1s: box y=0.485994 angle=0.000381729
```

## Design Trade-offs

- **Headless numeric simulation without GUI dependencies**: keeping the engine pure C++20 STL lets every collision manifold and solver invariant run directly under ASan/UBSan in CI without SDL or OpenGL.
- **Single-point contact manifold**: averaging penetrating SAT vertices into a single contact point handles rotated boxes on wide static floors cleanly, while keeping the impulse solver compact; full two-point Sutherland-Hodgman clipping would improve tall box-stack stability.
- **Positional slop correction**: resolving 40% of overlap beyond `0.01` slop prevents jitter without introducing warm-started Baumgarte bias velocity.

## License

MIT
