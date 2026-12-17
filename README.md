# cpp-physics-2d

A deterministic 2D rigid-body physics engine in pure C++20 STL. It implements circles and oriented bounding boxes (`OBB`) with Separating Axis Theorem (`SAT`) narrow-phase collision detection, angular velocity and torque impulses, Coulomb friction, restitution, AABB sweep-and-prune broadphase, and 2D raycasting.

## Features

- Primitives: `Vec2`, `Aabb`, `Circle`, and rotated `Obb` boxes with angular inertia
- Narrow-phase `SAT` solver for Circle-Circle, Circle-OBB, and rotated OBB-OBB contacts
- Sequential impulse solver with linear + angular velocity response and Coulomb friction
- Sweep-and-prune broadphase on sorted AABB X-intervals
- 2D ray intersection against circles and rotated oriented boxes

## Build and Test

```sh
make all
./build/physics_2d
make test
make sanitize
```

## License

MIT
