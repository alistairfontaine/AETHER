# AETHER — Development Roadmap

## Phase 1: Cache-Aligned Particle Arena & 3D Vector Math [COMPLETED]
- [x] Project directory architecture (`include/`, `src/`, `tests/`, `bin/`, `output/`, `docs/`)
- [x] Strict C++20 `Makefile` (`-O3 -march=native -Wall -Wextra -Wpedantic`)
- [x] Zero-overhead `Vec3` & Axis-Aligned Bounding Cube (`Cube3D`) octant geometry (`include/math3d.hpp`)
- [x] Cache-aligned (`alignas(64)`) Structure-of-Arrays (SoA) `ParticleArena` & colliding spiral galaxy generator (`include/particle.hpp`)

## Phase 2: Arena-Allocated Barnes-Hut 3D Octree [COMPLETED]
- [x] Flat pre-allocated `OctNode` memory pool (zero `new`/`delete` per tick)
- [x] Recursive 8-octant spatial subdivision & bottom-up center-of-mass aggregation
- [x] Multipole Acceptance Criterion ($\theta$) force traversal with Plummer softening ($\epsilon$)

## Phase 3: Symplectic Integration & Conservation Telemetry [COMPLETED]
- [x] Velocity Verlet (Leapfrog) symplectic integrator (`include/integrator.hpp`, `src/integrator.cpp`)
- [x] Real-time kinetic energy ($K$), gravitational potential energy ($U$), and relative drift ($\Delta E / E_0$) diagnostics

## Phase 4: Dual Visualizer, Binary Persistence & Verification Suite [COMPLETED]
- [x] Live ANSI density starfield projection in Konsole (`include/renderer.hpp`, `src/renderer.cpp`)
- [x] Zero-dependency high-contrast `.ppm` deep-space snapshot exporter & custom `.aether` binary serialization
- [x] Automated verification suite (`tests/test_physics.cpp`) & operator documentation (`README.md`, `docs/`)

## Phase 5: V2 Multi-Preset Cosmology, 3D Camera Tilt & Checkpoint Resumption [COMPLETED]
- [x] Cosmic initial-condition presets (`--preset collision`, `bigbang`, `cluster`)
- [x] 3D camera yaw/pitch projection (`--yaw`, `--pitch`) for inclined galactic disk visualization
- [x] Checkpoint continuation (`--load <file.aether>`) to resume long-running simulations

