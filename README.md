# AETHER — Zero-Dependency C++20 Barnes-Hut Cosmological Simulator

**AETHER** is a bare-metal, zero-dependency C++20 $N$-body universe and galaxy collision simulator built on an arena-allocated **3D Barnes-Hut Octree** ($O(N \log N)$) and a symplectic **Velocity Verlet** integrator. Designed for high-throughput CPU execution without GPU or external library dependencies, it simulates colliding spiral galaxies with central Supermassive Black Holes (SMBHs), tracks real-time energy conservation drift, renders live ANSI starfields in the terminal, and exports high-contrast `.ppm` deep-space snapshots alongside custom `.aether` binary checkpoints.

<p align="center">
  <img src="assets/aether_preview.png" alt="AETHER Colliding Galaxies Render" width="600">
</p>

## Core Architecture & Features

- **Arena-Allocated 3D Barnes-Hut Octree:** Uses a contiguous, pre-allocated `OctNode` pool with 32-bit integer indexing—eliminating dynamic heap allocations (`new`/`delete`) inside the simulation loop.
- **Cache-Aligned Structure-of-Arrays (SoA):** Particle masses, coordinates, velocities, and accelerations live in 64-byte aligned (`alignas(64)`) contiguous buffers for maximum CPU cache efficiency.
- **Symplectic Velocity Verlet Integration:** Preserves orbital angular momentum and total system energy ($E = K + U$) across millions of simulated years with real-time $\Delta E / E_0$ drift telemetry.
- **Zero-Dependency Dual Output:**
  - **Live ANSI Terminal Projection:** Real-time density heatmap (`·`, `+`, `*`, `#`, `@`) rendered directly in the console.
  - **Deep-Space `.ppm` & `.aether` Persistence:** Exports 800×800 RGB `.ppm` frames and FNV-1a checksum-verified `.aether` binary checkpoints using standard C++ file streams.

## Quick Start
```bash
make
./bin/aether --preset collision --stars 4000 --ticks 180 --pitch 25
./bin/aether --preset bigbang --stars 3000 --ticks 120 --pitch 35
./bin/aether --load output/universe_final.aether --ticks 100
```

To run the automated physics, multipole accuracy, and binary serialization test suite:
```bash
make test
```

## Documentation
- [System Architecture Specification](docs/ARCHITECTURE.md)
- [Operator & CLI Manual](docs/MANUAL.md)
- [Development Roadmap](docs/ROADMAP.md)

## License
MIT License — Copyright (c) 2026 Alistair Fontaine

