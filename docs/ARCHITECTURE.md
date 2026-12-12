# AETHER — System Architecture Specification

## 1. Memory Layout & Zero-Allocation Guarantee
To maximize CPU L1/L2 cache line utilization without GPU hardware dependencies, `AETHER` avoids pointer-heavy object graphs:
- **Structure-of-Arrays (`ParticleArena`):** Masses, positions (`px, py, pz`), velocities (`vx, vy, vz`), and accelerations (`ax, ay, az`) are stored in contiguous, 64-byte aligned (`alignas(64)`) arrays.
- **Flat Octree Node Pool (`BarnesHutOctree`):** Instead of calling `new` and `delete` for thousands of octants every frame, `pool_` is a single pre-allocated `std::vector<OctNode>` indexed by 32-bit integer offsets (`int32_t`). Calling `pool_.clear()` resets the entire spatial tree in $O(1)$ time with zero heap fragmentation.

## 2. Spatial Partitioning & Multipole Approximation
1. **Bounding Cube Generation:** At each time step, `build()` scans active particle coordinates to construct a root `Cube3D` enclosing all bodies.
2. **Recursive Subdivision:** Particles are inserted into 8 octants (`bit 0 = +X`, `bit 1 = +Y`, `bit 2 = +Z`). A depth ceiling (`MAX_DEPTH = 32`) merges near-coincident stars into a single leaf cluster to prevent infinite subdivision.
3. **Bottom-Up Center of Mass:** `compute_mass_distribution()` aggregates total mass $M$ and weighted center of mass $\mathbf{R}_{\text{cm}} = \frac{1}{M}\sum m_i \mathbf{r}_i$ from leaves up to the root.
4. **Multipole Acceptance Criterion (MAC):** During force evaluation on target particle $i$, if a cell of width $s = 2 \cdot \text{half\_size}$ at distance $d$ satisfies $s^2 < \theta^2 d^2$, the entire subtree is approximated as a single point mass with Plummer softening $\epsilon$:
   $$\mathbf{a}_i = \sum \frac{G M_{\text{cell}} (\mathbf{R}_{\text{cm}} - \mathbf{r}_i)}{\left(d^2 + \epsilon^2\right)^{3/2}}$$

## 3. Symplectic Velocity Verlet Integration
Standard Euler integration introduces artificial energy drift that causes stable orbits to spiral outward or collapse. `AETHER` implements time-reversible **Velocity Verlet (Leapfrog)** integration:
1. Half-step velocity update: $\mathbf{v}(t + \Delta t/2) = \mathbf{v}(t) + \frac{1}{2}\mathbf{a}(t)\Delta t$
2. Full-step position drift: $\mathbf{x}(t + \Delta t) = \mathbf{x}(t) + \mathbf{v}(t + \Delta t/2)\Delta t$
3. Octree rebuild & force evaluation: $\mathbf{a}(t + \Delta t) = \text{Octree}(\mathbf{x}(t + \Delta t))$
4. Second half-step velocity update: $\mathbf{v}(t + \Delta t) = \mathbf{v}(t + \Delta t/2) + \frac{1}{2}\mathbf{a}(t + \Delta t)\Delta t$

## 4. Custom `.aether` Binary Format
Checkpoints (`output/*.aether`) begin with a 36-byte validation header followed by raw little-endian particle buffers:
- `uint32_t magic` (`0x41455448` / `"AETH"`)
- `uint32_t version` (`1`)
- `uint64_t particle_count`
- `uint64_t tick_count`
- `double sim_time`
- `uint64_t fnv1a_checksum` (64-bit FNV-1a hash over particle coordinates)

