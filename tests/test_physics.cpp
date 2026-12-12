#include "particle.hpp"
#include "octree.hpp"
#include "integrator.hpp"
#include "renderer.hpp"
#include <iostream>
#include <cmath>
#include <cassert>

using namespace aether;

int main() {
    std::cout << "Running AETHER Physics & Octree Verification Suite...\n";

    // Test 1: Cube3D Octant Geometry
    {
        Cube3D root{{0.0, 0.0, 0.0}, 10.0};
        assert(root.contains({5.0, -5.0, 9.9}));
        assert(!root.contains({10.1, 0.0, 0.0}));
        uint8_t oct = root.octant_for({2.0, 3.0, -4.0});
        Cube3D child = root.sub_cube(oct);
        assert(child.contains({2.0, 3.0, -4.0}));
        assert(std::abs(child.half_size - 5.0) < 1e-12);
        std::cout << "  [PASS] Cube3D octant subdivision & containment\n";
    }

    // Test 2: Barnes-Hut vs. Direct O(N^2) Gravity Accuracy
    {
        ParticleArena arena;
        arena.spawn_colliding_galaxies(256, 1.0, 99);

        BarnesHutOctree tree(1024);
        tree.build(arena);

        const double G = 1.0;
        const double eps = 0.25;
        const double eps_sq = eps * eps;

        // Compare exact O(N^2) force vs. Barnes-Hut (theta = 0.25) on star #1
        Vec3 exact{0.0, 0.0, 0.0};
        Vec3 p0 = arena.pos(1);
        for (std::size_t j = 0; j < arena.count(); ++j) {
            if (j == 1) continue;
            Vec3 diff = arena.pos(j) - p0;
            double d_sq = diff.norm_sq() + eps_sq;
            double inv_d = 1.0 / std::sqrt(d_sq);
            exact += diff * (G * arena.mass[j] * inv_d * inv_d * inv_d);
        }

        Vec3 approx = tree.compute_acceleration(1, arena, G, 0.25, eps);
        double rel_err = (exact - approx).norm() / exact.norm();
        assert(rel_err < 0.015); // < 1.5% multipole approximation error
        std::cout << "  [PASS] Barnes-Hut multipole accuracy (rel error = " << (rel_err * 100.0) << "%)\n";
    }

    // Test 3: Symplectic Velocity Verlet Energy Conservation
    {
        ParticleArena arena;
        arena.spawn_colliding_galaxies(300, 1.0, 77);

        BarnesHutOctree tree(1024);
        SimConfig cfg{1.0, 0.01, 0.45, 0.30};
        SymplecticIntegrator integrator(cfg);
        integrator.initialize(arena, tree);

        for (int t = 0; t < 100; ++t) {
            integrator.step(arena, tree);
        }

        EnergyTelemetry e = integrator.measure_energy(arena);
        assert(e.relative_drift < 0.02); // Energy conserved within 2%
        std::cout << "  [PASS] Symplectic Velocity Verlet energy conservation (drift = "
                  << (e.relative_drift * 100.0) << "%)\n";
    }

    // Test 4: .aether Binary Serialization & Checksum Roundtrip
    {
        ParticleArena arena;
        arena.spawn_colliding_galaxies(128, 1.0, 123);

        BarnesHutOctree tree(512);
        SimConfig cfg{1.0, 0.02, 0.5, 0.25};
        SymplecticIntegrator integrator(cfg);
        integrator.initialize(arena, tree);
        integrator.step(arena, tree);

        UniverseRenderer renderer;
        assert(renderer.save_checkpoint("output/test_verify.aether", arena, integrator));

        ParticleArena loaded;
        double loaded_time = 0.0;
        std::size_t loaded_ticks = 0;
        assert(renderer.load_checkpoint("output/test_verify.aether", loaded, loaded_time, loaded_ticks));
        assert(loaded.count() == arena.count());
        assert(loaded_ticks == 1);
        assert(std::abs(loaded.px[10] - arena.px[10]) < 1e-12);
        std::cout << "  [PASS] Custom .aether binary persistence & FNV-1a checksum verification\n";
    }

    std::cout << "[ALL TESTS PASSED]\n";
    return 0;
}


