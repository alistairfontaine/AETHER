#include "particle.hpp"
#include "octree.hpp"
#include "integrator.hpp"
#include "renderer.hpp"
#include <iostream>
#include <string>
#include <chrono>
#include <thread>
#include <iomanip>
#include <sstream>

using namespace aether;

int main(int argc, char** argv) {
    std::size_t num_stars = 4000;
    std::size_t max_ticks = 180;
    double theta = 0.55;
    double dt = 0.025;
    double yaw = 0.0;
    double pitch = 25.0;
    bool headless = false;
    std::string preset = "collision";
    std::string load_path;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--stars" && i + 1 < argc) num_stars = std::stoull(argv[++i]);
        else if (arg == "--ticks" && i + 1 < argc) max_ticks = std::stoull(argv[++i]);
        else if (arg == "--theta" && i + 1 < argc) theta = std::stod(argv[++i]);
        else if (arg == "--dt" && i + 1 < argc) dt = std::stod(argv[++i]);
        else if (arg == "--yaw" && i + 1 < argc) yaw = std::stod(argv[++i]);
        else if (arg == "--pitch" && i + 1 < argc) pitch = std::stod(argv[++i]);
        else if (arg == "--preset" && i + 1 < argc) preset = argv[++i];
        else if (arg == "--load" && i + 1 < argc) load_path = argv[++i];
        else if (arg == "--headless") headless = true;
        else if (arg == "--help") {
            std::cout << "AETHER — Zero-Dependency C++20 Barnes-Hut Cosmological Simulator\n"
                      << "Usage: ./bin/aether [options]\n"
                      << "  --preset <name> Cosmic scenario: collision, bigbang, cluster (default: collision)\n"
                      << "  --stars <N>     Total simulated bodies (default: 4000)\n"
                      << "  --ticks <N>     Number of simulation steps to run (default: 180)\n"
                      << "  --theta <val>   Barnes-Hut multipole opening angle (default: 0.55)\n"
                      << "  --dt <val>      Symplectic time step (default: 0.025)\n"
                      << "  --yaw <deg>     3D camera yaw angle in degrees (default: 0.0)\n"
                      << "  --pitch <deg>   3D camera pitch tilt in degrees (default: 25.0)\n"
                      << "  --load <file>   Resume simulation from an existing .aether checkpoint\n"
                      << "  --headless      Run benchmark without terminal ANSI animation\n";
            return 0;
        }
    }

    ParticleArena arena;
    UniverseRenderer renderer(76, 26, 42.0);
    renderer.set_camera_angles(yaw, pitch);

    double start_time = 0.0;
    std::size_t start_ticks = 0;

    if (!load_path.empty()) {
        if (!renderer.load_checkpoint(load_path, arena, start_time, start_ticks)) {
            std::cerr << "[ERROR] Failed to load or verify checkpoint: " << load_path << "\n";
            return 1;
        }
        num_stars = arena.count();
        std::cout << "[AETHER] Resumed " << num_stars << " bodies from tick " << start_ticks << "\n";
    } else if (preset == "bigbang") {
        arena.spawn_big_bang(num_stars, 1.0, 2026);
    } else if (preset == "cluster") {
        arena.spawn_globular_cluster(num_stars, 1.0, 2026);
    } else {
        arena.spawn_colliding_galaxies(num_stars, 1.0, 2026);
    }

    BarnesHutOctree tree(num_stars * 2);
    SimConfig cfg{1.0, dt, theta, 0.30};
    SymplecticIntegrator integrator(cfg);
    integrator.initialize(arena, tree, start_time, start_ticks);

    renderer.export_ppm("output/frame_0000.ppm", arena, 800, 800);

    double total_step_ms = 0.0;

    for (std::size_t step_i = 1; step_i <= max_ticks; ++step_i) {
        std::size_t t = start_ticks + step_i;
        auto t0 = std::chrono::high_resolution_clock::now();
        integrator.step(arena, tree);
        auto t1 = std::chrono::high_resolution_clock::now();

        double step_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        total_step_ms += step_ms;

        if (!headless && (step_i % 2 == 0 || step_i == max_ticks)) {
            renderer.render_terminal(arena, integrator, tree.node_count(), step_ms);
            std::this_thread::sleep_for(std::chrono::milliseconds(30));
        }

        if (step_i % 60 == 0 || step_i == max_ticks) {
            std::ostringstream oss;
            oss << "output/frame_" << std::setw(4) << std::setfill('0') << t << ".ppm";
            renderer.export_ppm(oss.str(), arena, 800, 800);
        }
    }

    renderer.save_checkpoint("output/universe_final.aether", arena, integrator);
    EnergyTelemetry final_e = integrator.measure_energy(arena);

    std::cout << "\n[AETHER COMPLETE] Simulated " << num_stars << " bodies for "
              << max_ticks << " ticks (" << std::fixed << std::setprecision(2)
              << integrator.sim_time() << " Myr).\n"
              << "  Avg Step Latency : " << (total_step_ms / static_cast<double>(max_ticks)) << " ms/tick\n"
              << "  Energy Drift     : " << std::scientific << std::setprecision(3)
              << (final_e.relative_drift * 100.0) << "%\n"
              << "  Artifacts Saved  : output/frame_*.ppm & output/universe_final.aether\n";

    return 0;
}
