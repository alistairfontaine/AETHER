#ifndef AETHER_INTEGRATOR_HPP
#define AETHER_INTEGRATOR_HPP

#include "particle.hpp"
#include "octree.hpp"
#include <cstddef>

namespace aether {

struct EnergyTelemetry {
    double kinetic{0.0};
    double potential{0.0};
    double total{0.0};
    double initial_total{0.0};
    double relative_drift{0.0};
};

struct SimConfig {
    double G{1.0};
    double dt{0.02};
    double theta{0.5};
    double softening{0.25};
};

class SymplecticIntegrator {
public:
    explicit SymplecticIntegrator(const SimConfig& cfg = {});

    // Initializes initial accelerations and baseline total energy E0
    void initialize(ParticleArena& arena, BarnesHutOctree& tree,
                    double start_time = 0.0, std::size_t start_ticks = 0);

    // Advances the universe by one symplectic Velocity Verlet (Leapfrog) step
    void step(ParticleArena& arena, BarnesHutOctree& tree);

    // Computes kinetic, potential, and relative energy conservation drift (dE / E0)
    EnergyTelemetry measure_energy(const ParticleArena& arena) const noexcept;

    const SimConfig& config() const noexcept { return cfg_; }
    double sim_time() const noexcept { return time_; }
    std::size_t tick_count() const noexcept { return ticks_; }

private:
    SimConfig cfg_;
    double time_{0.0};
    std::size_t ticks_{0};
    double initial_energy_{0.0};
    bool has_baseline_{false};
};

} // namespace aether

#endif // AETHER_INTEGRATOR_HPP

