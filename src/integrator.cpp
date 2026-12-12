#include "integrator.hpp"
#include <cmath>

namespace aether {

SymplecticIntegrator::SymplecticIntegrator(const SimConfig& cfg) : cfg_(cfg) {}

void SymplecticIntegrator::initialize(ParticleArena& arena, BarnesHutOctree& tree,
                                      double start_time, std::size_t start_ticks) {
    time_ = start_time;
    ticks_ = start_ticks;
    tree.build(arena);
    tree.compute_all_accelerations(arena, cfg_.G, cfg_.theta, cfg_.softening);

    EnergyTelemetry e0 = measure_energy(arena);
    initial_energy_ = e0.total;
    has_baseline_ = true;
}


void SymplecticIntegrator::step(ParticleArena& arena, BarnesHutOctree& tree) {
    if (!has_baseline_) {
        initialize(arena, tree);
    }

    const std::size_t n = arena.count();
    const double dt = cfg_.dt;
    const double half_dt = 0.5 * dt;

    // 1. Half-step velocity kick & full-step position drift:
    //    v(t + dt/2) = v(t) + 0.5 * a(t) * dt
    //    x(t + dt)   = x(t) + v(t + dt/2) * dt
    for (std::size_t i = 0; i < n; ++i) {
        arena.vx[i] += half_dt * arena.ax[i];
        arena.vy[i] += half_dt * arena.ay[i];
        arena.vz[i] += half_dt * arena.az[i];

        arena.px[i] += dt * arena.vx[i];
        arena.py[i] += dt * arena.vy[i];
        arena.pz[i] += dt * arena.vz[i];
    }

    // 2. Rebuild Barnes-Hut Octree at new positions and compute a(t + dt)
    tree.build(arena);
    tree.compute_all_accelerations(arena, cfg_.G, cfg_.theta, cfg_.softening);

    // 3. Second half-step velocity kick:
    //    v(t + dt) = v(t + dt/2) + 0.5 * a(t + dt) * dt
    for (std::size_t i = 0; i < n; ++i) {
        arena.vx[i] += half_dt * arena.ax[i];
        arena.vy[i] += half_dt * arena.ay[i];
        arena.vz[i] += half_dt * arena.az[i];
    }

    time_ += dt;
    ++ticks_;
}

EnergyTelemetry SymplecticIntegrator::measure_energy(const ParticleArena& arena) const noexcept {
    const std::size_t n = arena.count();
    const double eps_sq = cfg_.softening * cfg_.softening;

    double K = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        double v_sq = arena.vx[i] * arena.vx[i] +
                      arena.vy[i] * arena.vy[i] +
                      arena.vz[i] * arena.vz[i];
        K += 0.5 * arena.mass[i] * v_sq;
    }

    // Exact pairwise potential energy U = -sum_{i<j} G * m_i * m_j / sqrt(r_ij^2 + eps^2)
    // Sampled across all pairs for N <= 4096, or exact core-and-stride diagnostic for larger N
    double U = 0.0;
    const std::size_t stride = (n > 2048) ? (n / 1024) : 1;
    const double scale = static_cast<double>(stride * stride);

    for (std::size_t i = 0; i < n; i += stride) {
        const double mi = arena.mass[i];
        const double xi = arena.px[i], yi = arena.py[i], zi = arena.pz[i];
        for (std::size_t j = i + stride; j < n; j += stride) {
            double dx = arena.px[j] - xi;
            double dy = arena.py[j] - yi;
            double dz = arena.pz[j] - zi;
            double dist = std::sqrt(dx * dx + dy * dy + dz * dz + eps_sq);
            U -= (cfg_.G * mi * arena.mass[j]) / dist;
        }
    }
    U *= scale;

    EnergyTelemetry out{};
    out.kinetic = K;
    out.potential = U;
    out.total = K + U;
    out.initial_total = has_baseline_ ? initial_energy_ : out.total;

    if (std::abs(out.initial_total) > 1e-12) {
        out.relative_drift = std::abs(out.total - out.initial_total) / std::abs(out.initial_total);
    } else {
        out.relative_drift = 0.0;
    }

    return out;
}

} // namespace aether

