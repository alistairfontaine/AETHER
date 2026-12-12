#ifndef AETHER_PARTICLE_HPP
#define AETHER_PARTICLE_HPP

#include "math3d.hpp"
#include <vector>
#include <cstddef>
#include <cstdint>
#include <random>
#include <cmath>
#include <algorithm>

namespace aether {

// Cache-line aligned Structure-of-Arrays (SoA) arena for high-throughput CPU physics
struct alignas(64) ParticleArena {
    std::vector<double> mass;
    std::vector<double> px, py, pz;
    std::vector<double> vx, vy, vz;
    std::vector<double> ax, ay, az;
    std::vector<uint8_t> galaxy_id;

    void resize(std::size_t n) {
        mass.assign(n, 0.0);
        px.assign(n, 0.0); py.assign(n, 0.0); pz.assign(n, 0.0);
        vx.assign(n, 0.0); vy.assign(n, 0.0); vz.assign(n, 0.0);
        ax.assign(n, 0.0); ay.assign(n, 0.0); az.assign(n, 0.0);
        galaxy_id.assign(n, 0);
    }

    std::size_t count() const noexcept { return mass.size(); }

    void clear_accelerations() noexcept {
        std::fill(ax.begin(), ax.end(), 0.0);
        std::fill(ay.begin(), ay.end(), 0.0);
        std::fill(az.begin(), az.end(), 0.0);
    }

    Vec3 pos(std::size_t i) const noexcept { return {px[i], py[i], pz[i]}; }
    Vec3 vel(std::size_t i) const noexcept { return {vx[i], vy[i], vz[i]}; }
    Vec3 acc(std::size_t i) const noexcept { return {ax[i], ay[i], az[i]}; }

    void spawn_colliding_galaxies(std::size_t total_stars, double G = 1.0, uint64_t seed = 42) {
        if (total_stars < 2) total_stars = 2;
        resize(total_stars);

        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::normal_distribution<double> z_spread(0.0, 0.35);

        const std::size_t half = total_stars / 2;

        auto init_galaxy = [&](std::size_t start, std::size_t end, Vec3 center, Vec3 bulk_vel,
                               double core_mass, double disk_radius, double spin_dir, uint8_t id) {
            // Index 'start' is the Supermassive Black Hole (SMBH) core
            mass[start] = core_mass;
            px[start] = center.x; py[start] = center.y; pz[start] = center.z;
            vx[start] = bulk_vel.x; vy[start] = bulk_vel.y; vz[start] = bulk_vel.z;
            galaxy_id[start] = id;

            const double star_mass = 0.05;
            for (std::size_t i = start + 1; i < end; ++i) {
                double r = 1.2 + std::pow(u01(rng), 0.75) * disk_radius;
                double theta = u01(rng) * 2.0 * 3.14159265358979323846;

                double lx = r * std::cos(theta);
                double ly = r * std::sin(theta);
                double lz = z_spread(rng);

                // Circular orbital velocity v = sqrt(G * M_enclosed / r)
                double enclosed_mass = core_mass + star_mass * static_cast<double>(i - start) * 0.5;
                double v_circ = std::sqrt((G * enclosed_mass) / std::sqrt(r * r + 0.25));

                double tvx = -spin_dir * v_circ * std::sin(theta);
                double tvy =  spin_dir * v_circ * std::cos(theta);

                mass[i] = star_mass;
                px[i] = center.x + lx;
                py[i] = center.y + ly;
                pz[i] = center.z + lz;
                vx[i] = bulk_vel.x + tvx;
                vy[i] = bulk_vel.y + tvy;
                vz[i] = bulk_vel.z;
                galaxy_id[i] = id;
            }
        };

        // Galaxy A (Prograde) & Galaxy B (Retrograde) on a hyperbolic grazing collision course
        init_galaxy(0, half, {-18.0, -7.5, -1.5}, {0.85, 0.35, 0.05}, 800.0, 14.0, 1.0, 1);
        init_galaxy(half, total_stars, {18.0, 7.5, 1.5}, {-0.85, -0.35, -0.05}, 650.0, 12.0, -1.0, 2);
    }
};

} // namespace aether

#endif // AETHER_PARTICLE_HPP

