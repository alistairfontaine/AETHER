#include "renderer.hpp"
#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <cstring>

namespace aether {

namespace {
constexpr uint32_t AETHER_MAGIC = 0x41455448; // "AETH"
constexpr uint32_t AETHER_VERSION = 1;

uint64_t compute_checksum(const ParticleArena& arena) noexcept {
    uint64_t hash = 14695981039346656037ULL;
    const std::size_t n = arena.count();
    for (std::size_t i = 0; i < n; ++i) {
        uint64_t bits = 0;
        std::memcpy(&bits, &arena.px[i], sizeof(double));
        hash ^= bits;
        hash *= 1099511628211ULL;
        std::memcpy(&bits, &arena.py[i], sizeof(double));
        hash ^= bits;
        hash *= 1099511628211ULL;
    }
    return hash;
}
} // namespace

UniverseRenderer::UniverseRenderer(std::size_t term_width, std::size_t term_height, double view_radius)
    : width_(term_width), height_(term_height), view_radius_(view_radius) {}

void UniverseRenderer::render_terminal(const ParticleArena& arena,
                                       const SymplecticIntegrator& integrator,
                                       std::size_t octree_nodes,
                                       double step_ms) const {
    std::vector<uint32_t> density(width_ * height_, 0);
    std::vector<uint8_t> dominant_gal(width_ * height_, 0);
    std::vector<bool> has_smbh(width_ * height_, false);

    const std::size_t n = arena.count();
    for (std::size_t i = 0; i < n; ++i) {
        double proj_x = 0.0, proj_y = 0.0;
        project_3d(arena.px[i], arena.py[i], arena.pz[i], proj_x, proj_y);
        double nx = (proj_x + view_radius_) / (2.0 * view_radius_);
        double ny = (proj_y + view_radius_) / (2.0 * view_radius_);

        if (nx < 0.0 || nx >= 1.0 || ny < 0.0 || ny >= 1.0) continue;

        std::size_t gx = static_cast<std::size_t>(nx * static_cast<double>(width_));
        std::size_t gy = static_cast<std::size_t>((1.0 - ny) * static_cast<double>(height_));
        if (gx >= width_) gx = width_ - 1;
        if (gy >= height_) gy = height_ - 1;

        std::size_t idx = gy * width_ + gx;
        density[idx] += 1;
        dominant_gal[idx] = arena.galaxy_id[i];
        if (arena.mass[i] > 50.0) {
            has_smbh[idx] = true;
        }
    }

    EnergyTelemetry energy = integrator.measure_energy(arena);

    // Move cursor to top-left for flicker-free terminal updates
    std::cout << "\033[H\033[2J";
    std::cout << "\033[1;36m================================================================================\033[0m\n";
    std::cout << "\033[1;37m  AETHER // BARNES-HUT O(N log N) COSMOLOGICAL N-BODY SIMULATOR (C++20)\033[0m\n";
    std::cout << "\033[1;36m================================================================================\033[0m\n";

    std::cout << "  Stars: \033[1;33m" << n << "\033[0m"
              << "  | Octree Nodes: \033[1;33m" << octree_nodes << "\033[0m"
              << "  | Tick: \033[1;32m" << integrator.tick_count() << "\033[0m"
              << "  | Time: \033[1;32m" << std::fixed << std::setprecision(2) << integrator.sim_time() << " Myr\033[0m"
              << "  | Step: \033[1;35m" << std::setprecision(2) << step_ms << " ms\033[0m\n";

    std::cout << "  Kinetic K: " << std::setprecision(2) << energy.kinetic
              << " | Potential U: " << energy.potential
              << " | Total E: " << energy.total
              << " | Drift |dE/E0|: \033[1;36m" << std::scientific << std::setprecision(2)
              << (energy.relative_drift * 100.0) << "%\033[0m\n";
    std::cout << std::fixed;
    std::cout << "\033[90m+----------------------------------------------------------------------------+\033[0m\n";

    for (std::size_t y = 0; y < height_; ++y) {
        std::cout << "\033[90m|\033[0m";
        for (std::size_t x = 0; x < width_; ++x) {
            std::size_t idx = y * width_ + x;
            uint32_t d = density[idx];

            if (has_smbh[idx]) {
                std::cout << "\033[1;31m@\033[0m";
            } else if (d == 0) {
                std::cout << ' ';
            } else {
                const char* color = (dominant_gal[idx] == 1) ? "\033[36m" : "\033[33m";
                char glyph = '.';
                if (d >= 16) glyph = '#';
                else if (d >= 8) glyph = '*';
                else if (d >= 3) glyph = '+';
                std::cout << color << glyph << "\033[0m";
            }
        }
        std::cout << "\033[90m|\033[0m\n";
    }

    std::cout << "\033[90m+----------------------------------------------------------------------------+\033[0m\n";
    std::cout << "  Legend: \033[1;31m@\033[0m SMBH Core   \033[36m*\033[0m Galaxy A (Prograde)   \033[33m*\033[0m Galaxy B (Retrograde)\n";
    std::cout.flush();
}

bool UniverseRenderer::export_ppm(const std::string& filepath,
                                  const ParticleArena& arena,
                                  std::size_t img_width,
                                  std::size_t img_height) const {
    std::ofstream out(filepath, std::ios::binary);
    if (!out) return false;

    std::vector<uint8_t> rgb(img_width * img_height * 3, 5); // Deep space dark background

    const std::size_t n = arena.count();
    for (std::size_t i = 0; i < n; ++i) {
        double proj_x = 0.0, proj_y = 0.0;
        project_3d(arena.px[i], arena.py[i], arena.pz[i], proj_x, proj_y);
        double nx = (proj_x + view_radius_) / (2.0 * view_radius_);
        double ny = (proj_y + view_radius_) / (2.0 * view_radius_);
        if (nx < 0.0 || nx >= 1.0 || ny < 0.0 || ny >= 1.0) continue;

        std::size_t px = static_cast<std::size_t>(nx * static_cast<double>(img_width));
        std::size_t py = static_cast<std::size_t>((1.0 - ny) * static_cast<double>(img_height));
        if (px >= img_width) px = img_width - 1;
        if (py >= img_height) py = img_height - 1;

        auto plot = [&](std::size_t x, std::size_t y, uint8_t r, uint8_t g, uint8_t b) {
            if (x >= img_width || y >= img_height) return;
            std::size_t base = (y * img_width + x) * 3;
            rgb[base + 0] = static_cast<uint8_t>(std::min<int>(255, rgb[base + 0] + r));
            rgb[base + 1] = static_cast<uint8_t>(std::min<int>(255, rgb[base + 1] + g));
            rgb[base + 2] = static_cast<uint8_t>(std::min<int>(255, rgb[base + 2] + b));
        };

        if (arena.mass[i] > 50.0) {
            // Supermassive Black Hole bright accretion glow
            for (int dy = -2; dy <= 2; ++dy) {
                for (int dx = -2; dx <= 2; ++dx) {
                    if (px + dx < img_width && py + dy < img_height) {
                        plot(px + dx, py + dy, 255, 120, 80);
                    }
                }
            }
        } else if (arena.galaxy_id[i] == 1) {
            plot(px, py, 90, 190, 255);
        } else {
            plot(px, py, 255, 200, 110);
        }
    }

    out << "P6\n" << img_width << " " << img_height << "\n255\n";
    out.write(reinterpret_cast<const char*>(rgb.data()), static_cast<std::streamsize>(rgb.size()));
    return out.good();
}

bool UniverseRenderer::save_checkpoint(const std::string& filepath,
                                       const ParticleArena& arena,
                                       const SymplecticIntegrator& integrator) const {
    std::ofstream out(filepath, std::ios::binary);
    if (!out) return false;

    uint32_t magic = AETHER_MAGIC;
    uint32_t version = AETHER_VERSION;
    uint64_t count = arena.count();
    uint64_t ticks = integrator.tick_count();
    double sim_time = integrator.sim_time();
    uint64_t checksum = compute_checksum(arena);

    out.write(reinterpret_cast<const char*>(&magic), sizeof(magic));
    out.write(reinterpret_cast<const char*>(&version), sizeof(version));
    out.write(reinterpret_cast<const char*>(&count), sizeof(count));
    out.write(reinterpret_cast<const char*>(&ticks), sizeof(ticks));
    out.write(reinterpret_cast<const char*>(&sim_time), sizeof(sim_time));
    out.write(reinterpret_cast<const char*>(&checksum), sizeof(checksum));

    auto write_vec = [&](const std::vector<double>& v) {
        out.write(reinterpret_cast<const char*>(v.data()),
                  static_cast<std::streamsize>(v.size() * sizeof(double)));
    };

    write_vec(arena.mass);
    write_vec(arena.px); write_vec(arena.py); write_vec(arena.pz);
    write_vec(arena.vx); write_vec(arena.vy); write_vec(arena.vz);
    out.write(reinterpret_cast<const char*>(arena.galaxy_id.data()),
              static_cast<std::streamsize>(arena.galaxy_id.size() * sizeof(uint8_t)));

    return out.good();
}

bool UniverseRenderer::load_checkpoint(const std::string& filepath,
                                       ParticleArena& arena,
                                       double& out_sim_time,
                                       std::size_t& out_ticks) const {
    std::ifstream in(filepath, std::ios::binary);
    if (!in) return false;

    uint32_t magic = 0, version = 0;
    uint64_t count = 0, ticks = 0, expected_checksum = 0;
    double sim_time = 0.0;

    in.read(reinterpret_cast<char*>(&magic), sizeof(magic));
    in.read(reinterpret_cast<char*>(&version), sizeof(version));
    in.read(reinterpret_cast<char*>(&count), sizeof(count));
    in.read(reinterpret_cast<char*>(&ticks), sizeof(ticks));
    in.read(reinterpret_cast<char*>(&sim_time), sizeof(sim_time));
    in.read(reinterpret_cast<char*>(&expected_checksum), sizeof(expected_checksum));

    if (!in || magic != AETHER_MAGIC || version != AETHER_VERSION || count == 0) {
        return false;
    }

    arena.resize(static_cast<std::size_t>(count));

    auto read_vec = [&](std::vector<double>& v) {
        in.read(reinterpret_cast<char*>(v.data()),
                static_cast<std::streamsize>(v.size() * sizeof(double)));
    };

    read_vec(arena.mass);
    read_vec(arena.px); read_vec(arena.py); read_vec(arena.pz);
    read_vec(arena.vx); read_vec(arena.vy); read_vec(arena.vz);
    in.read(reinterpret_cast<char*>(arena.galaxy_id.data()),
            static_cast<std::streamsize>(arena.galaxy_id.size() * sizeof(uint8_t)));

    if (!in || compute_checksum(arena) != expected_checksum) {
        return false;
    }

    out_sim_time = sim_time;
    out_ticks = static_cast<std::size_t>(ticks);
    return true;
}

} // namespace aether
