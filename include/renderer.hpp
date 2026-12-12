#ifndef AETHER_RENDERER_HPP
#define AETHER_RENDERER_HPP

#include "particle.hpp"
#include "integrator.hpp"
#include <string>
#include <cstddef>
#include <cstdint>

namespace aether {

class UniverseRenderer {
public:
    UniverseRenderer(std::size_t term_width = 76, std::size_t term_height = 28, double view_radius = 42.0);

    void set_camera_angles(double yaw_deg, double pitch_deg) noexcept {
        yaw_rad_ = yaw_deg * 3.14159265358979323846 / 180.0;
        pitch_rad_ = pitch_deg * 3.14159265358979323846 / 180.0;
    }

    // Renders a live 3D-rotated ANSI density projection of the universe
    void render_terminal(const ParticleArena& arena,
                         const SymplecticIntegrator& integrator,
                         std::size_t octree_nodes,
                         double step_ms) const;

    // Exports a high-contrast deep-space RGB .ppm image snapshot (zero external dependencies)
    bool export_ppm(const std::string& filepath,
                    const ParticleArena& arena,
                    std::size_t img_width = 800,
                    std::size_t img_height = 800) const;

    // Serializes the complete simulation state into a custom .aether binary checkpoint
    bool save_checkpoint(const std::string& filepath,
                         const ParticleArena& arena,
                         const SymplecticIntegrator& integrator) const;

    // Restores simulation state from a .aether binary checkpoint with magic & checksum validation
    bool load_checkpoint(const std::string& filepath,
                         ParticleArena& arena,
                         double& out_sim_time,
                         std::size_t& out_ticks) const;

private:
    std::size_t width_;
    std::size_t height_;
    double view_radius_;
    double yaw_rad_{0.0};
    double pitch_rad_{0.0};

    void project_3d(double x, double y, double z, double& out_x, double& out_y) const noexcept {
        double cy = std::cos(yaw_rad_), sy = std::sin(yaw_rad_);
        double cp = std::cos(pitch_rad_), sp = std::sin(pitch_rad_);
        double rx = x * cy - y * sy;
        double ry = x * sy + y * cy;
        out_x = rx;
        out_y = ry * cp - z * sp;
    }
};

} // namespace aether

#endif // AETHER_RENDERER_HPP


