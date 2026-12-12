#ifndef AETHER_OCTREE_HPP
#define AETHER_OCTREE_HPP

#include "math3d.hpp"
#include "particle.hpp"
#include <vector>
#include <array>
#include <cstdint>
#include <cstddef>

namespace aether {

struct OctNode {
    Cube3D bounds{};
    Vec3 center_of_mass{};
    double total_mass{0.0};
    int32_t particle_index{-1}; // >= 0 if leaf holding 1 star; -1 if empty or internal
    bool is_leaf{true};
    std::array<int32_t, 8> children{-1, -1, -1, -1, -1, -1, -1, -1};
};

class BarnesHutOctree {
public:
    explicit BarnesHutOctree(std::size_t reserve_nodes = 65536);

    // Rebuilds the entire 3D octree from the current particle positions in O(N log N)
    void build(const ParticleArena& arena);

    // Computes gravitational acceleration on particle 'i' using Multipole Acceptance Criterion (theta)
    Vec3 compute_acceleration(std::size_t i, const ParticleArena& arena,
                              double G = 1.0, double theta = 0.5, double softening = 0.25) const noexcept;

    // Computes accelerations for all particles in the arena
    void compute_all_accelerations(ParticleArena& arena,
                                   double G = 1.0, double theta = 0.5, double softening = 0.25) const noexcept;

    std::size_t node_count() const noexcept { return pool_.size(); }

private:
    std::vector<OctNode> pool_;
    static constexpr int MAX_DEPTH = 32;

    int32_t allocate_node(const Cube3D& bounds);
    void insert(int32_t node_idx, int32_t particle_idx, const ParticleArena& arena, int depth);
    void compute_mass_distribution(int32_t node_idx, const ParticleArena& arena) noexcept;
    Vec3 traverse_force(int32_t node_idx, std::size_t target_idx, const Vec3& target_pos,
                        const ParticleArena& arena, double G, double theta_sq, double eps_sq) const noexcept;
};

} // namespace aether

#endif // AETHER_OCTREE_HPP

