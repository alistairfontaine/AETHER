#include "octree.hpp"
#include <algorithm>
#include <cmath>

namespace aether {

BarnesHutOctree::BarnesHutOctree(std::size_t reserve_nodes) {
    pool_.reserve(reserve_nodes);
}

int32_t BarnesHutOctree::allocate_node(const Cube3D& bounds) {
    int32_t idx = static_cast<int32_t>(pool_.size());
    OctNode node{};
    node.bounds = bounds;
    node.is_leaf = true;
    node.particle_index = -1;
    node.total_mass = 0.0;
    pool_.push_back(node);
    return idx;
}

void BarnesHutOctree::build(const ParticleArena& arena) {
    pool_.clear();
    const std::size_t n = arena.count();
    if (n == 0) return;

    // 1. Compute bounding cube encompassing all active stars
    double min_x = arena.px[0], max_x = arena.px[0];
    double min_y = arena.py[0], max_y = arena.py[0];
    double min_z = arena.pz[0], max_z = arena.pz[0];

    for (std::size_t i = 1; i < n; ++i) {
        min_x = std::min(min_x, arena.px[i]); max_x = std::max(max_x, arena.px[i]);
        min_y = std::min(min_y, arena.py[i]); max_y = std::max(max_y, arena.py[i]);
        min_z = std::min(min_z, arena.pz[i]); max_z = std::max(max_z, arena.pz[i]);
    }

    Vec3 center{
        0.5 * (min_x + max_x),
        0.5 * (min_y + max_y),
        0.5 * (min_z + max_z)
    };

    double span = std::max({max_x - min_x, max_y - min_y, max_z - min_z});
    double half_size = std::max(span * 0.5 + 1.0, 1.0);

    int32_t root = allocate_node({center, half_size});

    // 2. Insert all particles into the spatial octree
    for (std::size_t i = 0; i < n; ++i) {
        insert(root, static_cast<int32_t>(i), arena, 0);
    }

    // 3. Aggregate cumulative mass and center of mass bottom-up
    compute_mass_distribution(root, arena);
}

void BarnesHutOctree::insert(int32_t node_idx, int32_t particle_idx, const ParticleArena& arena, int depth) {
    const Vec3 p = arena.pos(static_cast<std::size_t>(particle_idx));

    // Empty leaf: claim it directly
    if (pool_[node_idx].is_leaf && pool_[node_idx].particle_index == -1) {
        pool_[node_idx].particle_index = particle_idx;
        return;
    }

    // Max depth safeguard for near-coincident particles
    if (depth >= MAX_DEPTH) {
        double m_old = pool_[node_idx].total_mass;
        double m_new = arena.mass[static_cast<std::size_t>(particle_idx)];
        if (m_old == 0.0 && pool_[node_idx].particle_index >= 0) {
            std::size_t existing = static_cast<std::size_t>(pool_[node_idx].particle_index);
            m_old = arena.mass[existing];
            pool_[node_idx].center_of_mass = arena.pos(existing) * m_old;
        }
        pool_[node_idx].total_mass = m_old + m_new;
        pool_[node_idx].center_of_mass += p * m_new;
        pool_[node_idx].particle_index = -2; // Coincident cluster marker
        return;
    }

    // Occupied leaf: subdivide into internal node and push existing particle down
    if (pool_[node_idx].is_leaf) {
        int32_t existing_idx = pool_[node_idx].particle_index;
        pool_[node_idx].is_leaf = false;
        pool_[node_idx].particle_index = -1;

        if (existing_idx >= 0) {
            const Vec3 existing_pos = arena.pos(static_cast<std::size_t>(existing_idx));
            uint8_t oct = pool_[node_idx].bounds.octant_for(existing_pos);
            if (pool_[node_idx].children[oct] == -1) {
                Cube3D child_bounds = pool_[node_idx].bounds.sub_cube(oct);
                int32_t child_idx = allocate_node(child_bounds);
                pool_[node_idx].children[oct] = child_idx;
            }
            insert(pool_[node_idx].children[oct], existing_idx, arena, depth + 1);
        }
    }

    // Insert the incoming particle into the appropriate child octant
    uint8_t oct = pool_[node_idx].bounds.octant_for(p);
    if (pool_[node_idx].children[oct] == -1) {
        Cube3D child_bounds = pool_[node_idx].bounds.sub_cube(oct);
        int32_t child_idx = allocate_node(child_bounds);
        pool_[node_idx].children[oct] = child_idx;
    }
    insert(pool_[node_idx].children[oct], particle_idx, arena, depth + 1);
}

void BarnesHutOctree::compute_mass_distribution(int32_t node_idx, const ParticleArena& arena) noexcept {
    if (node_idx < 0) return;

    OctNode& node = pool_[node_idx];

    if (node.is_leaf) {
        if (node.particle_index >= 0) {
            std::size_t pidx = static_cast<std::size_t>(node.particle_index);
            node.total_mass = arena.mass[pidx];
            node.center_of_mass = arena.pos(pidx);
        } else if (node.particle_index == -2 && node.total_mass > 0.0) {
            node.center_of_mass = node.center_of_mass / node.total_mass;
        }
        return;
    }

    double m_sum = 0.0;
    Vec3 weighted_pos{0.0, 0.0, 0.0};

    // Copy children indices locally before recursion (pool_ never reallocates here, but keeps code clean)
    const auto children = node.children;
    for (uint8_t oct = 0; oct < 8; ++oct) {
        int32_t cidx = children[oct];
        if (cidx != -1) {
            compute_mass_distribution(cidx, arena);
            double cm = pool_[cidx].total_mass;
            if (cm > 0.0) {
                m_sum += cm;
                weighted_pos += pool_[cidx].center_of_mass * cm;
            }
        }
    }

    pool_[node_idx].total_mass = m_sum;
    if (m_sum > 0.0) {
        pool_[node_idx].center_of_mass = weighted_pos / m_sum;
    }
}

Vec3 BarnesHutOctree::traverse_force(int32_t node_idx, std::size_t target_idx, const Vec3& target_pos,
                                     const ParticleArena& arena, double G, double theta_sq, double eps_sq) const noexcept {
    if (node_idx < 0) return {0.0, 0.0, 0.0};

    const OctNode& node = pool_[node_idx];
    if (node.total_mass <= 0.0) return {0.0, 0.0, 0.0};

    // Skip self-interaction on single-particle leaf
    if (node.is_leaf && node.particle_index == static_cast<int32_t>(target_idx)) {
        return {0.0, 0.0, 0.0};
    }

    Vec3 diff = node.center_of_mass - target_pos;
    double dist_sq = diff.norm_sq();

    // Cell width s = 2 * half_size; check (s / d)^2 < theta^2  <=>  s^2 < theta^2 * d^2
    double s = 2.0 * node.bounds.half_size;
    if (node.is_leaf || (s * s < theta_sq * dist_sq)) {
        double soft_dist_sq = dist_sq + eps_sq;
        double inv_dist = 1.0 / std::sqrt(soft_dist_sq);
        double inv_dist3 = inv_dist * inv_dist * inv_dist;
        double factor = G * node.total_mass * inv_dist3;
        return diff * factor;
    }

    Vec3 acc{0.0, 0.0, 0.0};
    for (uint8_t oct = 0; oct < 8; ++oct) {
        if (node.children[oct] != -1) {
            acc += traverse_force(node.children[oct], target_idx, target_pos, arena, G, theta_sq, eps_sq);
        }
    }
    return acc;
}

Vec3 BarnesHutOctree::compute_acceleration(std::size_t i, const ParticleArena& arena,
                                           double G, double theta, double softening) const noexcept {
    if (pool_.empty()) return {0.0, 0.0, 0.0};
    return traverse_force(0, i, arena.pos(i), arena, G, theta * theta, softening * softening);
}

void BarnesHutOctree::compute_all_accelerations(ParticleArena& arena,
                                                double G, double theta, double softening) const noexcept {
    const std::size_t n = arena.count();
    if (pool_.empty() || n == 0) return;

    const double theta_sq = theta * theta;
    const double eps_sq = softening * softening;

    for (std::size_t i = 0; i < n; ++i) {
        Vec3 a = traverse_force(0, i, arena.pos(i), arena, G, theta_sq, eps_sq);
        arena.ax[i] = a.x;
        arena.ay[i] = a.y;
        arena.az[i] = a.z;
    }
}

} // namespace aether

