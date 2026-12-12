#ifndef AETHER_MATH3D_HPP
#define AETHER_MATH3D_HPP

#include <cmath>
#include <cstdint>

namespace aether {

struct Vec3 {
    double x{0.0};
    double y{0.0};
    double z{0.0};

    constexpr Vec3() = default;
    constexpr Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}

    constexpr Vec3 operator+(const Vec3& o) const noexcept { return {x + o.x, y + o.y, z + o.z}; }
    constexpr Vec3 operator-(const Vec3& o) const noexcept { return {x - o.x, y - o.y, z - o.z}; }
    constexpr Vec3 operator*(double s) const noexcept { return {x * s, y * s, z * s}; }
    constexpr Vec3 operator/(double s) const noexcept { return {x / s, y / s, z / s}; }

    constexpr Vec3& operator+=(const Vec3& o) noexcept { x += o.x; y += o.y; z += o.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& o) noexcept { x -= o.x; y -= o.y; z -= o.z; return *this; }
    constexpr Vec3& operator*=(double s) noexcept { x *= s; y *= s; z *= s; return *this; }

    constexpr double dot(const Vec3& o) const noexcept { return x * o.x + y * o.y + z * o.z; }
    constexpr Vec3 cross(const Vec3& o) const noexcept {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }

    constexpr double norm_sq() const noexcept { return x * x + y * y + z * z; }
    double norm() const noexcept { return std::sqrt(norm_sq()); }
};

struct Cube3D {
    Vec3 center{};
    double half_size{1.0};

    constexpr bool contains(const Vec3& p) const noexcept {
        return (p.x >= center.x - half_size && p.x <= center.x + half_size) &&
               (p.y >= center.y - half_size && p.y <= center.y + half_size) &&
               (p.z >= center.z - half_size && p.z <= center.z + half_size);
    }

    constexpr uint8_t octant_for(const Vec3& p) const noexcept {
        uint8_t idx = 0;
        if (p.x >= center.x) idx |= 1;
        if (p.y >= center.y) idx |= 2;
        if (p.z >= center.z) idx |= 4;
        return idx;
    }

    constexpr Cube3D sub_cube(uint8_t octant) const noexcept {
        double q = half_size * 0.5;
        Vec3 offset{
            (octant & 1) ? q : -q,
            (octant & 2) ? q : -q,
            (octant & 4) ? q : -q
        };
        return {center + offset, q};
    }
};

} // namespace aether

#endif // AETHER_MATH3D_HPP

