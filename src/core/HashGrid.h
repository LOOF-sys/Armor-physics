#pragma once
#include "MathUtil.h"
#include <cstdint>
#include <vector>

namespace ap {

// Spatial hash over particle positions. Cells are exact (a bucket can hold
// several cells; queries filter by the full cell key), so neighbour queries never
// return a particle twice.
class HashGrid {
public:
    // Particles with (flags[i] & skipMask) != 0 are left out.
    void build(const Vec3* pos, size_t n, float cellSize, const uint8_t* flags = nullptr, uint8_t skipMask = 0);
    void clear() { start_.clear(); items_.clear(); keys_.clear(); }
    bool empty() const { return start_.empty(); }
    float cellSize() const { return cell_; }

    // Calls f(j) for every particle j in the 27 cells around p.
    template <class F>
    void forEachNear(const Vec3& p, F&& f) const {
        if (start_.empty()) return;
        const int cx = coord(p.x), cy = coord(p.y), cz = coord(p.z);
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    const uint64_t key = pack(cx + dx, cy + dy, cz + dz);
                    const uint32_t b = bucket(key);
                    for (uint32_t s = start_[b], e = start_[b + 1]; s < e; ++s) {
                        const uint32_t j = items_[s];
                        if (keys_[j] == key) f(j);
                    }
                }
    }

private:
    static constexpr int kBias = 1 << 20;
    int coord(float v) const {
        float c = std::floor(v * inv_);
        c = clampf(c, float(-kBias + 2), float(kBias - 2));
        return (int)c;
    }
    static uint64_t pack(int x, int y, int z) {
        return (uint64_t(uint32_t(x + kBias)) << 42) | (uint64_t(uint32_t(y + kBias)) << 21) | uint64_t(uint32_t(z + kBias));
    }
    uint32_t bucket(uint64_t key) const {
        const uint64_t h = (key ^ (key >> 29)) * 0x9E3779B97F4A7C15ull;
        return uint32_t(h >> 32) & mask_;
    }

    float cell_ = 1.f, inv_ = 1.f;
    uint32_t mask_ = 0;
    std::vector<uint32_t> start_;   // bucket -> first item (size = buckets + 1)
    std::vector<uint32_t> items_;   // particle indices grouped by bucket
    std::vector<uint64_t> keys_;    // per particle cell key (UINT64_MAX = not inserted)
    std::vector<uint32_t> tmpBucket_;
};

} // namespace ap
