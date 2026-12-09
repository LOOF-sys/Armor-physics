#include "HashGrid.h"
#include "Parallel.h"

namespace ap {

void HashGrid::build(const Vec3* pos, size_t n, float cellSize, const uint8_t* flags, uint8_t skipMask) {
    cell_ = cellSize;
    inv_ = 1.f / cellSize;
    uint32_t buckets = 1024;
    while (buckets < 2 * n) buckets <<= 1;
    mask_ = buckets - 1;

    keys_.resize(n);
    tmpBucket_.resize(n);
    const uint32_t kNone = 0xFFFFFFFFu;
    parallelChunks((int)n, 4096, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (flags && (flags[i] & skipMask)) { keys_[i] = UINT64_MAX; tmpBucket_[i] = kNone; continue; }
            const uint64_t key = pack(coord(pos[i].x), coord(pos[i].y), coord(pos[i].z));
            keys_[i] = key;
            tmpBucket_[i] = bucket(key);
        }
    });

    start_.assign(size_t(buckets) + 1, 0);
    uint32_t count = 0;
    for (size_t i = 0; i < n; ++i)
        if (tmpBucket_[i] != kNone) { ++start_[tmpBucket_[i] + 1]; ++count; }
    for (uint32_t b = 0; b < buckets; ++b) start_[b + 1] += start_[b];
    items_.resize(count);
    std::vector<uint32_t> cursor(start_.begin(), start_.end() - 1);
    for (size_t i = 0; i < n; ++i)
        if (tmpBucket_[i] != kNone) items_[cursor[tmpBucket_[i]]++] = uint32_t(i);
}

} // namespace ap
