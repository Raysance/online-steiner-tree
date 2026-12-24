#pragma once
#include <cstdint>
#include <utility>

// Mulberry32. All arithmetic wraps at 32 bits. Reuse the current permutation
// after each run, including the first site in every Fisher-Yates shuffle.
struct Permutations {
    uint32_t state;
    explicit Permutations(uint32_t seed) : state(seed) {}
    uint32_t draw(uint32_t n) {
        const uint64_t limit = (1ULL<<32) - (1ULL<<32) % n;
        for (;;) {
            const uint32_t x = (state += 0x6D2B79F5u);
            uint32_t y = (x ^ (x>>15)) * (x|1u);
            y ^= y + ((y ^ (y>>7)) * (y|61u));
            const uint32_t v = y ^ (y>>14);
            if (v < limit) return v % n;
        }
    }
    void shuffle(int* data, int n) {
        for (int j=n; j>1; --j) std::swap(data[j-1],data[draw(j)]);
    }
};
