// Reproduce the 500 connected G(176,256) instances, weights, and nested site sets.
// compile: c++ -std=c++17 -O3 -pthread src/generate.cpp -o generate
// run:     ./generate 500 3 > graphs.jsonl
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#ifndef OST_N
#define OST_N 176
#define OST_M 256
#endif
constexpr int N = OST_N, M = OST_M;
struct Stream {
    std::mt19937_64 generator;
    uint32_t next_high = 0;
    bool has_high = false;
    Stream(uint32_t id, uint32_t channel) {
        std::seed_seq seed{93912086u, 4u, id, channel};
        generator.seed(seed);
    }
    uint32_t word() {
        if (has_high) {
            has_high = false;
            return next_high;
        }
        const auto both = generator();
        next_high = static_cast<uint32_t>(both >> 32);
        has_high = true;
        return static_cast<uint32_t>(both);
    }
    uint32_t draw(uint32_t n) {
        // Rejection before interval reduction avoids modulo bias.
        const uint32_t threshold = (-n) % n;
        for (;;) {
            const uint64_t p = uint64_t(word()) * n;
            if (uint32_t(p) >= threshold) return uint32_t(p >> 32);
        }
    }
};

#include "permute.hpp"

std::string instance(int id) {
    Stream links(id, 0), weights(id, 1), sites(id, 2);
    std::vector<std::pair<int,int>> pairs;
    for (int a = 0; a < N; ++a)
        for (int b = a+1; b < N; ++b) pairs.emplace_back(a,b);
    std::vector<uint32_t> seen(pairs.size()), included(N);
    std::vector<int> pick(M), p(N), vertices(N);
    auto root = [&](int u) {
        while (p[u] != u) { p[u] = p[p[u]]; u = p[u]; }
        return u;
    };
    for (uint32_t attempt = 1;; ++attempt) {
        if (!attempt) throw std::runtime_error("graph trial counter overflow");
        int covered = 0, size = 0;
        // Stop only once no remaining choice can cover all the isolated vertices.
        while (size < M && 2*(M-size) >= N-covered) {
            const int q = links.draw(pairs.size());
            if (seen[q] == attempt) continue;
            seen[q] = attempt;
            pick[size++] = q;
            const auto [a,b] = pairs[q];
            covered += (included[a] != attempt) + (included[b] != attempt);
            included[a] = included[b] = attempt;
        }
        if (covered < N) continue;
        std::iota(p.begin(), p.end(), 0);
        int need = N-1;
        for (int q : pick) {
            const int a = root(pairs[q].first), b = root(pairs[q].second);
            if (a != b) { p[a] = b; if (--need == 0) break; }
        }
        if (!need) break;
    }
    std::ostringstream out;
    out << "{\"id\":" << id << ",\"n\":" << N << ",\"edges\":[";
    for (int j = 0; j < M; ++j) {
        auto [a,b] = pairs[pick[j]];
        out << (j ? ",":"") << '[' << a << ',' << b << ',' << 1+weights.draw(10) << ']';
    }
    // The first 36 positions were drawn in the initial graph study. Complete
    // that ordered sample with a shuffled copy of its sorted complement.
    std::iota(vertices.begin(), vertices.end(), 0);
    for (int j = 0; j < 36; ++j)
        std::swap(vertices[j], vertices[j + sites.draw(N-j)]);
    std::sort(vertices.begin()+36, vertices.end());
    Permutations extra(21812000u + id);
    extra.shuffle(vertices.data()+36, N-36);
    out << "],\"sites\":[";
    for (int j = 0; j < N; ++j) out << (j ? ",":"") << vertices[j];
    out << "]}";
    return out.str();
}

int main(int argc, char** argv) {
    const int count = argc > 1 ? std::stoi(argv[1]) : 500;
    const int jobs = argc > 2 ? std::stoi(argv[2]) : 2;
    const int offset = argc > 3 ? std::stoi(argv[3]) : 0;
    if (count < 1 || count > 500 || jobs < 1 || jobs > 32) return 2;
    std::vector<std::string> items(count);
    std::atomic<int> idx(0), done(0);
    auto work = [&]() {
        for (;;) {
            int i = idx++;
            if (i >= count) return;
            items[i] = instance(offset+i+1);
            const int d = ++done;
            if (d % 100 == 0) std::cerr << d << " / " << count << " graphs\n";
        }
    };
    std::vector<std::thread> team;
    for (int j = 0; j < jobs; ++j) team.emplace_back(work);
    for (auto& t : team) t.join();
    for (const auto& s : items) std::cout << s << '\n';
    return std::cout ? 0 : 1;
}
