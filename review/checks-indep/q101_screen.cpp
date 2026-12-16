// Exact upper test for direct errors. Sampling and inequalities: ../q101/screen.md.
// g++ -std=c++17 -O3 -mavx2 q101_screen.cpp -o /tmp/q101_screen
// Usage: q101_screen k x_lo x_hi first_block n_blocks [seed_offset]
#include "q101_direct_upper.hpp"
#include <immintrin.h>
#include <charconv>
#include <cstring>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using u64 = std::uint64_t;
using byte = std::uint8_t;
constexpr int draws = 8192;
constexpr int scale = 1 << 20;
constexpr u64 scale2 = u64(scale) * scale;

u64 choose(int n, int k) {
    u64 answer = 1;
    for (int i = 0; i < k; ++i) answer = answer * (n-i) / (i+1);
    return answer;
}

// Uniform integer in [0,n). Reject the incomplete slice in each high-word bin.
struct Uniform {
    u64 n, remainder;
    explicit Uniform(u64 n) : n(n), remainder((-n) % n) {}
    u64 operator()(std::mt19937_64 &rng) const {
        for (;;) {
            __uint128_t z = __uint128_t(rng()) * n;
            if (u64(z) >= remainder) return u64(z >> 64);
        }
    }
};

struct HardCount {
    Uniform index;
    u64 cumulative[9];
    explicit HardCount(int k) : index(choose(225,k)) {
        u64 total = 0;
        for (int h = 0; h <= k; ++h)
            cumulative[h] = total += choose(16,h) * choose(209,k-h);
        assert(total == index.n);
    }
    int operator()(std::mt19937_64 &rng) const {
        u64 x = index(rng);
        int h = 0;
        while (x >= cumulative[h]) ++h;
        return h;
    }
};

struct Row {
    int weight;
    byte j, l, sign_j, sign_l;
};

byte sign_code(int s, int j) {
    // Sign vector of column j is s_j times the query signs.
    return byte((s >> j) & 1 ? s ^ 255 : s);
}

struct Sample {
    Row rows[256*8];
    byte count[256], masks[256*8];
    int n;
    void hard(std::mt19937_64 &rng, const HardCount &law, int k) {
        n = 0;
        for (int s = 0; s < 256; ++s) {
            int h = count[s] = byte(law(rng));
            unsigned used = 0;
            for (int d = 0; d < h; ++d) {
                unsigned a;
                do { a = rng() >> 60; } while (used & (1u << a));
                used |= 1u << a;
                byte j = a % 4, l = 4 + a / 4;
                masks[s*k+d] = (1u << j) + (1u << l);
                rows[n++] = {0,j,l,sign_code(s,j),sign_code(s,l)};
            }
        }
    }
    void complete(std::mt19937_64 &rng, int k) {
        for (int s = 0; s < 256; ++s) {
            byte *row = masks + s*k;
            for (int d = count[s]; d < k;) {
                unsigned a = rng() >> 56;
                if (a >= 225) continue;
                byte mask = 1 + a%15 + 16*(1 + a/15);
                if (__builtin_popcount(mask) == 2) continue;
                if (std::find(row+count[s], row+d, mask) == row+d) row[d++] = mask;
            }
        }
    }
};

__m256i signs[256];
void init_signs() {
    static_assert(sizeof(int) == 4);
    for (int s = 0; s < 256; ++s) {
        int v[8];
        for (int i = 0; i < 8; ++i) v[i] = 1 - 2*((s >> i) & 1);
        std::memcpy(&signs[s], v, sizeof v);
    }
}

int sum(__m256i v) {
    __m128i a = _mm_add_epi32(_mm256_extracti128_si256(v,1),
                              _mm256_castsi256_si128(v));
    a = _mm_add_epi32(a, _mm_srli_si128(a,8));
    a = _mm_add_epi32(a, _mm_srli_si128(a,4));
    return _mm_cvtsi128_si32(a);
}

// q = scale*I - sum weight_e C_e, where C_e = twice the training row.
// True proves c_F^+ < 2x, including all possible completions by non-hard rows.
bool screened(Sample &data, int x) {
    int identity[8][8] = {};
    for (int j = 0; j < 8; ++j) identity[j][j] = scale;
    __m256i q[8];
    std::memcpy(q, identity, sizeof q);
    const int r = x % 64;
    const int num = (x/64)*(64+r) + 2*r, den = 2*(64+r);
    for (int pass = 1; pass <= 16; ++pass) {
        for (int i = 0; i < data.n; ++i) {
            Row &e = data.rows[i];
            __m256i a = signs[e.sign_j], b = signs[e.sign_l];
            int score = sum(_mm256_add_epi32(_mm256_sign_epi32(q[e.j],a),
                                               _mm256_sign_epi32(q[e.l],b)));
            int step = std::max(-e.weight, score/16);
            if (step == 0) continue;
            e.weight += step;
            __m256i v = _mm256_set1_epi32(step);
            q[e.j] = _mm256_sub_epi32(q[e.j], _mm256_sign_epi32(v,a));
            q[e.l] = _mm256_sub_epi32(q[e.l], _mm256_sign_epi32(v,b));
        }
        if (pass & (pass-1)) continue;
        u64 sq = 0;
        int worst = 0;
        for (int j = 0; j < 8; ++j) {
            int col[8];
            std::memcpy(col, &q[j], sizeof col);
            int hi = col[j] - std::abs(col[j]);
            for (int v : col) {
                sq += std::int64_t(v)*v;
                hi += std::abs(v);
            }
            worst = std::max(worst, hi);
        }
        if (sq*den < scale2*num) return true;
        int gap = 2*scale - worst;
        if (gap > 0 && 8*sq < u64(gap)*gap) return true;
    }
    return false;
}

void run(int k, int lo, int hi, u64 block, u64 seed) {
    std::mt19937_64 rng(seed);
    Uniform threshold(hi-lo+1);
    HardCount law(k);
    Sample sample;
    int hard = 0, fallback = 0, positive = 0, unknown = 0;
    for (int i = 0; i < draws; ++i) {
        int x = lo + int(threshold(rng));
        sample.hard(rng,law,k);
        if (screened(sample,x)) {
            ++hard;
            continue;
        }
        sample.complete(rng,k);
        int lower = 0;
        int upper = direct_upper(sample.masks,k,2*x,4096,&lower);
        assert(lower <= upper);
        if (upper < 2*x) ++fallback;
        else if (lower >= 2*x) ++positive;
        else ++unknown;
    }
    std::cout << k << ',' << lo << ',' << hi << ',' << block << ',' << seed
              << ',' << draws << ',' << hard << ',' << fallback
              << ',' << unknown << ',' << positive << std::endl;
}

u64 number(const char *s) {
    const char *end = s + std::strlen(s);
    u64 result;
    auto parse = std::from_chars(s,end,result);
    if (parse.ec != std::errc() || parse.ptr != end)
        throw std::invalid_argument("expected unsigned decimal integer");
    return result;
}
} // namespace

int main(int argc, char **argv) try {
    if (argc != 6 && argc != 7)
        throw std::invalid_argument("usage: q101_screen k lo hi first_block n_blocks [seed_offset]");
    const u64 k = number(argv[1]), lo = number(argv[2]), hi = number(argv[3]);
    const u64 first = number(argv[4]), count = number(argv[5]);
    const u64 offset = argc == 7 ? number(argv[6]) : 0;
    const u64 capacity = u64(1) << 32;
    if (k < 1 || k > 8 || lo < 1 || lo > hi || hi > 512 ||
        first >= capacity || count == 0 || count > capacity-first)
        throw std::invalid_argument("out of range");
    const u64 code = ((k-1)*512 + lo-1)*512 + hi-1;
    const u64 base = 0x5101000000000000ULL + (code << 32);
    if (offset > UINT64_MAX-base-(first+count-1))
        throw std::invalid_argument("seed overflow");
    init_signs();
    for (u64 block = first; block < first + count; ++block)
        run(int(k),int(lo),int(hi),block,base+block+offset);
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
