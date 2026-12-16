#pragma once
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <limits>

static_assert(std::numeric_limits<int>::digits >= 31, "requires at least 32-bit int");

// Rows C=2X, feasible iff C:G >= 2. Arrays are column major. No floating-point
// operations. Any early return may overcount but never undercounts nonpositive
// scores. Inputs are k masks for each s in [0,256), bit l giving sign (-1)^s_l.
namespace qmean_direct {
using std::uint8_t;
using std::int64_t;
constexpr int unit = 1 << 24;
constexpr int limit = 8;
constexpr int nmax = 256 * limit;
struct Datum { uint8_t s, m, r; int lambda; };
struct SignTable {
    int v[256][8];
    SignTable() {
        for (int s=0;s<256;++s)
            for (int j=0;j<8;++j) v[s][j] = 1-2*((s>>j)&1);
    }
};
inline const SignTable &table() {
    static const SignTable t;
    return t;
}
inline int dot(const int *col, const int *signs) {
    int out = 0;
    for (int i=0;i<8;++i) out+=col[i]*signs[i];
    return out;
}
inline int eval(const int *H, const int *signs, unsigned m) {
    int out = 0;
    for (;m;m&=m-1) {
        int j=__builtin_ctz(m);
        out += signs[j]*dot(H+8*j,signs);
    }
    return out;
}
inline void update(int *H, const int *signs, unsigned m, int delta) {
    for (;m;m&=m-1) {
        int j=__builtin_ctz(m), w=delta*signs[j];
        for (int i=0;i<8;++i) H[8*j+i]+=w*signs[i];
    }
}
inline int64_t sq(int x) { return int64_t(x)*x; }

// If ||G-P||^2 <= gap, only scores <= sqrt(8*gap) can be nonpositive.
// Use the minimum and, when needed, enumerate the 128 different sign patterns.
inline int count(const int *H, int add, int64_t gap, int &neg) {
    neg=0;
    assert(gap>=0);
    const auto &t=table();
    int out=0;
    for(int j=0;j<8;++j) {
        const int *col=H+8*j;
        int lo=col[j]+add;
        for (int i=0;i<8;++i) if (i!=j) lo-=col[i]<0?-col[i]:col[i];
        if(lo>0 && sq(lo)>8*gap) continue;
        for (int s=0;s<128;++s) {
            int m=add+t.v[s][j]*dot(col,t.v[s]);
            if(m<=0 || sq(m)<=8*gap) out+=2;
            if(m<0 && sq(m)>8*gap) neg+=2;
        }
    }
    return out;
}
} // namespace qmean_direct

// See review/q101/screen-full.md for the proof, including integer bounds.
// If positive is supplied, it receives a lower bound on the strict error count.
inline int direct_upper(const std::uint8_t *masks, int k, int threshold,
                        int max_rounds=512, int *positive=nullptr) {
    using namespace qmean_direct;
    assert(k>=1 && k<=limit && max_rounds>=1);
    int H[64]={}, active[nmax], n=0;
    Datum rows[nmax];
    bool included[nmax]={};
    const auto &t=table();
    for (int u=0;u<256*k;++u) {
        uint8_t s=u/k, m=masks[u], r=__builtin_popcount(unsigned(m));
        assert(r>=2);
        rows[u]={s,m,r,0};
        if(r==2) { included[u]=true; active[n++]=u; }
    }
    int best=2048, mass=0, lower=0;
    for(int pass=1;pass<=max_rounds;++pass) {
        bool changed=false;
        for(int l=0;l<n;++l) {
            Datum &q=rows[active[l]];
            const int *signs=t.v[q.s];
            int resid=2*unit-eval(H,signs,q.m);
            int step=(resid+(resid>=0?4:-4)*q.r)/(8*q.r);
            step=std::max(step,-q.lambda);
            if(!step) continue;
            q.lambda+=step;
            mass+=step;
            update(H,signs,q.m,step);
            changed=true;
        }
        if(changed && pass<max_rounds && (pass<8 || (pass&(pass-1)))) continue;
        int add=0, old=n;
        for(int u=0;u<256*k;++u) {
            const Datum &q=rows[u];
            int violation=2*unit-eval(H,t.v[q.s],q.m);
            if(violation<=0) continue;
            add=std::max(add,(violation+q.r-1)/q.r);
            if(!included[u]) { included[u]=true; active[n++]=u; }
        }
        // H = sum lambda C, P=H+add*I feasible at scale unit.
        // gap = ||P||^2 - 4*sum lambda + ||H||^2 in scaled integer units.
        int64_t gap=-4LL*unit*mass;
        for(int i=0;i<64;++i)
            gap+=sq(H[i])+sq(H[i]+(i%9==0?add:0));
        int neg;
        best=std::min(best,count(H,add,gap,neg));
        lower=std::max(lower,neg);
        if(best<threshold || (!changed && old==n)) break;
    }
    if(positive) *positive=lower;
    return best;
}
