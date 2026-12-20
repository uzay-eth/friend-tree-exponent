// The two Bellman bounds in two.tex. All units are rational.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error The assertions are part of the proof
#endif

using Int = std::int64_t;
using Wide = __int128_t;
constexpr Int Q = 1000000000;

Int upper(Wide a, Int b) {
    assert(a >= 0 && b > 0 && a <= Wide(b) * Q);
    return (a + b - 1) / b;
}

// A level contains l+m+n<=d-1. Dense indexing in total, l+m, l.
int index3(int l, int m, int n) {
    int s = l + m + n;
    return s*(s+1)*(s+2)/6 + (l+m)*(l+m+1)/2 + l;
}
int first(int d) { return (d-1)*d*(d+1)*(d+2)/24 - 1; }

struct Cell {
    int d, l, m, n;
    Int den, lo, hi, good, change;

    Cell(int d_, int l_, int m_, int n_) : d(d_), l(l_), m(m_), n(n_) {
        assert(2 <= d && d <= 90 && l >= 0 && m >= 0 && n >= 0 && l+m+n < d);
        den = 6000*d;
        lo = 3000*(2*l+m+n);
        hi = lo + 2000*(d-1-l-m-n);
        good = m*den/2;
        change = 3000*m*(d+1);
    }
    Int birth_min(Int k, int amin) const { return den*amin/1000 + k + good; }
    Int birth_max(Int k, int amax) const {
        return den*amax/1000 + (d-1)*(den-k) - n*den/4;
    }
};

// Positive rewards avoid any ambiguity about signed division.
Int payoff(int f, Int j, Int k, Int den) {
    Int t = 0;
    switch (f) {
        case 0: return upper(k*Q, den);
        case 1: return upper((den-k)*Q, den);
        case 2: return upper(j*Q, den);
        case 3: return upper((den-j)*Q, den);
        case 4: t = k - den/2; break;
        case 5: t = j - den/4; break;
        case 6: t = k + 3*j/4 - 13*den/20; break;
        default: assert(false);
    }
    return upper(Wide(t)*t*Q, den*den);
}

void stationary() {
    constexpr int D = 88;
    // At exit: k and k+3j/4 in [0,1], j in [0,1/(D+1)].
    const Int tail[] = {Q, Q, upper(Q,D+1), Q, Q/4, Q/16, 169*Q/400};
    const Int cap[] = {615000000, 620000000, 300000000, 810000000,
                       256*256*1000, 196*196*1000, 284*284*1000};
    for (int f = 0; f < 7; ++f) {
        std::vector<Int> next(index3(D+1,0,0), tail[f]), now(next.size());
        for (int d = D; d >= 2; --d) {
            for (int l = 0; l < d; ++l)
            for (int m = 0; m < d-l; ++m)
            for (int n = 0; n < d-l-m; ++n) {
                Cell s(d,l,m,n);
                Int v0 = next[index3(l+1,m,n)];
                Int v1 = l ? now[index3(l-1,m+1,n)] : 0;
                Int v2 = m ? now[index3(l,m-1,n)] : 0;
                Int v3 = m ? now[index3(l,m-1,n+1)] : 0;
                Int v4 = n ? now[index3(l,m,n-1)] : 0;
                Int best = 0;
                for (Int k : {s.lo,s.hi}) {
                    Int reward = payoff(f,6000,k,s.den);
                    Int num = l*k*v1 + (m*k+s.good)*v2 + s.change*v3 + n*k*v4;
                    Int sum = (l+m+n)*k + s.good + s.change;
                    for (Int root : {s.birth_min(k,460),s.birth_max(k,590)})
                    for (Int h : {245*s.den/1000,380*s.den/1000}) {
                        Int a = num + root*v0 + h*reward, b = sum + root + h;
                        // The endpoint n(k+1) beats nk exactly when v4 > a/b.
                        if (v4*b > a) { a += n*s.den*v4; b += n*s.den; }
                        assert(0 <= a && a <= Q*b && b <= (2*d+2)*s.den);
                        best = std::max(best,(a+b-1)/b);
                    }
                }
                now[index3(l,m,n)] = best;
            }
            now.swap(next);
        }
        Int value = next[index3(1,0,0)];
        assert(value < cap[f]);
        std::printf("PASS stationary reward %d <= %lld/%lld\n", f,
                    (long long)value,(long long)Q);
    }
}

// Lower envelope for a new active branch under any admissible input.
// The only quantity advanced at the boundary d=D+1 is the lower bound
// k_min * (1-1/L)^i. The Poisson mixture is k_min * exp(-age).
struct Row {
    int root, leaf, good_out, change, bad_out;
    Int low, high, small, large, good, move, l, m, n, dm, unit;
};
void ages(int D, int amin, int z100) {
    assert(D <= 44 && amin <= 250);
    int L = 2*D+1, M = first(D+1);
    std::vector<Row> rows(M);
    std::vector<Int> old(first(D+2)), fresh(old.size());
    for (int d = 2; d <= D+1; ++d)
    for (int l = 0; l < d; ++l)
    for (int m = 0; m < d-l; ++m)
    for (int n = 0; n < d-l-m; ++n) {
        Cell s(d,l,m,n);
        int base = first(d), id = base+index3(l,m,n);
        old[id] = Q*s.lo/s.den;
        if (d == D+1) continue;
        rows[id] = {
            first(d+1)+index3(l+1,m,n),
            l ? base+index3(l-1,m+1,n) : id,
            m ? base+index3(l,m-1,n) : id,
            m ? base+index3(l,m-1,n+1) : id,
            n ? base+index3(l,m,n-1) : id,
            s.lo,s.hi,s.birth_min(0,amin),s.birth_max(0,750),
            s.good,s.change,l,m,n,d-1,s.den
        };
        for (Int k : {s.lo,s.hi}) {
            assert(s.birth_min(k,amin) <= s.birth_max(k,750));
            assert(s.birth_max(k,750)+(l+m+n)*k+s.good+s.change+n*s.den <= L*s.den);
        }
    }
    std::vector<Int> minima;
    Int running = Q;
    for (int tick = 0; tick <= 14*L; ++tick) {
        running = std::min(running,old[index3(1,0,0)]);
        minima.push_back(running);
        if (tick == 14*L) break;
        for (int i = 0; i < M; ++i) {
            const Row &s = rows[i];
            Int v = old[i], a = old[s.root]-v, b = old[s.leaf]-v;
            Int c = old[s.good_out]-v, e = old[s.change]-v, f = old[s.bad_out]-v;
            // First take the adverse root and bad-child rates. The
            // remaining expression is affine in the unknown k.
            Int slope = s.l*b+s.m*c+s.n*f + (a>=0 ? a : -s.dm*a);
            Int total = v*(L*s.unit) + a*(a>=0 ? s.small : s.large)
                      + s.good*c + s.move*e + s.n*s.unit*std::min<Int>(0,f)
                      + slope*(slope>=0 ? s.low : s.high);
            assert(0 <= total && total <= Q*L*s.unit);
            fresh[i] = total/(L*s.unit);
        }
        for (int i = M; i < int(old.size()); ++i)
            fresh[i] = old[i]*(L-1)/L;
        old.swap(fresh);
    }
    // alpha = z (z + 1/2)/(1+z), z=z100/100.
    Int a = z100*(z100+50), b = 100*(100+z100);
    Int val = 0;
    for (auto it = minima.rbegin(); it != minima.rend(); ++it)
        val = (Wide(*it)+Wide(val)*L)*b/(L*b+a);
    assert(val > Q*(100+z100)/100);
    std::printf("PASS age D=%d A>=%d/1000 integral >= %lld/%lld > %d/100\n",
                D,amin,(long long)val,(long long)Q,100+z100);
}

int main() {
    stationary();
    ages(25,0,27);
    ages(32,210,34);
    ages(44,250,36);
}
