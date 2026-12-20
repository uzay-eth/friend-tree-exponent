// Interval proof of the strict Lyapunov inequality in two.tex.
// Input boxes (J_*,K_*,scale,ratio) include the zero-scale face.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#ifdef NDEBUG
#error The assertions are part of the proof
#endif

using Int = std::int64_t;
constexpr Int S = 100000000;
struct I {
    Int l, h;
    I(Int whole=0) : l(whole*S), h(whole*S) {}
    I(Int low, Int high) : l(low), h(high) {}
    void clip(I y) { l = std::max(l,y.l); h = std::min(h,y.h); }
    bool empty() const { return l > h; }
};
I point(Int units) { return {units,units}; }
I p(Int per_mille) { return point((S/1000)*per_mille); }
I operator+(I x, I y) { return {x.l+y.l,x.h+y.h}; }
I operator-(I x, I y) { return {x.l-y.h,x.h-y.l}; }
Int down(Int x, Int y) { assert(y > 0); return x/y-(x < 0 && x%y != 0); }
Int up(Int x, Int y) { return -down(-x,y); }
I operator*(I x, I y) {
    Int a = x.l*y.l, b = x.l*y.h, c = x.h*y.l, d = x.h*y.h;
    return {down(std::min({a,b,c,d}),S),up(std::max({a,b,c,d}),S)};
}
I operator/(I x, I y) {
    assert(y.l > 0);
    return {down(x.l*S,x.l<0 ? y.l : y.h),up(x.h*S,x.h<0 ? y.h : y.l)};
}
I sq(I x) {
    I y = x*x;
    y.l = std::max<Int>(y.l,0);
    return y;
}
Int isqrt(Int x) {
    // Floating point only suggests an initial integer.
    assert(x >= 0);
    Int z = std::sqrt(double(x));
    while (z*z > x) --z;
    while ((z+1)*(z+1) <= x) ++z;
    assert(z >= 0 && z*z <= x && x < (z+1)*(z+1));
    return z;
}
I root(I x) {
    assert(x.l >= 0);
    return {isqrt(x.l*S),isqrt(x.h*S)+1};
}

// B is increasing in the reference mean. Return a single rational
// upper bound, constant on the box, to define an outer polygon.
I B(I mean, I sigma, I r, I affinity) {
    I m = point(mean.h);
    I c = 2*affinity*sigma+r*(m-sq(sigma)/m);
    if (r.h*sigma.h > affinity.l*m.l) {
        if (r.l == 0) return 1;
        Int g = up(m.l*S,r.l);
        if (r.l*sigma.l >= affinity.h*m.h) c = point(g);
        else c.h = std::max(c.h,g);
    }
    return point(std::min(c.h,S));
}

struct Box { std::array<I,4> x; };
struct Verification {
    int sign;
    bool degree_larger;
    long long nodes = 0;
    int depth = 0;

    bool valid(Box box) const {
        auto [J,K,L,t] = box.x;
        I Z = (root(sq(J)+4*K)-J)/2, A = (Z+J)/(1+Z), H = K/(1+Z);
        I u = degree_larger ? t : I(1), d = degree_larger ? I(sign) : t*sign;
        I z = Z+L*d;
        z.clip({p(360).l,S});
        if (z.empty()) return true;
        I r = L*u, a = root(1-sq(r));
        I lo = 0-B(J,p(196),r,a), hi = B(p(500)-J,p(196),r,a);
        I b = B(sign>0 ? 1-K : K,p(256),r,a);
        I c = B(K+p(750)*J,p(284),r,a);
        I cut = (b-c)/p(750);
        cut.clip({lo.l,hi.h});
        // Convex on each segment. At most three endpoint tests.
        for (int i = 0; i < 3; ++i) {
            if (i == 2 && (sign > 0 || cut.empty())) continue;
            I v = i == 0 ? lo : i == 1 ? hi : cut;
            Int worst = b.h;
            if (sign < 0) worst = std::min(worst,(c+p(750)*v).h);
            I j = J+r*v, w = (z+j)/(1+z);
            if (w.l <= 0) return false;
            I h = z*w, y = u*v;
            I P = sq(((z+A)*d+z*y)/((1+z)*(root(h)+root(H))));
            I Q = a*sq(((1-A)*d+y)/((1+z)*(root(w)+root(A))));
            I R = (H+h)*sq(u)/(1+a);
            I F = (P+Q-R)/2+p(750)*(d*sign*u*point(worst)-(z+Z+J)*sq(d)-z*d*y);
            if (F.h >= -S/100000) return false;
        }
        return true;
    }

    void visit(Box box, int level=0) {
        ++nodes;
        depth = std::max(depth,level);
        if (valid(box)) return;
        assert(level < 60);
        constexpr Int weights[] = {3,3,1,2};
        int which = -1;
        Int largest = 0;
        for (int i = 0; i < 4; ++i) {
            I x = box.x[i];
            Int score = (x.h-x.l)*weights[i];
            if (score > largest) { which = i; largest = score; }
        }
        assert(which >= 0 && box.x[which].h-box.x[which].l >= 2);
        Box other = box;
        Int mid = (box.x[which].l+box.x[which].h)/2;
        box.x[which].h = other.x[which].l = mid;
        visit(box,level+1);
        visit(other,level+1);
    }
};

int main() {
    for (int sign : {-1,1}) for (bool degree_larger : {false,true}) {
        Verification proof{sign,degree_larger};
        Box start;
        start.x = {I(p(190).l,p(300).h),I(p(380).l,p(615).h),
                   I(0,degree_larger ? p(600).h : S),I(0,S)};
        proof.visit(start);
        std::printf("PASS energy sign %+d scale %s: %lld boxes, depth %d\n",
                    sign,degree_larger ? "abs(z-Z)" : "r",proof.nodes,proof.depth);
    }
}
