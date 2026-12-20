// Untrusted numerical search. The independent integer verifier checks the
// rounded tables from their entries alone. No convergence assumption is used.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
using std::max;
using std::min;
using Table = std::vector<double>;
constexpr int C = 60, T = 12, H = 200;
constexpr int size(int c) { return c * (c + 3) / 2; }
constexpr int N = size(C), K = size(T), offset = N-K, newborn = N-1;
constexpr int id(int c, int l, int cap = C) {
    return size(cap) - size(c) + l;
}
int project(int c, int l) { return id(min(c,C), min(l,C)); }
int pair_id(int x, int p) { return x*N+p; }
int wedge_id(int x, int a, int b) {
    return ((x-offset)*K+(a-offset))*K+(b-offset);
}
struct State { int c, l, r, up, down; double k; };
State states[N];
Table g(N*N), make_a(N*N), make_b(N*N), gain(N), h(size(H));
Table A(K*K*K), B(K*K*K);

void sites() {
    double largest = 0;
    for (int l=0; l<=C; ++l)
        largest = max(largest, 1 + g[pair_id(newborn,l)]);
    double constant = 3*max(largest*C/(3+H), 1+g[pair_id(newborn,C)]);
    std::fill(gain.begin(), gain.end(), 0);
    for (int l=0; l<=H; ++l) h[id(H,l,H)] = constant;
    for (int c=H-1; c>=1; --c) {
        for (int l=0; l<=c; ++l) {
            double rate = 3.*l/(3+c), next = h[id(c+1,l+1,H)];
            double born = l ? h[id(c,l-1,H)]+1+g[pair_id(newborn,project(c,l-1))] : 0;
            double value = (l*next+rate*born)/(1+l+rate);
            h[id(c,l,H)] = value;
            int j = project(c,l);
            gain[j] = max(gain[j], next-value);
        }
    }
}

// Solve d*w = b + sum weight_i*(z_i-w)_+ at one wedge.
// After sorting the z_i the set of positive parts is an initial segment.
double upper(double b, double d, double u, double v, double w,
             double i, double j, double k) {
    using std::swap;
    if (u<v) { swap(u,v); swap(i,j); }
    if (v<w) { swap(v,w); swap(j,k); }
    if (u<v) { swap(u,v); swap(i,j); }
    if (u*d<=b) return b/d;
    b+=i*u; d+=i;
    if (v*d<=b) return b/d;
    b+=j*v; d+=j;
    if (w*d<=b) return b/d;
    return (b+k*w)/(d+k);
}

void wedges(bool path) {
    auto& t = path ? A : B;
    for (int x=offset; x<N; ++x) {
        auto X=states[x];
        if (X.r < (path ? 1 : 2)) continue;
        for (int a=offset; a<N; ++a) {
            auto Y=states[a];
            if (path && Y.r<1) continue;
            double ga = g[path ? pair_id(x,a) : pair_id(a,x)];
            double da = g[path ? pair_id(X.up,a) : pair_id(a,X.up)]-ga;
            for (int b=offset; b<N; ++b) {
                auto Z=states[b];
                double gb = g[pair_id(b,x)];
                double src = Z.k*da + Y.k*(g[pair_id(b,X.up)]-gb);
                double xp = X.c<T ? t[wedge_id(X.up,a,b)] : 0;
                double ap = Y.c<T ? t[wedge_id(x,Y.up,b)] : 0;
                double bp = Z.c<T ? t[wedge_id(x,a,Z.up)] : 0;
                double xn = X.l ? t[wedge_id(X.down,a,b)] : 0;
                double an = Y.l ? t[wedge_id(x,Y.down,b)] : 0;
                double bn = Z.l ? t[wedge_id(x,a,Z.down)] : 0;
                double rx=X.l+Y.k+Z.k, ra=Y.l+X.k, rb=Z.l+X.k;
                double cx=X.k*X.l, ca=Y.k*Y.l, cb=Z.k*Z.l;
                double base=src+rx*xp+ra*ap+rb*bp+cx*xn+ca*an+cb*bn;
                double denom=1+rx+ra+rb+cx+ca+cb;
                double w=upper(base,denom,xp,ap,bp,.75*(X.r-1),.75*Y.r,.75*Z.r);
                w=max(w,-.499*(ga+gb)/X.r);
                t[wedge_id(x,a,b)] = w;
                if (b==newborn) {
                    if (path) make_a[pair_id(x+1,a)] = w;
                    else make_b[pair_id(a,x+1)] = w;
                }
            }
        }
    }
}

double update_pair(int x, int p) {
    auto X=states[x], P=states[p];
    int j=pair_id(x,p);
    double xp=g[pair_id(X.up,p)], pp=g[pair_id(x,P.up)];
    double xm=(X.l ? g[pair_id(X.down,p)] : 0) + make_a[j];
    double pm=(P.l ? g[pair_id(x,P.down)] : 0) + make_b[j];
    double base=0, den=1;
    if (X.up!=x) { base+=X.l*xp; den+=X.l; }
    if (P.up!=p) { base+=P.l*pp; den+=P.l; }
    auto sender = [&](State s, double down, double across, double gain_at_target) {
        if (s.c<C) {
            base+=s.k*(s.l*down+across+gain_at_target);
            den+=s.k*(s.l+1);
        } else {
            if (down>g[j]) { base+=s.k*s.l*down; den+=s.k*s.l; }
            if (across+gain_at_target>g[j]) {
                base+=s.k*(across+gain_at_target);
                den+=s.k;
            }
        }
    };
    sender(X,xm,pp,gain[p]);
    sender(P,pm,xp,gain[x]);
    double value=base/den;
    if (X.up!=x) value=max(value,xp);
    if (P.up!=p) value=max(value,pp);
    double change=std::abs(g[j]-value);
    g[j]=value;
    return change;
}

void pairs() {
    // Only the saturated rows/columns have cyclic dependencies.
    for (int step=0; step<30; ++step) {
        double change=0;
        for (int x=C; x>=0; --x)
            for (int p=C; p>=0; --p) change=max(change,update_pair(x,p));
        if (change<1e-13) break;
    }
    for (int i=C+1; i<N; ++i) {
        for (int step=0; step<25; ++step) {
            double change=0;
            for (int j=C; j>=0; --j) {
                if (states[i].r) change=max(change,update_pair(j,i));
                change=max(change,update_pair(i,j));
            }
            if (change<1e-13) break;
        }
    }
    for (int x=C+1; x<N; ++x)
        for (int p=C+1; p<N; ++p) if (states[p].r) update_pair(x,p);
}

void emit(const Table& a) {
    std::vector<int64_t> entries;
    entries.reserve(a.size());
    for (double x : a) {
        if (!std::isfinite(x) || std::abs(x)>16) std::exit(2);
        entries.push_back(std::llround(x*(int64_t(1)<<40)));
    }
    if (std::fwrite(entries.data(), sizeof(int64_t), entries.size(), stdout)!=entries.size())
        std::exit(2);
}
} // namespace

int main() {
    for (int c=C; c>=1; --c)
        for (int l=0; l<=c; ++l)
            states[id(c,l)]={c,l,c-l,project(c+1,l+1),l ? project(c,l-1) : 0,3./(c+3)};
    for (int pass=0; pass<22; ++pass) {
        sites();
        wedges(true);
        wedges(false);
        pairs();
    }
    // Use one canonical order for a wedge whose two outer vertices are children.
    for (int x=offset; x<N; ++x)
        for (int a=offset; a<N; ++a)
            for (int b=a+1; b<N; ++b)
                B[wedge_id(x,b,a)] = B[wedge_id(x,a,b)];
    emit(h);
    emit(g);
    emit(A);
    emit(B);
    return std::fflush(stdout) ? 2 : 0;
}
