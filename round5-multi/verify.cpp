// Exact verifier for the three-edge drift certificate. No floating point.
// Each row below corresponds to an inequality in the certificate appendix.
// Input is native-endian signed 64-bit entries in units of 2^-40.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
using Z = int64_t;
using W = __int128_t;
using std::max;
constexpr int H=200, C=60, T=12;
constexpr Z Q=Z{1}<<40, eps=Z{1}<<20;
constexpr int count(int c) { return (c+1)*(c+2)/2-1; }
constexpr int N=count(C), K=count(T);
struct State {
    int c,l;
    int r() const { return c-l; }
    int d() const { return c+3; }
    State up() const { return {c+1,l+1}; }
    State down() const { return {c,l-1}; }
};
constexpr State first{1,1};
int index(State x, int cap) {
    if (x.c<1 || x.c>cap || x.l<0 || x.l>x.c) std::abort();
    return count(cap)-count(x.c)+x.l;
}
void require(bool ok, const char* msg) {
    if (!ok) {
        std::cerr << "REJECT " << msg << '\n';
        std::exit(1);
    }
}
std::vector<Z> read(int n, int sign) {
    std::vector<Z> v(n);
    require(std::fread(v.data(),sizeof(Z),v.size(),stdin)==v.size(), "short table");
    for (auto z:v)
        require(sign>0 ? (0<=z && z<=16*Q) : (-16*Q<=z && z<=0), "entry range");
    return v;
}
std::vector<Z> sites,edges,path,forked;
std::array<Z,N> gain{}; // Maximum positive increment over all representatives.

Z h(State x) {
    if (x.c>=H) return sites[0];
    return sites[index(x,H)];
}
int proj(State x) {
    return index({std::min(C,x.c),std::min(C,x.l)},C);
}
Z g(State x, State p) {
    return edges[proj(x)*N+proj(p)];
}
Z t(bool a_parent, State x, State a, State b) {
    if (x.c>T || a.c>T || b.c>T) return 0;
    int j=(index(x,T)*K+index(a,T))*K+index(b,T);
    return (a_parent ? path : forked)[j];
}

struct Check {
    int rows=0;
    Z worst=0;
    void operator()(W num, Z den, const char* msg) {
        require(den>0 && num<=W(eps)*den, msg);
        if (num>0) worst=max(worst,Z((num+den-1)/den));
        ++rows;
    }
    void report(const char* label) const {
        std::cout << "PASS " << label << " rows " << rows
                  << ", positive residual <= " << worst << "/2^40\n";
    }
};

void check_sites() {
    Check test;
    require(400*(Q-h(first))>=Q, "birth gap");
    std::cout << "PASS 1-h(1,1) = " << Q-h(first) << "/2^40 >= 1/400\n";
    for (int l=0; l<=H; ++l) require(sites[l]==sites[0], "site cap");
    for (int c=1; c<H; ++c) {
        for (int l=0; l<=c; ++l) {
            State x{c,l};
            Z inc=h(x.up())-h(x);
            gain[proj(x)]=max(gain[proj(x)],inc);
            W res=W(x.d())*(l*inc-h(x));
            if (l) res+=W(3*l)*(h(x.down())-h(x)+Q+g(first,x.down()));
            test(res,x.d(),"site");
        }
    }
    // For c>=H and l<=C use c=H. For l>C use 3*l/(c+3)<=3.
    for (int l=0; l<=C; ++l) {
        State x{H,l};
        W res=-W(x.d())*h(x);
        if (l) res+=W(3*l)*(Q+g(first,x.down()));
        test(res,x.d(),"site tail, small l");
    }
    test(3*(Q+g(first,{C,C}))-sites[0],1,"site tail, large l");
    test.report("site");
}

void check_edges() {
    Check test;
    for (int cx=1; cx<=C; ++cx) for (int lx=0; lx<=cx; ++lx)
    for (int cp=1; cp<=C; ++cp) for (int lp=0; lp<=cp; ++lp) {
        State x{cx,lx}, p{cp,lp};
        if (p.r()==0 && cp<C) continue;
        Z base=g(x,p), dx=g(x.up(),p)-base, dp=g(x,p.up())-base;
        require(dx<=0 && dp<=0,"edge monotonicity");
        Z mx=0,mp=0;
        if (lx) mx=g(x.down(),p)-base+t(true,x.down(),p,first);
        if (lp) mp=g(x,p.down())-base+t(false,p.down(),x,first);
        // From a saturated sender separately maximize the conversion and feed.
        auto from = [](State u, Z own, Z other) -> W {
            if (u.c==C) {
                own=max<Z>(0,own);
                other=max<Z>(0,other);
            }
            return 3*(W(u.l)*own+other);
        };
        Z den=x.d()*p.d();
        W res=W(den)*(lx*dx+lp*dp-base)
             +p.d()*from(x,mx,dp+gain[proj(p)])
             +x.d()*from(p,mp,dx+gain[proj(x)]);
        test(res,den,"edge drift");
    }
    test.report("edge");
}

void check_wedges(bool a_parent) {
    Check test;
    for (int cx=1; cx<=T; ++cx) for (int lx=0; lx<=cx; ++lx)
    for (int ca=1; ca<=T; ++ca) for (int la=0; la<=ca; ++la)
    for (int cb=1; cb<=T; ++cb) for (int lb=0; lb<=cb; ++lb) {
        State x{cx,lx}, a{ca,la}, b{cb,lb};
        if (x.r()<(a_parent?1:2) || (a_parent && a.r()<1)) continue;
        Z base=t(a_parent,x,a,b);
        if (!a_parent)
            require(base==t(false,x,b,a),"wedge symmetry");
        auto ga = [&](State s) { return a_parent ? g(s,a) : g(a,s); };
        Z ea=ga(x), eb=g(b,x);
        require(-2*x.r()*base<=ea+eb,"wedge funding");
        Z den=4*x.d()*a.d()*b.d();
        Z kx=3*den/x.d(), ka=3*den/a.d(), kb=3*den/b.d();
        W res=-W(den)*base + W(kb)*(ga(x.up())-ea) + W(ka)*(g(b,x.up())-eb);
        auto coord = [&](State u, Z k, Z in, int extra, auto eval) {
            Z delta=eval(u.up())-base;
            res+=W(u.l*den+in)*delta;
            if (u.l) res+=W(u.l*k)*(eval(u.down())-base);
            res+=W(3*extra*(den/4))*max<Z>(0,delta);
        };
        coord(x,kx,ka+kb,x.r()-1,[&](State v){return t(a_parent,v,a,b);});
        coord(a,ka,kx,a.r(),[&](State v){return t(a_parent,x,v,b);});
        coord(b,kb,kx,b.r(),[&](State v){return t(a_parent,x,a,v);});
        test(res,den,"wedge drift");
    }
    test.report(a_parent?"path":"fork");
}
} // namespace

int main() {
    sites=read(count(H),+1);
    edges=read(N*N,+1);
    path=read(K*K*K,-1);
    forked=read(K*K*K,-1);
    require(std::fgetc(stdin)==EOF && !std::ferror(stdin),"trailing data or read error");
    check_sites();
    check_edges();
    check_wedges(true);
    check_wedges(false);
    // At most one edge and 12*13/2 wedges per vertex, counting in total.
    require(Q>=2000*80*eps,"residual budget");
    std::cout << "PASS finite drift margin >= 1/500 per active vertex\n";
}
