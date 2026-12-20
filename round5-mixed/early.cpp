// Exact Volterra bounds for transition.tex. No floating-point operations.
// Run with the band index (0 through 19). The output is read by verify.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

using U = uint64_t;
using Wide = __uint128_t;
using Vec = std::vector<U>;
using Matrix = std::vector<Vec>;
constexpr int SHIFT = 48;
constexpr U F = U(1) << SHIFT;
constexpr int AGE = 300, RES = 640, ANG = 22;
constexpr int RANK[] = {1, 2, 3, 5, 8, 13, 22, 36};
constexpr int G = sizeof(RANK) / sizeof(*RANK), J = RANK[G-1] - 1;
constexpr int CUT[] = {0, 70000, 100000, 120000, 140000, 155000, 170000, 182000,
   190000, 197000, 202000, 206000, 209000, 211000, 213000, 214500,
   215500, 216200, 216700, 217000, 217234};
constexpr int BANDS = sizeof(CUT) / sizeof(*CUT) - 1;
void need(bool b, const char* msg) {
    if (!b) throw std::runtime_error(msg);
}
U shr(Wide x) {
    need((x >> SHIFT) <= UINT64_MAX, "product overflow");
    return U(x >> SHIFT);
}
U down(U x, U y) { return shr(Wide(x) * y); }
U up(U x, U y) { return shr(Wide(x) * y + F - 1); }
U ratio(U n, U d, bool ceil = false) {
    need(d != 0, "zero divisor");
    Wide r = (Wide(n)*F + (ceil ? d-1 : 0)) / d;
    need(r <= UINT64_MAX, "ratio overflow");
    return U(r);
}
U pos(U x, U y) { return x > y ? x-y : 0; }
U add(U x, U y) {
    need(x <= UINT64_MAX-y, "sum overflow");
    return x+y;
}
U root(U x) {
    U a = 0, b = F;
    while (Wide(b)*b < Wide(x)*F) b *= 2;
    while (a+1 < b) {
        U m = (a+b)/2;
        if (Wide(m)*m < Wide(x)*F) a=m; else b=m;
    }
    return x ? b : 0;
}
struct Interval { U lo, hi; };
// Enclose exp(-x). The odd Taylor polynomial is below and the even one
// above. Restrict to x/64 <= 5/8, then square six times.
Interval exponential(U x) {
    if (x == 0) return {F, F};
    if (x >= 40*F) return {0, 1};  // (8/3)^40 > 2^48
    U a = x/64, b = (x+63)/64;
    U l = F-b/16-1, h=F;
    for (int i=15; i>=1; --i) {
        U low = F - (up(b,h)+i-1)/i;
        h = F - down(a,l)/i;
        l = low;
    }
    for (int j=0; j<6; ++j) {
        l=down(l,l);
        h=up(h,h);
    }
    return {l,h};
}
// -log(1-x) for x<=1/2. The tail after 60 terms is below one unit.
Interval series(U x) {
    need(x<=F/2,"log range");
    U l=0,h=0;
    for (int j=60; j>=1; --j) {
        l=down(x,l+F/j);
        h=up(x,h+(F+j-1)/j);
    }
    return {l,h+1};
}
// Integral of -log(1-y) over [0,x].
Interval log_int(U x) {
    if (x==F) return {F,F};
    U z=F-x,t=z, n=0;
    while (t<F/2) {t*=2; ++n;}
    static const Interval log2 = series(F/2);
    Interval p=series(F-t);
    return {pos(x,up(z,p.hi+n*log2.hi)),pos(x,down(z,p.lo+n*log2.lo))};
}
// A support bound on the standard deviation for ages >= t.
// Normalize Poisson weights by the modal mass. To lower-bound the
// denominator it suffices to retain just the terms through 2*m+50.
U deviation(U t) {
    if (t<=F) return F/2;
    int m=int(t/F);
    U twice=ratio(F,t);
    U c=(twice+2)/2;
    U l=F,h=F,sum=F,top=0;
    for(int j=m;j>0;--j) {
        l=down(l,ratio(U(j)*F,t));
        h=up(h,ratio(U(j)*F,t,true));
        sum=add(sum,l);
        U b=(F+j-1)/j;
        top=add(top,up(h,up(b,pos(b,twice))));
    }
    l=F;
    for(int j=m+1;j<=2*m+50;++j) {
        l=down(l,t/j);
        sum=add(sum,l);
    }
    return std::min(F/2,root(add(up(c,c),ratio(top,sum,true))));
}
// Convolution weights from a step function specified by its primitives at
// all breakpoints. The partial primitive is evaluated to within one unit.
struct Grid {
    Vec t{0},x{0},area,weight;
    Grid() {
        while(t.back()<AGE*F) t.push_back(std::min(AGE*F,t.back()+(t.back()+F)/RES));
        x.push_back(F/(AGE*200));
        while(x.back()<F) x.push_back(std::min(F,x.back()+x.back()/ANG));
        need(t.size()<8192 && x.size()<512,"grid");
        for(size_t l=1;l<x.size();++l) {
            area.push_back(x[l]-x[l-1]);
            auto a=log_int(x[l-1]),b=log_int(x[l]);
            need(b.hi>=a.lo,"log weights");
            weight.push_back(b.hi-a.lo);
        }
    }
    Vec weights(int i,const Vec& cum,bool upper) const {
        Vec w(i+1);
        int j=i;
        U prev=cum[i];
        for(int l=1;l<=i;++l) {
            U r=t[i]-t[l];
            while(j>1 && r<t[j-1]) --j;
            need(t[j-1]<=r && r<=t[j] && cum[j]>=cum[j-1],"weight index");
            U val=cum[j-1]+U(Wide(cum[j]-cum[j-1])*(r-t[j-1])/(t[j]-t[j-1]));
            need(prev>=val,"negative weight");
            w[l]=upper?prev-val+1:pos(prev-val,1);
            need(w[l]<=F,"weight overflow");
            prev=val;
        }
        return w;
    }
};
// Each product is at most 2^48 * (2^64-1). There are fewer than
// 8192 summands, so even before rounding the result fits 128 bits.
U dot(const Vec& w,const Vec& v,int n,int shift,bool upper) {
    Wide sum=upper?F-1:0;
    for(int j=1;j<=n;++j) sum+=Wide(w[j])*v[j-shift];
    return shr(sum);
}
struct Entry {
    U k, upper_m, lower_Y, upper_Y, second, inverse, solitary;
};
void output(const Entry& e,U t) {
    for(U v:{t,e.k,e.upper_m,e.lower_Y,e.upper_Y,e.second,e.inverse,e.solitary})
        std::printf("%llu ",static_cast<unsigned long long>(v));
    std::puts("");
}

void solve(int band) {
    const Grid grid;
    const auto& t=grid.t;
    const auto& x=grid.x;
    int n=int(t.size()), X=int(x.size())-1;
    U q=ratio(CUT[band+1],1000000,true),ql=ratio(CUT[band],1000000);
    need(q<F/4,"rate range");
    std::printf("walk-mix-v1 %d %d %d %d %d %d\n",CUT[band],CUT[band+1],
        SHIFT,RES,ANG,n);
    Vec m(n,F),low(n,F),Y(n),Ylow(n),K(n),sig(n),H(X),single(X+1);
    Matrix hu(X,Vec(n)),he(X+1,Vec(n));
    Matrix kg(G,Vec(n));
    std::vector<Matrix> L(G,Matrix(X+1,Vec(n)));
    Matrix P(X+1,Vec(J+1,F));
    for(int j=0;j<=X;++j) {
        he[j][0]=x[j];
        for(auto& g:L) g[j][0]=x[j];
        if(j<X) hu[j][0]=(x[j]+x[j+1]+1)/2;
    }
    U k=q;
    output({q,F,0,0,F,F,F},0);
    for(int i=1;i<n;++i) {
        U dt=t[i]-t[i-1];
        need(dt<=F/2,"Poisson series range");
        K[i]=add(K[i-1],up(dt,k));
        sig[i]=add(sig[i-1],up(dt,deviation(t[i-1])));
        Vec w=grid.weights(i,K,true), sw=grid.weights(i,sig,true);
        Vec w0=grid.weights(i,K,false);
        need(w[i]<F/4,"self weight");
        m[i]=ratio(add(F,dot(w,m,i-1,0,true)),F-w[i],true);
        low[i]=add(F,dot(w0,low,i,1,false));
        Y[i]=add(Y[i-1],up(dt,m[i]));
        Ylow[i]=add(Ylow[i-1],down(dt,low[i-1]));
        auto update=[&](U point,Vec& profile) {
            U a=dot(w,profile,i-1,0,true);
            U v=down(F-point,exponential(a).lo);
            U r=std::min({F,up(point,m[i]),ratio(F-v,F-up(v,w[i]),true)});
            for(int j=0;j<3;++j) r=F-down(v,exponential(up(w[i],r)).lo);
            profile[i]=r;
        };
        Vec inv(G);
        for(int l=0;l<X;++l) {
            update((x[l]+x[l+1]+1)/2,hu[l]);
            H[l]=add(H[l],up(dt,hu[l][i]));
            for(int j=0;j<G;++j) {
                U rate=F+(q+RANK[j])/(1+RANK[j]);
                inv[j]=add(inv[j],down(grid.area[l],exponential(up(rate,H[l])).lo));
            }
        }
        Matrix ww;
        for(int j=0;j<G;++j) {
            kg[j][i]=add(kg[j][i-1],down(dt,inv[j]));
            ww.push_back(grid.weights(i,kg[j],false));
        }
        // Poisson weights through order 15. The total omitted probability is
        // at most (1/2)^16/16!, smaller than one fixed-point unit.
        std::array<U,16> pr{};
        pr[0]=exponential(dt).hi;
        for(int j=1;j<16;++j) pr[j]=(up(pr[j-1],dt)+j-1)/j;
        U mean=0,m2=0,tail=0,last=0,last_tail=0;
        for(int l=0;l<=X;++l) {
            update(x[l],he[l]);
            U v=up(ql,dot(sw,he[l],i,0,true));
            U variance=(up(v,v)+1)/2;
            std::array<U,J+2> psi{};
            for(int j=0;j<G;++j) {
                auto& profile=L[j][l];
                U a=down(ql,dot(ww[j],profile,i,1,false));
                U e=add(exponential(a).hi,variance);
                profile[i]=std::max(profile[i-1],pos(F,up(F-x[l],e)));
                int until=j+1==G?J+2:RANK[j+1];
                for(int r=RANK[j];r<until;++r) psi[r]=F-profile[i-1];
            }
            Vec& f=P[l];
            for(int j=0;j<J;++j) {
                U prod=F;
                Wide val=Wide(pr[0])*f[j];
                for(int r=1;r<16;++r) {
                    prod=up(prod,psi[std::min(j+r,J+1)]);
                    val+=Wide(pr[r])*up(prod,f[std::min(j+r,J)]);
                }
                f[j]=std::min(F,shr(val+F-1)+1);
            }
            f[J]=up(f[J],exponential(down(dt,F-psi[J+1])).hi);
            single[l]=add(single[l],down(dt,L[0][l][i-1]));
            U sol=exponential(single[l]).hi;
            if(l) {
                U mid=(last+f[0]+1)/2;
                mean=add(mean,up(grid.area[l-1],mid));
                m2=add(m2,up(grid.weight[l-1],mid));
                tail=add(tail,up(grid.weight[l-1],(last_tail+sol+1)/2));
            }
            last=f[0];
            last_tail=sol;
        }
        k=std::min(k,up(q,mean));
        output({k,m[i],Ylow[i],Y[i],std::min(m2,F),inv[0],std::min(tail,F)},t[i]);
    }
}

int main(int argc,char** argv) {
    try {
        need(argc==2,"usage: early BAND");
        std::size_t used=0;
        int band=std::stoi(argv[1],&used);
        need(used==std::string(argv[1]).size() && band>=0 && band<BANDS,"bad band");
        solve(band);
    } catch(const std::exception& e) {
        std::fprintf(stderr,"FAIL %s\n",e.what());
        return 1;
    }
}
