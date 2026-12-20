// The lower drift certificate works for every fixed m>=4. All arithmetic
// here, including the search, is integer. The verifier is a separate sweep.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {
using Z = int64_t;
using W = __int128_t;
constexpr int C=44, N=(C+1)*(C+2)/2;
constexpr Z S=Z{1}<<36, tol=Z{1}<<14; // in units 1/S
// Live states: c=1,...,C and l=0,...,c. Absent endpoint is index zero.
struct State { int c,l; int d() const { return c+4; } };
int id(int c,int l) {
    if (c>C || !c) return 0;
    if (c<1 || l<0 || l>c) std::abort();
    return N-(c+1)*(c+2)/2+1+l;
}
int up(int i);
std::array<State,N> state{};
std::array<Z,N> h{};
std::vector<Z> table(N*N);
int up(int i) { return i?id(state[i].c+1,state[i].l+1):0; }
int down(int i) { return state[i].l?i-1:0; }
Z& g(int i, int j) { return table[i*N+j]; }
void need(bool b, const char* msg) {
    if (!b) { std::cerr<<"REJECT "<<msg<<'\n'; std::exit(1); }
}
constexpr int o = N-1;
int outside(int i) { return state[i].c-state[i].l; }
constexpr int lo(int i) { return i?4:0; }

// Search an approximately stationary table with lambda=201/200.
// Choose the least ratio over the endpoints of each interval of rates.
void construct() {
    for (int i=1;i<N;++i) {
        auto x=state[i];
        Z born=x.l ? h[down(i)]+S+g(o,down(i)) : 0;
        W best=16*S;
        for (int num:{4,x.d()}) {
            W val=200*W(x.l)*(x.d()*h[up(i)]+num*born);
            Z den=201*x.d()+200*x.l*(x.d()+num);
            best=std::min(best,val/den);
        }
        need(best>=-16*S && best<=16*S,"search site magnitude");
        h[i]=Z(best);
    }
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        if ((j && !outside(j)) || (!i && !j)) continue;
        const auto x=state[i], y=state[j];
        int den0=x.d()*y.d();
        Z u=g(up(i),j),v=g(i,up(j)),p=g(down(i),j),q=g(i,down(j));
        Z a=h[up(i)]-h[i], b=h[up(j)]-h[j];
        W best=16*S;
        for (int ki:{lo(i),x.d()}) for (int kj:{lo(j),y.d()})
        for (int ri:{0,outside(i)}) for (int rj:{0,outside(j)}) {
            Z si=ki*y.d(), sj=kj*x.d();
            Z pi=den0*(x.l+ri)+(i?sj:0), pj=den0*(y.l+rj)+(j?si:0);
            Z mi=x.l*si, mj=y.l*sj;
            W val=W(pi)*u+W(pj)*v+W(mi)*p+W(mj)*q
                 +(i?W(sj)*a:0)+(j?W(si)*b:0);
            Z den=201*den0+200*(pi+pj+mi+mj);
            best=std::min(best,200*val/den);
        }
        need(best>=-16*S && best<=16*S,"search edge magnitude");
        g(i,j)=Z(best);
    }
}

void verify() {
    need(h[0]==0 && g(0,0)==0,"absent values");
    for (auto v:h) need(-16*S<=v && v<=16*S,"site range");
    for (auto v:table) need(-16*S<=v && v<=16*S,"edge range");
    need(100*(h[o]-S)>=S,"shift");
    need(2*g(o,0)>=-S,"starting value");
    std::cout<<"PASS h0(1,1)-1 = "<<h[o]-S<<"/2^36 >= 1/100\n"
             <<"PASS seed value = "<<S+g(o,0)<<"/2^36 >= 1/2\n";
    Z worst=0;
    int sites=0,edges=0;
    auto check = [&](W deficit,Z den,const char* where) {
        if (deficit>0) worst=std::max(worst,Z((deficit+den-1)/den));
        need(deficit<=W(tol)*den,where);
    };
    for (int i=1;i<N;++i) {
        auto x=state[i];
        for (int num:{4,x.d()}) {
            W d=W(x.d())*x.l*(h[up(i)]-h[i]);
            if (x.l) d+=W(num)*x.l*(h[down(i)]-h[i]+S+g(o,down(i)));
            check(W(201)*x.d()*h[i]-200*d,200*x.d(),"site drift");
            ++sites;
        }
    }
    std::cout<<"PASS "<<sites<<" site inequalities, deficit <= "<<worst<<"/2^36\n";
    worst=0;
    for (int i=0;i<N;++i) for (int j=0;j<N;++j) {
        if ((j && !outside(j)) || (!i && !j)) continue;
        State x=state[i], p=state[j];
        Z den=x.d()*p.d(), v=g(i,j);
        Z dx=i?g(up(i),j)-v:0, dp=j?g(i,up(j))-v:0;
        Z mx=x.l?g(down(i),j)-v:0, mp=p.l?g(i,down(j))-v:0;
        // Worst remaining feed is either absent or has the full rate c-l.
        W drift=W(den)*(x.l*dx+p.l*dp+std::min<Z>(0,outside(i)*dx)
                                     +std::min<Z>(0,outside(j)*dp));
        Z tx=x.l*mx+(j?dp+h[up(j)]-h[j]:0);
        Z tp=p.l*mp+(i?dx+h[up(i)]-h[i]:0);
        drift+=std::min(W(lo(i))*p.d()*tx,W(den)*tx)
              +std::min(W(lo(j))*x.d()*tp,W(den)*tp);
        check(W(201)*den*v-200*drift,200*den,"edge drift");
        ++edges;
    }
    std::cout<<"PASS "<<edges<<" robust edge inequalities, deficit <= "<<worst<<"/2^36\n";
    // At most C+1 edges incident to each live vertex.
    need(200*(C+2)*tol<=S,"residual budget");
    std::cout<<"PASS lower drift >= (201/200) V + M/200 for all m >= 4\n";
}
} // namespace

int main(int argc,char** argv) {
    for (int c=1;c<=C;++c) for (int l=0;l<=c;++l) state[id(c,l)]={c,l};
    need(id(1,1)==o,"state order");
    for (int pass=0;pass<24;++pass) construct();
    if (argc==2) {
        std::string arg=argv[1];
        if (arg=="--damage-site") h[id(7,4)]=15*S;
        else if (arg=="--damage-edge") g(id(4,3),id(5,2))=15*S;
        else if (arg=="--dump") {
            std::cout.write(reinterpret_cast<const char*>(h.data()),N*sizeof(Z));
            std::cout.write(reinterpret_cast<const char*>(table.data()),table.size()*sizeof(Z));
            return std::cout?0:1;
        } else return 2;
    }
    verify();
}
