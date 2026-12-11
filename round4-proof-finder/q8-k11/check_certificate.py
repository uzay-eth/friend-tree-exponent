
# CERTIFICATE SCRIPT (pure Python, exact integers/rationals only, deterministic)
import sys, time, hashlib
from fractions import Fraction as Fr
from functools import lru_cache
from collections import defaultdict
from math import comb
t0=time.time()
def canon(d): return tuple(sorted((c,m) for c,m in d.items() if m>0))
@lru_cache(maxsize=None)
def variants(t):            # B+x for every class x of t, preorder
    d=dict(t); d[()]=d.get((),0)+1
    out=[canon(d)]
    for (c,m) in t:
        for cv in variants(c):
            d=dict(t); d[c]-=1; d[cv]=d.get(cv,0)+1
            out.append(canon(d))
    return tuple(out)
def struct(t):
    par=[-1]; mult=[1]; M=[1]; kids=[[]]
    def rec(node,pid):
        for (c,m) in node:
            par.append(pid); mult.append(m); M.append(M[pid]*m); kids.append([]); me=len(par)-1
            kids[pid].append(me); rec(c,me)
    rec(t,0)
    n=len(par); d=[1+sum(mult[k] for k in kids[i]) for i in range(n)]
    return par,mult,M,kids,d,n
@lru_cache(maxsize=None)
def data(t):                # exact S(B) and class rates rho_x = r0_x + I_x
    par,mult,M,kids,d,n=struct(t)
    v=[Fr(1,d[i]) for i in range(n)]; S=Fr(0)
    row=[Fr(0)]*n; row[0]=Fr(1); I=[Fr(0)]*n
    for i in range(1,12):
        v=[((v[par[x]] if x>0 else 0)+sum(mult[k]*v[k] for k in kids[x]))/d[x] for x in range(n)]
        if i%2==1 and i<=9: S+=v[0]
        if i<=9:
            nr=[Fr(0)]*n
            for x in range(n):
                if row[x]!=0:
                    q=row[x]/d[x]
                    if x>0: nr[par[x]]+=q
                    for k in kids[x]: nr[k]+=q*mult[k]
            row=nr
            if i%2==1: I=[I[x]+row[x] for x in range(n)]
    return S,tuple(M[x]*d[x]*v[x]+I[x] for x in range(n))
def polymul(p,q):
    r=[Fr(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for k,b in enumerate(q): r[i+k]+=a*b
    return r
def polyadd(p,q):
    n=max(len(p),len(q)); return [(p[i] if i<len(p) else 0)+(q[i] if i<len(q) else 0) for i in range(n)]
def bern_nonpos(c,T):       # exact: polynomial sum c_k a^k <= 0 on [0,T]
    n=len(c)-1
    cs=[c[k]*T**k for k in range(n+1)]
    b=[sum(Fr(comb(i,k),comb(n,k))*cs[k] for k in range(i+1)) for i in range(n+1)]
    def rec(b,depth):
        if max(b)<=0: return True
        if b[0]>0 or b[-1]>0 or depth>40: return False
        L=[b[0]]; R=[b[-1]]; cur=b
        while len(cur)>1:
            cur=[(cur[i]+cur[i+1])/2 for i in range(len(cur)-1)]
            L.append(cur[0]); R.append(cur[-1])
        return rec(L,depth+1) and rec(R[::-1],depth+1)
    return rec(b,0)
def ceilq(q,den): return Fr(-((-q.numerator*den)//q.denominator),den)
def certificate(BETA,J,THRden,label):
    # G table: endpoint formula rounded up, then every row verified exactly
    G={J:Fr(5)/BETA}; bumps=0
    for j in range(J-1,1,-1):
        t=Fr(j-1,j)
        e0=(4*t+(j-1)*G[j+1])/(BETA+j-1)
        e1=(sum(t**i for i in range(1,6))+j*t**6*G[j+1])/(BETA+j*t**6)
        g=ceilq(max(e0,e1),10**9)+Fr(1,10**9)
        while True:
            s=G[j+1]-g
            u=[[Fr(0),Fr(1)]]
            for p in range(5): u.append(polyadd([t,Fr(-1)],polymul([Fr(0),Fr(1)],u[-1])))
            P=[Fr(0)]
            for p in range(5): P=polyadd(P,u[p])
            P=polyadd(P,[x*j*s for x in u[5]]); P=polyadd(P,[-BETA*g])
            if s>=0 and bern_nonpos(P,t): break
            g+=Fr(1,10**6); bumps+=1
            if bumps>10**4: raise Exception('G fail')
        G[j]=g
    B0=(((),1),)
    assert data(B0)==(Fr(31,32),(Fr(1,32),Fr(31,32)+Fr(1,64)))
    # deterministic expansion set E: integer weights scaled by 2^40, rounded down
    SC=1<<40; thr=SC//THRden
    levels=defaultdict(dict); levels[2][B0]=SC
    E=[]; s=2
    while levels:
        cur=levels.pop(s,{})
        for t,w in cur.items():
            if w<thr: continue
            S,rho=data(t); den=BETA+sum(rho); E.append((s,t))
            for x,tv in enumerate(variants(t)):
                q=w*rho[x]/den
                levels[s+1][tv]=levels[s+1].get(tv,0)+q.numerator//q.denominator
        s+=1
    # exact backward recursion, rounded UP to 2^-60
    val={}; okle=True
    for s,t in sorted(E,key=lambda z:-z[0]):
        S,rho=data(t); num=S
        for x,tv in enumerate(variants(t)):
            u=val.get(tv)
            if u is None: u=G[min(1+sum(m for c,m in tv),J)]
            num+=rho[x]*u
        v=ceilq(num/(BETA+sum(rho)),1<<60); val[t]=v
        if v>G[min(1+sum(m for c,m in t),J)]: okle=False
    u0=val[B0]
    h=hashlib.sha256(repr(sorted(t for _,t in E)).encode()).hexdigest()
    print(label,'beta0',BETA,'J',J,'thr 1/%d'%THRden,'|E|',len(E),'max vertices',max(s for s,_ in E),'max classes',max(len(data(t)[1]) for _,t in E))
    print('   G rows verified (bumps %d)'%bumps,' G2,G3,G4 =',float(G[2]),float(G[3]),float(G[4]))
    print('   Ubar(B0) =',u0.numerator,'/ 2^60 =',float(u0),' <1:',u0<1,' DP<=G on E:',okle,' sha256(E)=',h[:16], ' t=',round(time.time()-t0,1))
    return u0
certificate(Fr(97,100),400,10000,'A')
certificate(Fr(99,100),40,3000,'B')
certificate(Fr(99,100),40,1000,'C')
