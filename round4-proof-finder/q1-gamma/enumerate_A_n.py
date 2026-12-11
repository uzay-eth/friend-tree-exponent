
import sys, time
from fractions import Fraction as F
from math import comb
sys.setrecursionlimit(10000)
t0=time.time()
# rooted representation: tree as nested canonical string built from center; use adjacency lists
def canon(adj):
    n=len(adj)
    d=[len(a) for a in adj]
    layer=[i for i in range(n) if d[i]<=1]
    rem=n
    while rem>2:
        rem-=len(layer)
        new=[]
        for u in layer:
            for w in adj[u]:
                d[w]-=1
                if d[w]==1: new.append(w)
        layer=new
    def enc(u,p):
        ch=[enc(w,u) for w in adj[u] if w!=p]
        ch.sort()
        return '('+''.join(ch)+')'
    if len(layer)==1:
        return enc(layer[0],-1)
    a,b=layer
    ea=enc(a,b); eb=enc(b,a)
    if ea<eb: ea,eb=eb,ea
    return '2'+ea+eb
def colors(adj):
    n=len(adj); col=[0]*n; col[0]=1; st=[0]
    while st:
        u=st.pop()
        for w in adj[u]:
            if col[w]==0: col[w]=-col[u]; st.append(w)
    return col
def polyP(adj,col):
    p=[F(1)]
    for v,a in enumerate(adj):
        for j in range(1,len(a)):
            c=F(col[v],j)
            newp=[F(0)]*(len(p)+1)
            for i,x in enumerate(p):
                newp[i]+=x; newp[i+1]+=x*c
            p=newp
    return p
def toq(pz):
    m=(len(pz)+1)//2
    res=[F(0)]*m
    for k in range(m):
        e=pz[2*k] if 2*k<len(pz) else 0
        for i in range(k+1):
            res[i]+=e*comb(k,i)*(-1)**i
    return res
cur={canon([[1],[0]]):(F(1),[[1],[0]])}
res={}
NMAX=18
for n in range(2,NMAX+1):
    if n>=3:
        tot=[F(0)]*(n)
        for key,(pr,adj) in cur.items():
            C=sum(1 for a in adj if len(a)>=2)
            p1=polyP(adj,colors(adj))
            w=pr*C
            for i in range(0,len(p1),2):
                tot[i]+=w*p1[i]
        A=toq(tot[:n-1])
        while A and A[-1]==0: A.pop()
        res[n]=A
    if n==NMAX: break
    nxt={}
    for key,(pr,adj) in cur.items():
        nn=len(adj)
        deg=[len(a) for a in adj]
        inv=[F(1,x) for x in deg]
        for u in range(nn):
            w=sum(inv[v] for v in adj[u])/nn*pr
            adj[u].append(nn); adj.append([u])
            k=canon(adj)
            if k in nxt:
                nxt[k][0]+=w
            else:
                nxt[k]=[w,[list(a) for a in adj]]
            adj.pop(); adj[u].pop()
    cur=nxt
    print(n+1,len(cur),round(time.time()-t0,1),flush=True)
import sympy as sp
q=sp.symbols('q')
prev=None
for n in sorted(res):
    A=res[n]
    poly=sp.Poly([sp.Rational(c.numerator,c.denominator) for c in reversed(A)],q)
    nr=sp.Poly(poly,q).count_roots() if poly.degree()>0 else 0
    rts=[sp.N(r,12) for r in sp.real_roots(poly)] if poly.degree()>0 else []
    print(n,'deg',poly.degree(),'realroots',nr,'min coeff>0',all(c>0 for c in A),[float(c) for c in A])
    print('   roots',rts)
print('A16=',[str(c) for c in res.get(16,[])])
print('A17=',[str(c) for c in res.get(17,[])])
