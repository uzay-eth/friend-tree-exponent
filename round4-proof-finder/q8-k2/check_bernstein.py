
import time, itertools
from fractions import Fraction as Fr
from math import comb, lcm
t0=time.time()
CC=[383,259,21,141,383,120,-400,-159,400,400]; DPS=[-400,-166,223,326,388,400]
def add(a,b,d):
    if d==0: return a+b
    return [(add(a[k],b[k],d-1) if (k<len(a) and k<len(b)) else (a[k] if k<len(a) else b[k])) for k in range(max(len(a),len(b)))]
def zero(d): return Fr(0) if d==0 else []
def mul(a,b,d):
    if d==0: return a*b
    if not a: return []
    return add([mul(a[0],x,d-1) for x in b],[zero(d-1)]+mul(a[1:],b,d),d)
def neg(a,d): return -a if d==0 else [neg(x,d-1) for x in a]
class Q5:
    def __init__(s,p): s.p=p
    def __add__(s,o): return Q5(add(s.p,c_(o).p,5))
    __radd__=__add__
    def __mul__(s,o): return Q5(mul(s.p,c_(o).p,5))
    __rmul__=__mul__
    def __neg__(s): return Q5(neg(s.p,5))
    def __sub__(s,o): return s+(-c_(o))
    def __rsub__(s,o): return c_(o)+(-s)
def c_(x): return x if isinstance(x,Q5) else Q5([[[[[Fr(x)]]]]])
vi=Q5([[],[[[[Fr(1)]]]]]); vl=Q5([[[],[[[Fr(1)]]]]]); vtau=Q5([[[[],[[Fr(1)]]]]]); vs=Q5([[[[[],[Fr(1)]]]]]); vt=Q5([[[[[Fr(0),Fr(1)]]]]])
def params(j):
    dps=[Fr(x,50) for x in DPS]; cum=[Fr(0)]
    for jj in range(5): cum.append(cum[-1]+(dps[jj]+dps[jj+1])/2*Fr(1,5))
    return Fr(353,50)+cum[j], dps[j], (dps[j+1]-dps[j])*5, Fr(j,5)
def build(j):
    c1,c2,c3,c4,c5,c6,c7,c8,c9,c10=[Fr(x,50) for x in CC]
    th=Fr(7,20); beta=Fr(-21,4); pj0,dj,sj,sig0=params(j)
    i,l,tau,s,t=vi,vl,vtau,vs,vt
    ib=1-i; L=l*ib; m=ib-L; A=L+m*tau
    h=s-sig0; pp=dj+h*sj; ps=pj0+h*dj+h*h*(sj/2)
    E=1+i; T=1+t
    G=c3+c8*i+c7*L+2*c5*A
    PL=c4+c9*i+2*c6*L+c7*A
    P=c1+c2*i+c3*A+c4*L+c5*(A*A)+c6*(L*L)+c7*(A*L)+c8*(i*A)+c9*(i*L)+c10*(i*i)
    uA=1-A; uL=1-L
    dP1=(-c2)*i+c3*uA+c4*uL+(2*c5)*(A*uA)+(2*c6)*(L*uL)+c7*(A*uL+L*uA)+c8*(i*uA-A*i)+c9*(i*uL-L*i)-(2*c10)*(i*i)
    dP2=c5*(i*(uA*uA))+c6*(i*(uL*uL))+c7*(i*(uA*uL))-c8*((i*i)*uA)-c9*((i*i)*uL)+c10*(i*(i*i))
    KN=E*dP1+dP2+(E*E)*(i*(P-pp))
    D1=ib*((-Fr(1,2))*G-PL+(c5/4+c6+c7/2)*i)
    f=1+ib*P
    E3=E*(E*E); T2=T*T
    baseN=E3*(A*(1+ps)+pp*(A*(1-s))-th*(f+ps)+L*(A*D1))+(s+A)*(i*KN)
    XN=T2*(baseN+E3*(m*((tau-t)*beta)))
    t2=t*t
    DtN=G*(t2*T)-c5*(i*(t2*t2))
    D2N=G*(t*((1-t)*T))-c5*(i*((t2*t)*(1-t)))
    mib=m*ib
    N1=XN-E3*(mib*(A*DtN))
    N2=N1-E3*(mib*D2N)
    N3=XN-E3*(mib*((A+1-t)*DtN))+T2*(m*((1-t)*KN))
    return [N1.p,N2.p,N3.p]
def smul(z,a,d): return z*a if d==0 else [smul(z,x,d-1) for x in a]
def hom(box,p,d):
    a,b,D0=box; G=[]; Yp=[1]
    for c in reversed(p):
        mulX=add([([] if d-1>0 else 0)]+[smul(a+b,x,d-1) for x in G],[smul(a,x,d-1) for x in G],d) if G else []
        G=add([smul(z,c,d-1) for z in Yp],mulX,d)
        Yp=[D0*((Yp[k-1] if k>0 else 0)+(Yp[k] if k<len(Yp) else 0)) for k in range(len(Yp)+1)]
    return G
MAXB=[0]
def check(p,boxes,d):
    if d==0:
        MAXB[0]=max(MAXB[0],abs(p).bit_length()); return p<=0
    return all(check(q,boxes[1:],d-1) for q in hom(boxes[0],p,d))
def toint(p,D,d):
    if d==0:
        x=p*D; assert x.denominator==1; return int(x)
    return [toint(x,D,d-1) for x in p]
def todict(p,d,pre=()):
    out={}
    if d==0:
        if p!=0: out[pre]=p
        return out
    for k,x in enumerate(p): out.update(todict(x,d-1,pre+(k,)))
    return out
# ----- boxes of Section 7.3, transcribed by the referee from the table -----
I0=(0,1,2); T0=(0,1,2)
def Qj(j): return [[I0,(0,1,1),(0,1,2),(j,1,5),T0]]
def mid3(lst): return [[I0,a,b,c,T0] for (a,b,c) in lst]
BOX={}
for c in (1,2,3): BOX[(c,0)]=Qj(0)
BOX[(1,1)]=Qj(1); BOX[(2,1)]=Qj(1)
BOX[(3,1)]=mid3([((1,1,2),(0,1,2),(1,1,5)),((0,1,2),(3,1,8),(1,1,5)),((0,1,2),(2,1,8),(1,1,5)),((0,1,2),(0,1,4),(1,1,5))])
BOX[(1,2)]=mid3([((1,1,2),(0,1,2),(2,1,5)),((0,1,2),(0,1,2),(2,1,5))])
BOX[(2,2)]=Qj(2)
BOX[(3,2)]=[[(0,1,2),(1,1,2),(0,1,2),(2,1,5),(0,1,2)],[(1,1,4),(0,1,2),(1,1,4),(2,1,5),(0,1,2)],[(0,1,4),(0,1,2),(3,1,8),(2,1,5),(0,1,2)],[(0,1,4),(0,1,2),(2,1,8),(5,1,10),(0,1,2)],[(0,1,4),(0,1,2),(5,1,16),(4,1,10),(0,1,2)],[(0,1,4),(0,1,2),(4,1,16),(4,1,10),(0,1,2)],[(0,1,2),(1,1,4),(0,1,4),(2,1,5),(0,1,2)],[(0,1,2),(0,1,4),(0,1,4),(2,1,5),(0,1,2)]]
BOX[(1,3)]=mid3([((1,1,2),(0,1,2),(3,1,5)),((0,1,2),(0,1,2),(3,1,5))])
BOX[(2,3)]=Qj(3)
BOX[(3,3)]=mid3([((1,1,2),(0,1,2),(3,1,5)),((0,1,2),(3,1,8),(3,1,5)),((0,1,2),(2,1,8),(3,1,5)),((0,1,2),(0,1,4),(3,1,5))])
BOX[(1,4)]=Qj(4); BOX[(2,4)]=Qj(4)
BOX[(3,4)]=mid3([((1,1,2),(0,1,2),(4,1,5)),((0,1,2),(1,1,4),(4,1,5)),((0,1,2),(0,1,4),(4,1,5))])
print('total boxes',sum(len(v) for v in BOX.values()))
# ----- coverage: exact, by common refinement grid -----
def iv(tr): a,b,D=tr; return (Fr(a,D),Fr(a+b,D))
def covers(boxes,j):
    target=[(Fr(0),Fr(1,2)),(Fr(0),Fr(1)),(Fr(0),Fr(1,2)),(Fr(j,5),Fr(j+1,5)),(Fr(0),Fr(1,2))]
    pts=[]
    for ax in range(5):
        s={target[ax][0],target[ax][1]}
        for bx in boxes:
            lo,hi=iv(bx[ax]); s|={lo,hi}
        s=sorted(x for x in s if target[ax][0]<=x<=target[ax][1])
        assert s[0]==target[ax][0] and s[-1]==target[ax][1]
        pts.append([( s[k]+s[k+1])/2 for k in range(len(s)-1)])
    for p in itertools.product(*pts):
        if not any(all(iv(bx[ax])[0]<=p[ax]<=iv(bx[ax])[1] for ax in range(5)) for bx in boxes): return False
    return True
# ----- referee's independent Bernstein: full tensor of uniform degree, matrix per axis -----
def Mmat(a,b,D0,n):
    return [[D0**(n-j)*sum(comb(j,p)*(a+b)**p*a**(j-p)*comb(n-j,k-p) for p in range(max(0,k-(n-j)),min(j,k)+1)) for j in range(n+1)] for k in range(n+1)]
def tensor_check(dct,box):
    degs=[max(k[ax] for k in dct) for ax in range(5)]
    cur=dict(dct)
    for ax in range(5):
        a,b,D0=box[ax]; n=degs[ax]; M=Mmat(a,b,D0,n)
        new={}
        for key,v in cur.items():
            j=key[ax]
            for k in range(n+1):
                mk=M[k][j]
                if mk:
                    kk=key[:ax]+(k,)+key[ax+1:]
                    new[kk]=new.get(kk,0)+mk*v
        cur=new
    mx=max(cur.values()) if cur else 0
    # all index tuples absent have coefficient 0 (<=0 ok)
    return mx<=0, mx, max(abs(v).bit_length() for v in cur.values())
allok=True
for j in range(5):
    polys=build(j)
    for c in (1,2,3):
        p=polys[c-1]; dct=todict(p,5)
        D=1
        for v in dct.values(): D=lcm(D,v.denominator)
        pint=toint(p,D,5); dint={k:int(v*D) for k,v in dct.items()}
        cov=covers(BOX[(c,j)],j)
        r1=[check(pint,bx,5) for bx in BOX[(c,j)]]
        r2=[tensor_check(dint,bx) for bx in BOX[(c,j)]]
        und=check(pint,Qj(j)[0],5); und2=tensor_check(dint,Qj(j)[0])[0]
        ok=cov and all(r1) and all(x[0] for x in r2)
        allok&=ok
        print(c,j,'D',D,'cover',cov,'manus',all(r1),'tensor',all(x[0] for x in r2),'undivided manus/tensor',und,und2,'bits',max(x[2] for x in r2),round(time.time()-t0,1),flush=True)
print('ALL',allok,'max bits manuscript checker',MAXB[0])
