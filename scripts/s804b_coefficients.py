"""Independent arithmetic reconstruction in the frozen S6/S7 model.

Uses the shared exact Q(sqrt(5)) rotation inventory and archived dual.
CG path coefficients are built as signed square roots of rational
products. Causal transfers use the analytically derived dimension
ratio and identity weights. No FLINT or historical verifier import.
"""
from functools import lru_cache
from fractions import Fraction as F
import numpy as np
from s804b_dyadic import Ball,S,zeros,scalar,sqrt_q,matrix,from_binary64,exact_identity
from s804_integer_psd import require
from qclab.exact import rotations_icosahedron,binary_icosahedral_quaternions,quaternion_to_rotation

ORDERS=("AABB","ABAB","ABBA","BAAB","BABA","BBAA")
PAIRS=((0,0),(0,34),(3,3),(3,21),(11,5),(11,24),(19,14),(59,59))
SHIFT=F(-294628837633219,2**55)


@lru_cache(None)
def paths(n):
    require(1<=n<=10,"Invalid target spin count")
    pp=[(1,)]
    for k in range(1,n):
        pp=[p+(j,) for p in pp for j in (p[-1]-1,p[-1]+1) if j>=0]
    return {j:tuple(sorted(p for p in pp if p[-1]==j)) for j in sorted({p[-1] for p in pp})}


@lru_cache(None)
def cg(path,m):
    """row -> (sign, squared magnitude), both exact."""
    j=path[-1]
    if abs(m)>j or (j-m)%2:return {}
    if len(path)==1:return {0 if m==1 else 1:(1,F(1))}
    p=path[-2]
    if j==p+1:
        up,down,sign=F(p+m+1,2*(p+1)),F(p-m+1,2*(p+1)),1
    else:
        up,down,sign=F(p-m+1,2*(p+1)),F(p+m+1,2*(p+1)),-1
    out={}
    if up:
        for k,(s,v) in cg(path[:-1],m-1).items():out[2*k]=(s,v*up)
    if down:
        for k,(s,v) in cg(path[:-1],m+1).items():out[2*k+1]=(sign*s,v*down)
    return out


def packed(j):
    pp=paths(10)[j];m=len(pp)
    mask=sum(1<<(9-k) for k in range(0,10,2))
    out=[]
    for mz in range(-j,j+1,2):
        a=zeros(256,4*m);err=0
        for k,p in enumerate(pp):
            for row,(sgn,q) in cg(p,mz).items():
                v=sqrt_q(q)
                sign=sgn*(-1 if (row&mask).bit_count()%2 else 1)
                dest=row^mask
                slot=(dest>>1)&255
                ext=2*(dest>>9)+(dest&1)
                a.r[slot,ext*m+k]=sign*int(v.r)
                err=max(err,v.err)
        a.err=err
        out.append(a)
    return out


def q5(v):return scalar(v.a)+sqrt_q(5).scale(v.b)


def imag(v):return Ball(-v.i,v.r,v.err)


def channel(q):
    w,x,y,z=map(q5,q)
    u=matrix([[w-imag(z),-y-imag(x)],[y-imag(x),w+imag(z)]])
    v=u.T().reshape(4,1)
    return v.matmul(v.H()).scale(F(1,2))+exact_identity(4).scale(F(1,4))


def channels():
    lookup={quaternion_to_rotation(q):q for q in binary_icosahedral_quaternions()}
    rot=rotations_icosahedron()
    require(len(lookup)==60 and set(lookup)==set(rot),"Exact rotation inventory")
    return {i:channel(lookup[rot[i]]) for i in sorted({i for p in PAIRS for i in p})}


def switch_target(a,b):
    out=zeros(16);err=0
    for c in range(2):
      for d in range(2):
       for i in range(2):
        for o in range(2):
         for j in range(2):
          for p in range(2):
           v=scalar(0)
           for t in range(2):
            for u in range(2):
             ai,bi=(2*i+t,2*t+o) if c==0 else (2*t+o,2*i+t)
             aj,bj=(2*j+u,2*u+p) if d==0 else (2*u+p,2*j+u)
             v=v+a.take((ai,aj)).mul(b.take((bi,bj)))
           k,l=8*c+4*i+2*c+o,8*d+4*j+2*d+p
           out.r[k,l]=int(v.r);out.i[k,l]=int(v.i);err=max(err,v.err)
    out.err=err
    return out


def groups(n,j):
    parents=paths(n-1)
    out={}
    for k,p in enumerate(paths(n)[j]):
        out.setdefault(p[-2],[]).append((k,parents[p[-2]].index(p[:-1])))
    return out


def trace_adj(y,n,controls=1,final=False):
    nc=2**(controls-int(final));c=2**controls
    out={}
    for j,pp in paths(n).items():
        m=len(pp);a=zeros(c*m)
        for p,g in groups(n,j).items():
            mp=len(paths(n-1)[p]);src=[u*mp+k for u in range(nc) for _,k in g]
            v=y[p].take(np.ix_(src,src)).scale(F(j+1,p+1))
            for bit in range(2 if final else 1):
                dest=[((2*u+bit) if final else u)*m+k for u in range(nc) for k,_ in g]
                ix=np.ix_(dest,dest)
                a.r[ix]=v.r;a.i[ix]=v.i
            a.err=max(a.err,v.err)
        out[j]=a
    return out


def identity_adj(y,n):
    out={p:zeros(2*len(pp)) for p,pp in paths(n).items()}
    for j,pp in paths(n+1).items():
        m=len(pp)
        for p,g in groups(n+1,j).items():
            mp=len(paths(n)[p])
            src=[u*m+k for u in range(2) for k,_ in g]
            dest=[u*mp+k for u in range(2) for _,k in g]
            v=y[j].take(np.ix_(src,src));ix=np.ix_(dest,dest)
            a=out[p];a.r[ix]+=v.r;a.i[ix]+=v.i;a.err+=v.err
    return out


def combine(a,b,q=1):
    require(set(a)==set(b),"Sector inventory mismatch")
    return {j:a[j]+b[j].scale(q) for j in a}


def chain(z,o):
    g=z[""]
    for k in range(1,5):
        h=o[:k]
        r=combine(trace_adj(g,2*k),identity_adj(z[h],2*k),-1)
        g=combine(z[h],trace_adj(r,2*k+1),F(1,2))
    return trace_adj(g,10,2,True)


def slot(o,a,b):
    factors=[(a if c=="A" else b).T() for c in o]
    g=factors[0]
    for f in factors[1:]:g=g.kron(f)
    return g


def index(c,p):return 8*(c//2)+4*(p//2)+2*(c%2)+p%2


def link(fs,k,y,m):
    g=zeros(4*m)
    for f in fs:g=g+f.H().matmul(k.matmul(f))
    # axes (external-target pair, multiplicity pair)
    flat=Ball(g.r.reshape(4,m,4,m).transpose(0,2,1,3).reshape(16,m*m),
              g.i.reshape(4,m,4,m).transpose(0,2,1,3).reshape(16,m*m),g.err)
    entries=[[y.take((index(c,p),index(d,q))) for p in range(4) for q in range(4)]
             for c in range(4) for d in range(4)]
    v=matrix(entries).matmul(flat)
    return Ball(v.r.reshape(4,4,m,m).transpose(0,2,1,3).reshape(4*m,4*m),
                v.i.reshape(4,4,m,m).transpose(0,2,1,3).reshape(4*m,4*m),v.err)


def load_dual(path):
    import zipfile
    require(path.stat().st_size<=64*1024**2,"Oversized witness")
    with zipfile.ZipFile(path) as a:
        require(sum(i.file_size for i in a.infolist())<=128*1024**2,"Oversized archive")
    histories={o[:k] for o in ORDERS for k in range(5)}
    keys={f"dual_history_{h}_{j}" for h in histories for j in paths(2*len(h)+1)}
    keys.add("dual_switch")
    with np.load(path,allow_pickle=False) as a:
        require(set(a.files)==keys and len(a.files)==len(keys),"Wrong dual inventory")
        z={}
        for h in histories:
            z[h]={}
            for j,pp in paths(2*len(h)+1).items():
                v=a[f"dual_history_{h}_{j}"]
                require(v.shape==(2*len(pp),)*2,"Causal dual shape")
                z[h][j]=from_binary64(v).herm()
        v=a["dual_switch"]
        require(v.shape==(8,16,16),"Switch dual shape")
        y=tuple(from_binary64(x).herm() for x in v)
    return z,y


def rhs(z,y,ch):
    a=z[""][1]
    v=a.take(np.diag_indices(a.shape[0])).sum()
    for (i,j),b in zip(PAIRS,y):
        v=v+b.conj().mul(switch_target(ch[i],ch[j])).sum()
    return F(int(v.r)+v.err,S)


def sector(causal,fs,slots,y,j):
    a=causal
    m=len(paths(10)[j])
    for k,v in zip(slots,y):a=a+link(fs,k,v,m)
    return a.herm()-exact_identity(4*m).scale(SHIFT*(j+1))
