"""Exact symbolic audit for the fixed half-depolarized unitary promise."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path


def require(ok,msg):
    if not ok:raise ValueError(msg)


def add(*polys):
    out={}
    for p in polys:
        for k,v in p.items():out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}


def scale(p,c):return {k:c*v for k,v in p.items() if c*v}


def mul(p,q):
    out={}
    for a,v in p.items():
        for b,w in q.items():
            k=tuple(x+y for x,y in zip(a,b))
            out[k]=out.get(k,0)+v*w
    return {k:v for k,v in out.items() if v}


def monomials(n,degree):
    return [tuple(inds.count(i) for i in range(n))
            for inds in combinations_with_replacement(range(n),degree)]


def quaternion_polys():
    w,x,y,z=({tuple(int(i==j) for i in range(4)):1} for j in range(4))
    w2,x2,y2,z2=(mul(a,a) for a in (w,x,y,z))
    n=add(w2,x2,y2,z2)
    def diag(a,b,c,d):return add(a,b,scale(c,-1),scale(d,-1))
    def cross(a,b,c,d,sign):return scale(add(mul(a,b),scale(mul(c,d),sign)),2)
    m=[
        diag(w2,x2,y2,z2),cross(x,y,w,z,-1),cross(x,z,w,y,1),
        cross(x,y,w,z,1),diag(w2,y2,x2,z2),cross(y,z,w,x,-1),
        cross(x,z,w,y,-1),cross(y,z,w,x,1),diag(w2,z2,x2,y2)]
    return n,m


def coefficient_matrix():
    n,m=quaternion_polys()
    basis=monomials(9,0)+monomials(9,1)+monomials(9,2)
    cols=[scale(mul(n,n),4)]+[scale(mul(n,p),2) for p in m]
    cols += [mul(m[i],m[j]) for i,j in combinations_with_replacement(range(9),2)]
    return basis,[[p.get(k,0) for p in cols] for k in monomials(4,4)]


def rank(matrix):
    a=[list(map(F,row)) for row in matrix]
    n=len(a);m=len(a[0]);r=0
    for j in range(m):
        k=next((i for i in range(r,n) if a[i][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r]
        v=a[r][j];a[r]=[x/v for x in a[r]]
        for i in range(r+1,n):
            v=a[i][j]
            if v:a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        r+=1
        if r==n:break
    return r


def relations():
    t=[[{tuple(int(k==3*i+j) for k in range(9)):F(1)}
        for j in range(3)] for i in range(3)]
    out=[]
    for axis in (0,1):
        for i in range(3):
            for j in range(i,3):
                if axis==1 and i==j==2:continue
                a=add(*(mul(t[k][i],t[k][j]) if axis==0 else mul(t[i][k],t[j][k])
                        for k in range(3)))
                if i==j:a=add(a,{(0,)*9:F(-1,4)})
                out.append(a)
    for i in range(3):
        for j in range(3):
            a,b=[k for k in range(3) if k!=i]
            c,d=[k for k in range(3) if k!=j]
            cof=scale(add(mul(t[a][c],t[b][d]),scale(mul(t[a][d],t[b][c]),-1)),(-1)**(i+j))
            out.append(add(cof,scale(t[i][j],F(-1,2))))
    return out


def swap_probability(norm_squared):
    return (1+(1+F(norm_squared))/4)/2


def audit():
    basis,m=coefficient_matrix()
    require(len(basis)==55 and len(m)==35 and all(len(x)==55 for x in m),"Wrong matrix dimensions")
    r=rank(m)
    require(r==35,"Restriction rank mismatch")
    rel=[[p.get(k,0) for k in basis] for p in relations()]
    require(len(rel)==20 and rank(rel)==20,"Relations not independent")
    require(all(sum(a*b for a,b in zip(row,v))==0 for row in m for v in rel),"Nonvanishing relation")
    pp,pd=swap_probability(F(3,4)),swap_probability(0)
    require(pp==F(23,32) and pd==F(5,8) and pp-pd==F(3,32),"Wrong SWAP probabilities")
    return {"schema":"QCL-S806C-PROMISE-KERNEL-1","status":"S806C_EXACT_KERNEL_AUDIT_PASS",
            "scope":"REAL_UNITAL_BLOCH_POLYNOMIALS_AT_R_HALF",
            "single_polynomial_dimension":55,"single_restriction_rank":35,"single_kernel_dimension":20,
            "independent_gram_relations":11,"independent_cofactor_relations":9,
            "pair_bidegree_polynomial_dimension":55**2,"pair_restriction_rank":35**2,
            "pair_kernel_dimension":55**2-35**2,"swap_probability_promise":str(pp),
            "swap_probability_depolarizing":str(pd),"physical_extension_counterexample_gap":str(pp-pd),
            "li_eq10_d2_upper_bound":str(F(1,2)-F(13,6)),
            "encoding_rigidity_proof_is_analytic":True,"switch_specific_indirect_reductions_excluded":False,
            "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "optimizer_calls":0,"independent_external_review":False,"novelty_established":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();require(not a.output.exists(),"Use fresh output")
    result=audit()
    with a.output.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    print(json.dumps(result,indent=2))
