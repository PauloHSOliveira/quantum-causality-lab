"""Alternative Kraus/Schur link reconstruction using interval arithmetic.

The exact rotation inventory is supplied by the caller. No production
Choi, switch, sector-matrix, slot-product or contraction helper is used.
The Schur basis is the phase-aligned ladder reference from S7.2a.
"""
from flint import arb,acb,acb_mat
from .qcs01_reference_spin_ladder import path_inventory,ladder_columns,physical_column_reference


def dagger(a):
    return a.conjugate().transpose()


def paulis():
    return (acb_mat([[1,0],[0,1]]),acb_mat([[0,1],[1,0]]),
            acb_mat([[0,acb(0,-1)],[acb(0,1),0]]),acb_mat([[1,0],[0,-1]]))


def qreal(x):
    return arb(x.a.numerator)/x.a.denominator+(arb(x.b.numerator)/x.b.denominator)*arb(5).sqrt()


def kraus_half_noise(q):
    """U/sqrt(2) and four Pauli matrices/sqrt(8)."""
    w,x,y,z=map(qreal,q)
    I,X,Y,Z=paulis()
    u=I*w-X*acb(0,x)-Y*acb(0,y)-Z*acb(0,z)
    return (u/arb(2).sqrt(),*(p/arb(8).sqrt() for p in (I,X,Y,Z)))


def choi_from_kraus(ks):
    d=ks[0].ncols();e=ks[0].nrows()
    out=acb_mat(d*e,d*e)
    for k in ks:
        v=acb_mat(d*e,1,[k[o,i] for i in range(d) for o in range(e)])
        out=out+v*dagger(v)
    return out


def switch_kraus(a,b):
    for x in a:
        for y in b:
            first=y*x
            second=x*y
            k=acb_mat(4,4)
            for i in range(2):
                for j in range(2):
                    k[i,j]=first[i,j]
                    k[i+2,j+2]=second[i,j]
            yield k


def switch_choi(a,b):
    return choi_from_kraus(tuple(switch_kraus(a,b)))


def slot_tensor(order,a,b):
    """Chronological product of transposed Choi insertions."""
    if len(order)!=4 or order.count("A")!=2 or order.count("B")!=2:
        raise ValueError("Expected four slots with two of each type")
    factors=[(a if h=="A" else b).transpose() for h in order]
    digits=[tuple((i>>shift)&3 for shift in (6,4,2,0)) for i in range(256)]
    return acb_mat(256,256,[factors[0][i[0],j[0]]*factors[1][i[1],j[1]]*
                            factors[2][i[2],j[2]]*factors[3][i[3],j[3]]
                            for i in digits for j in digits])


def packed_columns(n,j,columns):
    """Project physical columns into slot rows and external-target columns."""
    pp=path_inventory(n)[j]
    m=len(pp);d=2**(n-2)
    result=[]
    for mz in range(-j,j+1,2):
        f=acb_mat(d,4*m)
        for k,p in enumerate(pp):
            for row,v in physical_column_reference(columns[p,mz],n).items():
                bits=[(row>>(n-1-i))&1 for i in range(n)]
                slot=0
                for bit in bits[1:-1]:slot=2*slot+bit
                ext=2*bits[0]+bits[-1]
                f[slot,ext*m+k]=acb(v)
        result.append(f)
    return result


def link_adjoint(fs,slot,y,m):
    """Compress Y tensor J^T into Schur coordinates.

    First project the slot matrix. Then flatten multiplicity pairs into
    columns and contract the 16 external-target pairs with a single
    16-by-16 matrix multiply. External order is Cin,Tin,Cout,Tout.
    """
    g=acb_mat(4*m,4*m)
    for f in fs:
        g=g+dagger(f)*(slot*f)
    flat=acb_mat(16,m*m,[g[p*m+i,q*m+k]
                          for p in range(4) for q in range(4)
                          for i in range(m) for k in range(m)])
    def index(c,p):
        bits=(c//2,p//2,c%2,p%2)
        return sum(bit*2**(3-k) for k,bit in enumerate(bits))
    weights=acb_mat(16,16,[y[index(c,p),index(d,q)]
                           for c in range(4) for d in range(4)
                           for p in range(4) for q in range(4)])
    projected=weights*flat
    return acb_mat(4*m,4*m,[projected[4*c+d,i*m+k]
                             for c in range(4) for i in range(m)
                             for d in range(4) for k in range(m)])
