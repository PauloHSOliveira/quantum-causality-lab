"""Exact Gaussian-integer PSD gate. No FLINT or interval library imported.

Input A is enclosed by a Hermitian dyadic midpoint plus an entrywise
bound on |Re(error)|+|Im(error)|. The enclosure itself must be established
by the exporter. A floating preconditioner proposal is never trusted.
"""
from fractions import Fraction
import numpy as np

A_BITS=44
U_BITS=36
LIMB_BITS=26
MAX_DIM=360
I64_MAX=2**63-1


def require(ok,msg):
    if not ok:raise ValueError(msg)


def integer_array(a):
    a=np.asarray(a)
    require(a.dtype.kind in "iuO","Expected integer array")
    if a.dtype.kind=="O":
        require(all(type(x) is int for x in a.flat),"Expected Python integers")
    return a.astype(object)


def limbs(a):
    a=integer_array(a)
    sign=np.where(a<0,-1,1).astype(object)
    v=np.abs(a)
    out=[]
    mask=(1<<LIMB_BITS)-1
    while np.any(v):
        out.append(np.asarray((v & mask)*sign,dtype=np.int64))
        v=v>>LIMB_BITS
    return out


def exact_product(a,b):
    """All int64 products/sums provably fit; recombine with Python ints."""
    a,b=integer_array(a),integer_array(b)
    require(a.ndim==b.ndim==2 and a.shape[1]==b.shape[0],"Matrix shape mismatch")
    n=a.shape[1]
    require(0<n<=MAX_DIM and n*((1<<LIMB_BITS)-1)**2<=I64_MAX,"Unsafe limb accumulator")
    out=np.zeros((a.shape[0],b.shape[1]),dtype=object)
    for i,x in enumerate(limbs(a)):
        for j,y in enumerate(limbs(b)):
            # Each individual product and every partial sum are bounded
            # by n*(2^26-1)^2, including signed cancellation.
            p=(x@y).astype(object)
            out+=(p<<((i+j)*LIMB_BITS))
    return out


def complex_product(a,b):
    ar,ai=map(integer_array,a);br,bi=map(integer_array,b)
    p=exact_product(ar,br);q=exact_product(ai,bi)
    return p-q,exact_product(ar+ai,br+bi)-p-q


def dagger(a):
    return a[0].T,-a[1].T


def norm_inf(a):
    """Integer upper bound on complex induced infinity norm."""
    return int(max(np.sum(np.abs(a[0])+np.abs(a[1]),axis=1)))


def hermitian(a):
    return np.array_equal(a[0],a[0].T) and np.array_equal(a[1],-a[1].T)


def validate_enclosure(real,imag,radius):
    require(all(isinstance(a,np.ndarray) and a.dtype==np.int64 for a in (real,imag,radius)),
            "Expected int64 grid arrays")
    require(real.ndim==2 and real.shape[0]==real.shape[1] and
            0<real.shape[0]<=MAX_DIM and imag.shape==radius.shape==real.shape,
            "Bad enclosure shape")
    a=integer_array(real),integer_array(imag)
    e=integer_array(radius)
    require(hermitian(a) and np.array_equal(e,e.T) and np.all(e>=0),
            "Non-Hermitian midpoint or invalid radius")
    return a,e


def propose(a):
    """Untrusted numerical proposal, rounded to a fixed dyadic grid."""
    mid=(np.asarray(a[0],dtype=float)+1j*np.asarray(a[1],dtype=float))/(2**A_BITS)
    try:
        l=np.linalg.cholesky(mid)
        u=np.linalg.solve(l.conj().T,np.eye(len(mid),dtype=complex))
    except np.linalg.LinAlgError:return None
    if not np.isfinite(u).all():return None
    def grid(v):
        x=np.rint(np.ldexp(v,U_BITS))
        require(np.isfinite(x).all() and np.all(np.abs(x)<2**62),"Proposal grid overflow")
        return x.astype(np.int64)
    return grid(u.real),grid(u.imag)


def certify(real,imag,radius,proposal=None):
    a,e=validate_enclosure(real,imag,radius)
    n=len(real)
    u=propose(a) if proposal is None else proposal
    if u is None:return {"positive_verified":False,"reason":"NO_CHOLESKY_PROPOSAL"}
    require(len(u)==2 and all(isinstance(x,np.ndarray) and x.dtype==np.int64
                              and x.shape==real.shape for x in u),"Bad proposal shape")
    u=tuple(integer_array(x) for x in u)
    ud=dagger(u)
    c=complex_product(ud,complex_product(a,u))
    require(hermitian(c),"Exact congruence is not Hermitian")
    den=1<<(A_BITS+2*U_BITS)
    for i in range(n):c[0][i,i]-=den
    residual=norm_inf(c)
    error=int(max(np.sum(e,axis=1)))
    perturb=norm_inf(ud)*error*norm_inf(u)
    total=residual+perturb
    # For the exact Hermitian shifted A, ||U†AU-I||_op is at most
    # ||U†AU-I||_infty, bounded by total/den. Strict <1 proves
    # positive definiteness and invertibility of the square U.
    return {"positive_verified":total<den,
            "reason":"INTEGER_CONGRUENCE_PASS" if total<den else "INTEGER_BOUND_INCONCLUSIVE",
            "residual_upper":str(Fraction(residual,den)),
            "perturbation_upper":str(Fraction(perturb,den)),
            "total_upper":str(Fraction(total,den)),
            "congruence_gap_lower":str(Fraction(den-total,den)),
            "dimension":n,"a_grid_bits":A_BITS,"u_grid_bits":U_BITS,
            "limb_bits":LIMB_BITS,"floating_acceptance_gate":False}
