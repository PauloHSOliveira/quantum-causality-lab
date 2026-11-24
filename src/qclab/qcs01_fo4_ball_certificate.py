"""S4.25 rigorous ball-arithmetic certificate for the S4.24 ABAB candidate.

Trust boundary: FLINT/Arb interval enclosures, exact finite SU(2) Schur
and causal reduction of QCL-MATH-001. No floating-point coefficient or
eigenvalue is used to accept the certificate. Float eigenvectors and a
dyadic shift are only proposals; interval congruence verifies positivity.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
import numpy as np
from flint import arb, acb, acb_mat, ctx
from .exact import binary_icosahedral_quaternions, quaternion_to_rotation, rotations_icosahedron
from .qcs01_su2_fo4_causal import paths

SCHEMA='QCL-S4-25-ABAB-BALL-CERTIFICATE-1'
TRACE=64
ORDER='ABAB'
NOISE=Fraction(1,2)
EXPECTED_PAIRS=((0,0),(0,34),(3,3),(3,21),(11,5),(11,24),(19,14),(59,59))


def rational(x):
    x=Fraction(x)
    return arb(x.numerator)/arb(x.denominator)


def dyadic(x):
    """Treat the stored binary64 value as an exact real rational."""
    n,d=float(x).as_integer_ratio()
    return arb(n)/arb(d)


def ball(z):
    z=complex(z)
    return acb(dyadic(z.real),dyadic(z.imag))


def matrix(a):
    a=np.asarray(a)
    if a.ndim!=2 or not np.isfinite(a).all():raise ValueError('Finite matrix required')
    return acb_mat(a.shape[0],a.shape[1],[ball(z) for z in a.flat])


def dagger(a):
    return a.conjugate().transpose()


def herm(a):
    return (a+dagger(a))/2


def exact_quaternion_lifts():
    """Index by the same exact canonical SO(3) ordering; no float lift."""
    lookup={quaternion_to_rotation(q):q for q in binary_icosahedral_quaternions()}
    rotations=rotations_icosahedron()
    if len(lookup)!=60 or set(lookup)!=set(rotations):raise AssertionError('Rotation inventory mismatch')
    return tuple(lookup[r] for r in rotations)


def q5(x):
    return rational(x.a)+rational(x.b)*arb(5).sqrt()


def unitary(q):
    w,x,y,z=map(q5,q)
    return acb_mat([[acb(w,-z),acb(-y,-x)],[acb(y,-x),acb(w,z)]])


def choi(q):
    u=unitary(q)
    v=acb_mat(4,1,[u[o,i] for i in range(2) for o in range(2)])
    out=(v*dagger(v))/2
    for i in range(4):out[i,i]+=acb(rational(Fraction(1,4)))
    return out


def kron(a,b):
    nr,nc=b.nrows(),b.ncols()
    return acb_mat(a.nrows()*nr,a.ncols()*nc,
                   [a[i//nr,j//nc]*b[i%nr,j%nc]
                    for i in range(a.nrows()*nr) for j in range(a.ncols()*nc)])


def switch_target(a,b):
    """Independent bilinear switch contraction in input-output Choi axes.

    External index = ((control_in*2+target_in)*2+control_out)*2+target_out.
    For the two orders choose each channel's physical input/output index
    independently for the bra and ket; sum intermediate qubit indices.
    """
    out=acb_mat(16,16)
    for c in range(2):
        for d in range(2):
            for i in range(2):
                for o in range(2):
                    for j in range(2):
                        for p in range(2):
                            value=acb(0)
                            for t in range(2):
                                for u in range(2):
                                    ai,bi=(2*i+t,2*t+o) if c==0 else (2*t+o,2*i+t)
                                    aj,bj=(2*j+u,2*u+p) if d==0 else (2*u+p,2*j+u)
                                    value+=a[ai,aj]*b[bi,bj]
                            out[8*c+4*i+2*c+o,8*d+4*j+2*d+p]=value
    return out


def pair_hs(a,b):
    if (a.nrows(),a.ncols())!=(b.nrows(),b.ncols()):raise ValueError('Pairing dimension mismatch')
    return sum((a[i,j].conjugate()*b[i,j]).real
               for i in range(a.nrows()) for j in range(a.ncols()))


def _cg_path_column(path,m):
    """Exact CG coefficients for one path and doubled magnetic index.

    Each computational-basis coefficient is a signed product of square
    roots of rationals. Recursion follows the fixed Condon-Shortley
    convention used by the reduced representation. Missing states vanish.
    """
    if len(path)==1:
        if m==1:return {0:arb(1)}
        if m==-1:return {1:arb(1)}
        return {}
    old=path[-2];new=path[-1]
    if abs(m)>new or (new-m)%2:return {}
    if new==old+1:
        up=Fraction(old+m+1,2*(old+1));down=Fraction(old-m+1,2*(old+1));sign=1
    elif new==old-1:
        up=Fraction(old-m+1,2*(old+1));down=Fraction(old+m+1,2*(old+1));sign=-1
    else:raise ValueError('Invalid spin path')
    out={}
    if up>0:
        coeff=rational(up).sqrt()
        for row,v in _cg_path_column(path[:-1],m-1).items():out[2*row]=v*coeff
    if down>0:
        coeff=sign*rational(down).sqrt()
        for row,v in _cg_path_column(path[:-1],m+1).items():out[2*row+1]=v*coeff
    return out


def physical_column(path,m):
    # EPSILON† on even zero-based axes: |0> -> |1>, |1> -> -|0>.
    n=len(path);mask=sum(1<<(n-1-axis) for axis in range(0,n,2))
    return {row^mask:(-v if (row&mask).bit_count()%2 else v)
            for row,v in _cg_path_column(path,m).items()}


def sector_matrices(n,two_j):
    """One 2**(n-2) x (4*multiplicity) real F per magnetic value.

    Columns group (Ptarget,Ftarget) then coupling path. Rows enumerate
    physical slots, in the established CT layout. No full CT matrix.
    """
    pp=paths(n)[two_j];mult=len(pp);slotdim=2**(n-2)
    result=[]
    for mz in range(-two_j,two_j+1,2):
        f=acb_mat(slotdim,4*mult)
        for a,path in enumerate(pp):
            for row,v in physical_column(path,mz).items():
                tp=row>>(n-1);tf=row&1;x=(row>>1)&(slotdim-1)
                f[x,(2*tp+tf)*mult+a]=acb(v)
        result.append(f)
    return tuple(result)


def gram_adjoint(fs,k):
    """Gbar[p*m+a,q*m+b] = conjugate of reduced forward link kernel.

    F real, K=conjugate(J1 kron ... kron J4). The forward code first
    transposes Jprod, then forms (K_forward F)^T F. Hence conjugating
    the forward Gram yields exactly F^T conjugate(Jprod) F.
    """
    n=fs[0].ncols()
    g=acb_mat(n,n)
    for f in fs:g=g+f.transpose()*(k*f)
    return g


def contract_external(g,y,m):
    """Contract target Gram with arbitrary Hermitian CT equality dual."""
    out=acb_mat(4*m,4*m)
    # Four target-index-pair blocks by four target-index-pair blocks.
    blocks={(p,q):acb_mat(m,m,[g[p*m+i,q*m+j] for i in range(m) for j in range(m)])
            for p in range(4) for q in range(4)}
    for c in range(4):
        for d in range(4):
            v=acb_mat(m,m)
            for p in range(4):
                for q in range(4):
                    # c=(control input,control output), p=(target input,target output).
                    r=8*(c//2)+4*(p//2)+2*(c%2)+p%2
                    s=8*(d//2)+4*(q//2)+2*(d%2)+q%2
                    v=v+blocks[p,q]*y[r,s]
            for i in range(m):
                for j in range(m):out[c*m+i,d*m+j]=v[i,j]
    return out


@lru_cache(maxsize=10)
def _groups(n):
    prev=paths(n-1)
    ret={}
    for j,pp in paths(n).items():
        groups={}
        for i,p in enumerate(pp):
            parent=p[-2]
            groups.setdefault(parent,[]).append((i,prev[parent].index(p[:-1])))
        ret[j]=groups
    return ret


def _zero(n,c):
    return {j:acb_mat(2**c*len(pp),2**c*len(pp)) for j,pp in paths(n).items()}


def _add(a,b,sign=1):
    return {j:a[j]+b[j]*sign for j in a}


def _half(a):
    return {j:x/2 for j,x in a.items()}


def trace_adjoint(y,n,c,trace_control=False):
    """Adjoint of reduced partial trace: exact ratios of irrep dimensions."""
    out=_zero(n,c)
    nc=2**(c-int(trace_control))
    for j,groups in _groups(n).items():
        m=len(paths(n)[j])
        for p,pairs in groups.items():
            mp=len(paths(n-1)[p]);ratio=rational(Fraction(j+1,p+1))
            src=[a*mp+old for a in range(nc) for _,old in pairs]
            for t in range(2 if trace_control else 1):
                dest=[((2*a+t) if trace_control else a)*m+i for a in range(nc) for i,_ in pairs]
                for a,i in enumerate(dest):
                    for b,k in enumerate(dest):out[j][i,k]+=y[p][src[a],src[b]]*ratio
    return out


def identity_adjoint(y,n):
    """Adjoint of appending identity from n to n+1 target spins."""
    out=_zero(n,1)
    for j,groups in _groups(n+1).items():
        m=len(paths(n+1)[j])
        for p,pairs in groups.items():
            mp=len(paths(n)[p])
            src=[a*m+i for a in range(2) for i,_ in pairs]
            dest=[a*mp+old for a in range(2) for _,old in pairs]
            for a,i in enumerate(dest):
                for b,k in enumerate(dest):out[p][i,k]+=y[j][src[a],src[b]]
    return out


def causal_adjoint_ball(y,n_slots=4):
    """Exact algebraic chain rule for the prefix-eliminated causal map."""
    if n_slots not in (1,2,4) or len(y)!=n_slots+1:raise ValueError('Invalid causal stages')
    gr={k:_add(trace_adjoint(y[k-1],2*k,1),identity_adjoint(y[k],2*k),-1)
        for k in range(1,n_slots+1)}
    n=2*n_slots+2
    gw=trace_adjoint(y[-1],n,2,True)
    for k in range(1,n_slots):
        gr[k+1]=_add(gr[k+1],_half(trace_adjoint(trace_adjoint(gr[k],2*k+1,1),2*k+2,1)))
    tail=_half(trace_adjoint(gr[n_slots],n-1,1))
    return _add(gw,trace_adjoint(tail,n,2,True))


def _mid_numpy(a):
    # Non-rigorous proposals only; never used in a certificate inequality.
    return np.array([[complex(float(a[i,j].real.mid()),float(a[i,j].imag.mid()))
                      for j in range(a.ncols())] for i in range(a.nrows())])


def positive_congruence(h,shift):
    """Verify H - shift I > 0 with interval congruence + Gershgorin.

    A floating eigendecomposition proposes a square change of basis U.
    U is interpreted as exact dyadic data. If U†(H-shift I)U is strictly
    positive diagonally dominant, H-shift I is positive definite. No
    separate orthogonality test is required: positivity implies U full rank.
    """
    n=h.nrows()
    if n!=h.ncols():raise ValueError('Square sector required')
    shifted=herm(h)
    for i in range(n):shifted[i,i]-=acb(shift)
    mid=_mid_numpy(shifted)
    _,v=np.linalg.eigh((mid+mid.conj().T)/2)
    u=matrix(v)
    c=dagger(u)*(shifted*u)
    bounds=[]
    for i in range(n):
        row=c[i,i].real
        for j in range(n):
            if j!=i:row-=c[i,j].abs_upper()
        bounds.append(row.lower())
    # Comparison of exact outward-rounded endpoints in Arb, not float.
    ok=all(b>0 for b in bounds)
    lower=min(bounds,key=lambda b:float(b))  # reporting only
    return ok,lower


def endpoint(x):
    """Serialize exact dyadic endpoint, not a rounded decimal proof value."""
    a,b=x.man_exp()
    return {'mantissa':str(a),'exponent2':int(b)}


def reconstruct(causal,switch,pairs=EXPECTED_PAIRS,*,on_progress=None):
    """Rebuild H and b from exact inputs using ball arithmetic.

    Only S4.24 unbalanced weight=1, switch weight=1, 8-pair ABAB is
    supported. Scaled switch equations carry exact factor 1/sqrt(8).
    The causal adjoint uses unweighted Frobenius coordinates.
    """
    if tuple(pairs)!=EXPECTED_PAIRS:raise ValueError('Unexpected pair inventory')
    y=tuple({j:herm(matrix(v)) for j,v in stage.items()} for stage in causal)
    if len(y)!=5 or any(set(stage)!=set(paths(n)) for stage,n in zip(y,(1,3,5,7,9))):
        raise ValueError('Invalid causal dual inventory')
    for stage,n in zip(y,(1,3,5,7,9)):
        for j,v in stage.items():
            d=2*len(paths(n)[j])
            if (v.nrows(),v.ncols())!=(d,d):raise ValueError('Invalid causal dual shape')
    switch=np.asarray(switch)
    if switch.shape!=(8,16,16):raise ValueError('Invalid external dual shape')
    external=tuple(herm(matrix(v))/arb(8).sqrt() for v in switch)
    rhs=y[0][1].trace().real
    lifts=exact_quaternion_lifts()
    channels={i:choi(lifts[i]) for i in sorted({i for p in pairs for i in p})}
    slots=[]
    for (i,j),v in zip(pairs,external):
        a,b=channels[i],channels[j]
        rhs+=pair_hs(v,switch_target(a,b))
        # ABAB, distinct physical slots tied only at insertion.
        slots.append(kron(kron(a,b),kron(a,b)).conjugate())
    h=causal_adjoint_ball(y)
    for j in range(6):
        fs=sector_matrices(10,2*j)
        m=len(paths(10)[2*j])
        for k,(slot,v) in enumerate(zip(slots,external)):
            h[2*j]=h[2*j]+contract_external(gram_adjoint(fs,slot),v,m)
            if on_progress:on_progress({'stage':'LINK_ENCLOSED','spin':j,'pair_index':k+1,'pair_count':len(slots)})
        del fs
        h[2*j]=herm(h[2*j])
    return {j:h[2*j] for j in range(6)},rhs


def certify(causal,switch,*,precision_bits=96,on_progress=None):
    """Attempt rigorous fixed-order exclusion; inconclusive if any test fails."""
    if type(precision_bits) is not int or not 80<=precision_bits<=256:
        raise ValueError('Precision must be 80..256 bits')
    old_prec=ctx.prec
    try:
        ctx.prec=precision_bits
        h,rhs=reconstruct(causal,switch,on_progress=on_progress)
        # Propose a rational common shift halfway between rhs/64 and
        # the numerical minimum normalized eigenvalue. All acceptance
        # uses verified interval inequalities, not these proposals.
        minima=[]
        for j,v in h.items():
            mid=_mid_numpy(v)/(2*j+1)
            minima.append(float(np.linalg.eigvalsh((mid+mid.conj().T)/2).min()))
        numerical_floor=min(minima)
        guess=(float(rhs.mid())/TRACE+numerical_floor)/2
        t=dyadic(guess)
        lower_margin=(TRACE*t-rhs).lower()
        rows=[]
        for j,v in h.items():
            ok,low=positive_congruence(v,t*(2*j+1))
            row={'spin':j,'dimension':v.nrows(),'positive_congruence_verified':bool(ok),
                 'congruence_row_margin_endpoint':endpoint(low),'row_margin_display':str(low)}
            rows.append(row)
            if on_progress:on_progress({'stage':'PSD_CHECKED',**row})
        passed=bool(lower_margin>0 and all(r['positive_congruence_verified'] for r in rows))
        return {'schema_version':SCHEMA,'order':ORDER,'eta':.5,'lambda':.5,
                'pairs':[list(p) for p in EXPECTED_PAIRS],
                'precision_bits':precision_bits,'trace':TRACE,
                'shift_exact_dyadic':endpoint(t),
                'rhs_enclosure':str(rhs),'rhs_upper_endpoint':endpoint(rhs.upper()),
                'margin_lower_endpoint':endpoint(lower_margin),'margin_lower_display':str(lower_margin),
                'margin_strictly_positive':bool(lower_margin>0),'sector_checks':rows,
                'rigorous_certificate':passed,
                'fo_order_status':'EXCLUDED' if passed else 'UNKNOWN',
                'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN',
                'status':'ABAB_EXCLUSION_CERTIFIED' if passed else 'CERTIFICATION_INCONCLUSIVE',
                'optimizer_calls':0,
                'proof_scope':'FIXED_ABAB_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_SU2_CAUSAL_REDUCTION'}
    finally:ctx.prec=old_prec
