"""SU(2)-covariant *full four-slot FO* causal equalities in Schur blocks.

Exact maps on the invariant commutant, including the coordinate adjoint.
No dense 4096x4096 matrix, no arbitrary memory bound and no solver claim.

All spin labels are TWICE the spin (integer), including odd-spin
half-integer sectors. Coupling paths match _cg_standard in the Sprint 4.12
module. The local SU(2) pseudoreality transformation is unitary and does
not change partial traces on deleted axes.

The adjoint below uses UNWEIGHTED Frobenius pairings on block coordinates;
physical trace pairing includes irrep dimensions and must not be confused
with this optimizer-coordinate adjoint.
"""
from __future__ import annotations
from functools import lru_cache
import numpy as np

SCHEMA = 'QCL-S4-13-SU2-FO4-CAUSAL-BLOCKS-1'
SCOPE = 'EXACT_COVARIANT_FO4_CAUSAL_LINEAR_MAP_ADJOINT; NO_QCS01_SDP'
MAX_SPINS = 10
FOUR_SLOT_SECTORS = (168,360,300,140,36,4)


@lru_cache(maxsize=10)
def paths(n: int) -> dict[int, tuple[tuple[int,...],...]]:
    """CG coupling histories (two_j, full path), sorted as in Sprint 4.12."""
    if type(n) is not int or not 1 <= n <= MAX_SPINS:
        raise ValueError('Number of target spins must be 1..10')
    current={(1,)}
    for _ in range(1,n):
        current={p+(child,) for p in current
                 for child in (p[-1]-1,p[-1]+1) if child >= 0}
    result={}
    for p in sorted(current):result.setdefault(p[-1],[]).append(p)
    return {j:tuple(p) for j,p in sorted(result.items())}


def layout(n:int,controls:int=1) -> dict:
    if type(controls) is not int or controls not in (1,2):
        raise ValueError('Expected one or two unrotated control qubits')
    pp=paths(n)
    specs={j:(2**controls)*len(items) for j,items in pp.items()}
    return {'n_spins':n,'control_qubits':controls,
            'spin_sectors':{str(j):{'irrep_dim':j+1,'multiplicity':len(pp[j]),
                                    'block_dim':specs[j]} for j in pp},
            'real_hermitian_variables':sum(d*d for d in specs.values()),
            'physical_hilbert_dim':(2**(n+controls))}


def _sizes(n,controls):return {j:2**controls*len(ps) for j,ps in paths(n).items()}


def _verify(blocks,n,controls):
    sizes=_sizes(n,controls)
    if not isinstance(blocks,dict) or set(blocks)!=set(sizes):
        raise ValueError(f'Spin sectors missing or unexpected for n={n},c={controls}')
    ret={}
    for j,d in sizes.items():
        a=np.asarray(blocks[j],complex)
        if a.shape!=(d,d) or not np.isfinite(a).all():
            raise ValueError(f'Invalid spin block j2={j}, size={d}')
        ret[j]=a
    return ret


def zero(n,controls):
    return {j:np.zeros((d,d),complex) for j,d in _sizes(n,controls).items()}


def add(a,b,alpha=1.):
    if set(a)!=set(b):raise ValueError('Mismatched sectors')
    return {j:a[j]+alpha*b[j] for j in a}


def scale(a,c):return {j:x*c for j,x in a.items()}


def _parent_groups(n):
    """Group children of final spin j by their parent spin and prefix paths."""
    if n<2:raise ValueError('Need at least two spins')
    old=paths(n-1)
    out={}
    for j,child_paths in paths(n).items():
        groups={}
        for i,p in enumerate(child_paths):
            parent=p[-2];prefix=p[:-1]
            groups.setdefault(parent,[]).append((i,old[parent].index(prefix)))
        out[j]=groups
    return out


def trace_last(blocks,n,controls,*,trace_control=False):
    """Physical partial trace of last spin; optionally trace LAST control.

    In coupling-path basis, irreps couple by j_parent ±1/2, and
    Tr_last_spin (X_j⊗I_dj) = (d_j/d_parent) X_parent⊗I_dparent.
    This holds for cross-multiplicity elements sharing the parent spin.
    """
    if n<2:raise ValueError('Need at least two spins')
    if trace_control and controls !=2:raise ValueError('Only final control can be traced')
    b=_verify(blocks,n,controls)
    newc=controls-int(trace_control)
    dest=zero(n-1,newc)
    c=2**newc
    for j,groups in _parent_groups(n).items():
        mi=len(paths(n)[j]);x=b[j]
        if trace_control:
            x=np.trace(x.reshape(c,2,mi,c,2,mi),axis1=1,axis2=4).reshape(c*mi,c*mi)
        for parent,pairs in groups.items():
            mo=len(paths(n-1)[parent]);idx=[z[0] for z in pairs];outidx=[z[1] for z in pairs]
            ii=[a*mi+i for a in range(c) for i in idx]
            oo=[a*mo+i for a in range(c) for i in outidx]
            dest[parent][np.ix_(oo,oo)]+=(j+1)/(parent+1)*x[np.ix_(ii,ii)]
    return dest


def trace_last_adjoint(duals,n,controls,*,trace_control=False):
    """Unweighted Frobenius-coordinate adjoint of trace_last from n to n-1."""
    newc=controls-int(trace_control)
    y=_verify(duals,n-1,newc)
    result=zero(n,controls)
    c=2**newc
    for j,groups in _parent_groups(n).items():
        mi=len(paths(n)[j]);g=result[j]
        for parent,pairs in groups.items():
            mo=len(paths(n-1)[parent]);ii=[z[0] for z in pairs];oo=[z[1] for z in pairs]
            outidx=[a*mo+i for a in range(c) for i in oo]
            srcval=(j+1)/(parent+1)*y[parent][np.ix_(outidx,outidx)]
            if trace_control:
                for t in range(2):
                    indices=[((a*2+t)*mi+i) for a in range(c) for i in ii]
                    g[np.ix_(indices,indices)]+=srcval
            else:
                indices=[a*mi+i for a in range(c) for i in ii]
                g[np.ix_(indices,indices)]+=srcval
    return result


def append_identity(blocks,n,controls=1):
    """Tensor identity on a new LAST target spin; intertwiner coordinates."""
    x=_verify(blocks,n,controls)
    result=zero(n+1,controls)
    c=2**controls
    for j,groups in _parent_groups(n+1).items():
        mo=len(paths(n+1)[j])
        for parent,pairs in groups.items():
            mi=len(paths(n)[parent]);outidx=[z[0] for z in pairs];srcidx=[z[1] for z in pairs]
            oo=[a*mo+i for a in range(c) for i in outidx]
            ii=[a*mi+i for a in range(c) for i in srcidx]
            result[j][np.ix_(oo,oo)]+=x[parent][np.ix_(ii,ii)]
    return result


def append_identity_adjoint(duals,n,controls=1):
    """Unweighted coordinate adjoint of append_identity: n -> n+1."""
    y=_verify(duals,n+1,controls)
    ret=zero(n,controls)
    c=2**controls
    for j,groups in _parent_groups(n+1).items():
        mo=len(paths(n+1)[j])
        for parent,pairs in groups.items():
            mi=len(paths(n)[parent]);outidx=[z[0] for z in pairs];srcidx=[z[1] for z in pairs]
            oo=[a*mo+i for a in range(c) for i in outidx]
            ii=[a*mi+i for a in range(c) for i in srcidx]
            ret[parent][np.ix_(ii,ii)]+=y[j][np.ix_(oo,oo)]
    return ret


def _drop_two(x,n):
    return scale(trace_last(trace_last(x,n,1),n-1,1),.5)


def _drop_two_adjoint(y,n):
    return scale(trace_last_adjoint(trace_last_adjoint(y,n-1,1),n,1),.5)


def recover_prefixes(terminal, *, n_slots=4):
    """R1..Rn and T=Tr_F(W). Works for 1,2,4 slot CT layouts."""
    if n_slots not in (1,2,4):raise ValueError('Supported CT slot counts: 1, 2, 4')
    total=2*n_slots+2
    x=_verify(terminal,total,2)
    tail=trace_last(x,total,2,trace_control=True)
    prefixes=[None]*(n_slots+1)
    prefixes[n_slots]=scale(trace_last(tail,total-1,1),.5)
    for k in range(n_slots,1,-1):
        prefixes[k-1]=_drop_two(prefixes[k],2*k)
    return (*prefixes[1:],tail)


def causal_map(terminal, *, n_slots=4):
    """A_red(W) = (A0,A2,..,An,Afinal) with RHS I_C,0,...,0."""
    *r,tail=recover_prefixes(terminal,n_slots=n_slots)
    result=[trace_last(r[0],2,1)]
    for k in range(2,n_slots+1):
        lhs=trace_last(r[k-1],2*k,1)
        rhs=append_identity(r[k-2],2*(k-1))
        result.append(add(lhs,rhs,-1))
    result.append(add(tail,append_identity(r[-1],2*n_slots),-1))
    return tuple(result)


def causal_rhs(*,n_slots=4):
    if n_slots not in (1,2,4):raise ValueError('Supported CT slot counts: 1,2,4')
    stages=(1,)+tuple(2*k-1 for k in range(2,n_slots+2))
    result=[zero(n,1) for n in stages]
    result[0][1]=np.eye(2,dtype=complex)
    return tuple(result)


def causal_residuals(terminal,*,n_slots=4,check_psd=True,tol=1e-9):
    x=_verify(terminal,2*n_slots+2,2)
    a=causal_map(x,n_slots=n_slots);b=causal_rhs(n_slots=n_slots)
    errors=[np.sqrt(sum(np.linalg.norm(a[i][j]-b[i][j],'fro')**2 for j in a[i])) for i in range(len(a))]
    mineig=min(float(np.linalg.eigvalsh((v+v.conj().T)/2).min()) for v in x.values()) if check_psd else None
    herm=max(float(np.linalg.norm(v-v.conj().T,'fro')) for v in x.values())
    tr=sum((j+1)*np.trace(v) for j,v in x.items())
    valid=max(errors)<=tol and herm<=tol and (not check_psd or mineig>=-tol)
    return {'valid_numeric':bool(valid),'causal_block_frobenius_residuals':[float(v) for v in errors],
            'max_causal_block_frobenius_residual':float(max(errors)),
            'min_psd_block_eigenvalue':mineig,'max_hermiticity_residual':herm,
            'weighted_terminal_trace_real':float(tr.real),'weighted_terminal_trace_imag':float(tr.imag),
            'physical_trace_expected':4*(2**n_slots),'tol':tol,'rigorous_psd_certificate':False}


def causal_adjoint(duals, *, n_slots=4):
    """A_red* for UNWEIGHTED coordinate pairing, including each causal level."""
    if n_slots not in (1,2,4):raise ValueError('Supported CT slot counts: 1,2,4')
    if not isinstance(duals,(list,tuple)) or len(duals)!=n_slots+1:
        raise ValueError('Need n_slots+1 separate dual sector families')
    ns=(1,)+tuple(2*k-1 for k in range(2,n_slots+2))
    y=[_verify(duals[i],n,1) for i,n in enumerate(ns)]
    gr={}
    for k in range(1,n_slots+1):
        gr[k]=add(trace_last_adjoint(y[k-1],2*k,1),
                  append_identity_adjoint(y[k],2*k),-1)
    total=2*n_slots+2
    gw=trace_last_adjoint(y[-1],total,2,trace_control=True)
    for k in range(1,n_slots):
        gr[k+1]=add(gr[k+1],_drop_two_adjoint(gr[k],2*k+2))
    adj_tail=scale(trace_last_adjoint(gr[n_slots],total-1,1),.5)
    return add(gw,trace_last_adjoint(adj_tail,total,2,trace_control=True))

def hs(a,b):
    if set(a)!=set(b):raise ValueError('Different sectors in complex HS pairing')
    return sum((np.vdot(a[j],b[j]) for j in a),0j)


def causal_hs_verify(x,duals, *, n_slots=4):
    lhs=sum((hs(a,y) for a,y in zip(causal_map(x,n_slots=n_slots),duals)),0j)
    rhs=hs(x,causal_adjoint(duals,n_slots=n_slots))
    return {'lhs_real':float(lhs.real),'lhs_imag':float(lhs.imag),
            'rhs_real':float(rhs.real),'rhs_imag':float(rhs.imag),
            'absolute_error':float(abs(lhs-rhs))}


def capacity():
    return {'schema':SCHEMA,'scope':SCOPE,
            'terminal_layout':layout(10,2),
            'causal_constraint_layouts':[layout(n,1) for n in (1,3,5,7,9)],
            'has_full_fo_causal_equations':True,
            'has_full_four_slot_solver':False,
            'full_4096_matrix_allocated':False,
            'finite_1225_pair_link_constraints_instantiated':False,
            'n_orders':6,'qcs01_status':'UNKNOWN'}
