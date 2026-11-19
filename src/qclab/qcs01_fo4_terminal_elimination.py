"""Exact terminal-only reformulation of deterministic fixed-order quantum combs.

The four-slot QCS-01 CT comb has ONE full terminal PSD W (4096x4096),
with all smaller prefix operators eliminated as explicit positive partial
traces. Equivalent to the ordinary 5-PSD-block FO constraints for each of
six fixed physical orders. This is an exact *variable elimination* but is NOT
an effective compression of the dominant PSD cone, not a solver run, and
not a solution to the quantum switch feasibility problem.

The code evaluates the primal linear constraints and their true complex
Hilbert-Schmidt adjoint on small dense witnesses (default Hilbert dim <=256).
For CT four-slot dimensions only symbolic capacity is allowed.
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import reduce
from operator import mul
import numpy as np

SCHEMA='QCL-S4-FO4-TERMINAL-ELIMINATION-1'
SCOPE='EXACT_FO_PREFIX_ELIMINATION_AND_ADJOINT_SMALL_NUMERICAL_FIXTURES; NOT_QCS01_SDP'
CONVENTIONS_ID='QCL-MATH-001/v0.2.1'
ORDER_TYPES=('AABB','ABAB','ABBA','BAAB','BABA','BBAA')
DEFAULT_DENSE_HILBERT_GATE=256


def _product(values):
    return int(reduce(mul,values,1))


@dataclass(frozen=True)
class FOLayout:
    n_slots:int=4
    d_p:int=4
    d_slot:int=2
    d_f:int=4

    def __post_init__(self):
        if type(self.n_slots) is not int or not 1<=self.n_slots<=4:
            raise ValueError('n_slots must be an integer 1..4')
        for name in ('d_p','d_slot','d_f'):
            v=getattr(self,name)
            if type(v) is not int or v<1:
                raise ValueError(f'{name} must be a positive integer')

    @property
    def terminal_labels(self):
        return ('P',)+tuple(x for k in range(1,self.n_slots+1)
                            for x in (f'I{k}',f'O{k}'))+('F',)

    @property
    def dimensions(self):
        return (self.d_p,)+(self.d_slot,)*(2*self.n_slots)+(self.d_f,)

    @property
    def terminal_dim(self):
        return _product(self.dimensions)

    def prefix_labels(self,k):
        if not 1<=k<=self.n_slots:raise ValueError('Invalid prefix index')
        return ('P',)+tuple(x for j in range(1,k+1)
                            for x in ((f'O{j-1}',f'I{j}') if j>1 else ('I1',)))

    def dim_for(self,label):
        if label=='P':return self.d_p
        if label=='F':return self.d_f
        if label in self.terminal_labels and label not in ('P','F'):
            return self.d_slot
        raise ValueError('Unknown physical tensor axis: '+str(label))

    def shape_for(self,labels):
        d=_product(self.dim_for(x) for x in labels)
        return (d,d)

    def constraint_labels(self):
        # Normalization at P; intermediate order output slices; final output slice.
        return (('P',),)+tuple(self.prefix_labels(k)[:-1] for k in range(2,self.n_slots+1))+(self.terminal_labels[:-1],)

    def symbolic_inventory(self):
        dims=[_product(self.dim_for(x) for x in self.prefix_labels(k))
              for k in range(1,self.n_slots+1)]
        terminal=self.terminal_dim
        full=sum(x*x for x in (*dims,terminal))
        raw_constraints=sum(_product(self.dim_for(x) for x in labels)**2
                            for labels in self.constraint_labels())
        return {'schema':SCHEMA,'n_slots':self.n_slots,
                'terminal_labels':list(self.terminal_labels),
                'terminal_dimensions':list(self.dimensions),
                'prefix_dims':dims,'terminal_dim':terminal,
                'full_psd_block_dims':dims+[terminal],
                'terminal_only_psd_block_dims':[terminal],
                'normalized_terminal_trace':self.d_p*self.d_slot**self.n_slots,
                'full_real_hermitian_variables':full,
                'terminal_only_real_hermitian_variables':terminal**2,
                'exactly_eliminated_real_prefix_variables':sum(x*x for x in dims),
                'removed_percentage':100*sum(x*x for x in dims)/full,
                'raw_equality_entries_unchanged':raw_constraints,
                'terminal_only_complex128_bytes':terminal**2*16,
                'full_complex128_bytes':full*16,
                'algebraic_equivalence':'EXACT_DETERMINISTIC_FO_SINGLE_FIXED_ORDER',
                'largest_psd_dimension_reduced':False,
                'canonicalization_observed':False,'solver_observed':False,
                'memory_estimate_available':False}


def _validate_dense_layout(layout,max_hilbert_dim):
    if type(max_hilbert_dim) is not int or max_hilbert_dim<1:
        raise ValueError('max_hilbert_dim must be a positive integer')
    if layout.terminal_dim>max_hilbert_dim:
        raise MemoryError(f'Full FO terminal Hilbert dim={layout.terminal_dim} exceeds safe gate={max_hilbert_dim}; no dense allocation')


def _matrix(a,labels,layout):
    a=np.asarray(a,dtype=np.complex128)
    expected=layout.shape_for(labels)
    if a.shape!=expected or not np.isfinite(a).all():
        raise ValueError(f'Expected finite {expected} for {labels}, got {a.shape}')
    return a


def _trace(a,labels,remove,layout):
    """Trace named tensor factors, including on arbitrary non-Hermitian matrices."""
    labels=list(labels)
    dims=list(layout.dim_for(x) for x in labels)
    arr=_matrix(a,labels,layout).reshape(tuple(dims+dims))
    for label in remove:
        idx=labels.index(label)
        arr=np.trace(arr,axis1=idx,axis2=idx+len(labels))
        labels.pop(idx);dims.pop(idx)
    d=_product(dims)
    return arr.reshape((d,d))


def _embed_identity(a,source_labels,target_labels,layout):
    """Adjoint of named partial trace, inserting identity on missing axes."""
    source_labels=tuple(source_labels);target_labels=tuple(target_labels)
    if len(set(source_labels))!=len(source_labels) or len(set(target_labels))!=len(target_labels):
        raise ValueError('Repeated tensor axes')
    if not set(source_labels).issubset(target_labels):
        raise ValueError('Source physical axes must be preserved')
    arr=_matrix(a,source_labels,layout)
    missing=tuple(s for s in target_labels if s not in source_labels)
    dm=_product(layout.dim_for(s) for s in missing)
    res=np.kron(arr,np.eye(dm,dtype=complex))
    all_labels=source_labels+missing
    shape=[layout.dim_for(s) for s in all_labels]
    n=len(all_labels)
    ind=[all_labels.index(s) for s in target_labels]
    return res.reshape(tuple(shape+shape)).transpose(tuple(ind+[n+i for i in ind])).reshape(layout.shape_for(target_labels))


def reduce_prefixes(w,layout,*,max_hilbert_dim=DEFAULT_DENSE_HILBERT_GATE):
    """R_n=(Tr_{F,O_n} W)/d_O_n; R_{k-1}=(Tr_{I_k,O{k-1}} R_k)/d_O{k-1}.

    W>=0 implies every R_k>=0, because normalized partial traces are CP.
    """
    _validate_dense_layout(layout,max_hilbert_dim)
    matrix=_matrix(w,layout.terminal_labels,layout)
    n=layout.n_slots;ds=layout.d_slot
    prefixes=[None]*n
    prefixes[n-1]=_trace(matrix,layout.terminal_labels,(f'O{n}','F'),layout)/ds
    for k in range(n,1,-1):
        prefixes[k-2]=_trace(prefixes[k-1],layout.prefix_labels(k),(f'O{k-1}',f'I{k}'),layout)/ds
    return tuple(prefixes)


def full_causal_linear_map(w,layout,*,max_hilbert_dim=DEFAULT_DENSE_HILBERT_GATE):
    """Linear map A(W), with b=(identity on P, zero, ..., zero)."""
    prefixes=reduce_prefixes(w,layout,max_hilbert_dim=max_hilbert_dim)
    out=[_trace(prefixes[0],layout.prefix_labels(1),('I1',),layout)]
    ds=layout.d_slot
    for k in range(2,layout.n_slots+1):
        lhs=_trace(prefixes[k-1],layout.prefix_labels(k),(f'I{k}',),layout)
        rhs=np.kron(prefixes[k-2],np.eye(ds,dtype=complex))
        out.append(lhs-rhs)
    lhs=_trace(w,layout.terminal_labels,('F',),layout)
    out.append(lhs-np.kron(prefixes[-1],np.eye(ds,dtype=complex)))
    return tuple(out)


def equality_residuals(w,layout,*,max_hilbert_dim=DEFAULT_DENSE_HILBERT_GATE,psd_check=True,tol=1e-9):
    """Numeric-only independent full-FO causal feasibility smoke test.

    The full prefix cone is redundant after elimination. This test does NOT
    claim exact PSD from floating-point eigvalsh, nor prove a solver result.
    """
    constraints=full_causal_linear_map(w,layout,max_hilbert_dim=max_hilbert_dim)
    residual=[float(np.linalg.norm(constraints[0]-np.eye(layout.d_p),'fro'))]
    residual.extend(float(np.linalg.norm(x,'fro')) for x in constraints[1:])
    a=_matrix(w,layout.terminal_labels,layout)
    herm=float(np.linalg.norm(a-a.conj().T,'fro'))
    min_eig=(float(np.linalg.eigvalsh((a+a.conj().T)/2).min()) if psd_check else None)
    valid=(max(residual)<=tol and herm<=tol and (not psd_check or min_eig>=-tol))
    return {'valid_numeric':bool(valid),'tolerance':tol,
            'max_causal_frobenius_residual':max(residual),
            'causal_frobenius_residuals':residual,
            'max_hermiticity_frobenius_residual':herm,
            'min_terminal_psd_eigenvalue':min_eig,
            'prefix_psd_implied_analytically_by_partial_trace':True,
            'numeric_not_rigorous':True}


def full_causal_adjoint(y,layout,*,max_hilbert_dim=DEFAULT_DENSE_HILBERT_GATE):
    """True complex-Hilbert-Schmidt adjoint A*: (Y0,Y2,...,Yn,YF)->W.

    This is the adjoint of full_causal_linear_map (linear A, not A-b),
    including the reverse propagation through all normalized partial traces.
    Requires a small dense terminal for testing; NO 4096x4096 CT build.
    """
    _validate_dense_layout(layout,max_hilbert_dim)
    labels=layout.constraint_labels()
    if len(y)!=len(labels):raise ValueError('Wrong number of constraint dual blocks')
    duals=tuple(_matrix(v,label,layout) for v,label in zip(y,labels))
    g=[np.zeros(layout.shape_for(layout.prefix_labels(k)),complex)
       for k in range(1,layout.n_slots+1)]
    ds=layout.d_slot
    # Final constraint: Tr_F W - Rn ⊗ I_On.
    gw=_embed_identity(duals[-1],labels[-1],layout.terminal_labels,layout)
    g[-1]-=_trace(duals[-1],labels[-1],(f'O{layout.n_slots}',),layout)
    # Intermediate constraints indexed by k>=2.
    for k in range(2,layout.n_slots+1):
        dual=duals[k-1]
        g[k-1]+=_embed_identity(dual,labels[k-1],layout.prefix_labels(k),layout)
        g[k-2]-=_trace(dual,labels[k-1],(f'O{k-1}',),layout)
    # First constraint Tr_I1 R1.
    g[0]+=_embed_identity(duals[0],labels[0],layout.prefix_labels(1),layout)
    # Reverse mode through R_{k-1}=(Tr_O{k-1},I{k} R_k)/ds.
    for k in range(2,layout.n_slots+1):
        g[k-1]+=_embed_identity(g[k-2],layout.prefix_labels(k-1),layout.prefix_labels(k),layout)/ds
    # Reverse mode through Rn=(Tr_On,F W)/ds.
    gw+=_embed_identity(g[-1],layout.prefix_labels(layout.n_slots),layout.terminal_labels,layout)/ds
    return gw


def hs_pairing(a,b):
    return sum((np.vdot(x,z) for x,z in zip(a,b)),0j)


def verify_adjoint(w,duals,layout,*,max_hilbert_dim=DEFAULT_DENSE_HILBERT_GATE):
    a=full_causal_linear_map(w,layout,max_hilbert_dim=max_hilbert_dim)
    lhs=hs_pairing(a,duals)
    rhs=np.vdot(w,full_causal_adjoint(duals,layout,max_hilbert_dim=max_hilbert_dim))
    return {'lhs_real':float(lhs.real),'lhs_imag':float(lhs.imag),
            'rhs_real':float(rhs.real),'rhs_imag':float(rhs.imag),
            'absolute_error':float(abs(lhs-rhs))}


def explicit_memoryless_terminal(layout,*,max_hilbert_dim=DEFAULT_DENSE_HILBERT_GATE):
    """Normalized feasible small FO witness, no QCS-01 CT dense construction.

    Pre P->I1: trace P and prepare |0> (J=I_P⊗|0><0|).
    Bridges Ok->I{k+1}: identity qubit.
    Post On->F: discard On and prepare |0>_F.
    Note: when d_slot !=2 this fixture is intentionally not supported.
    """
    _validate_dense_layout(layout,max_hilbert_dim)
    if layout.d_slot!=2:raise ValueError('Fixture expects qubit slots')
    zero=np.diag([1,0]).astype(complex)
    pre=np.kron(np.eye(layout.d_p),zero)
    vec=np.array([1,0,0,1],complex)
    ident=np.outer(vec,vec.conj())
    end_state=np.zeros((layout.d_f,layout.d_f),complex);end_state[0,0]=1
    post=np.kron(np.eye(2),end_state)
    w=pre
    for _ in range(layout.n_slots-1):w=np.kron(w,ident)
    w=np.kron(w,post)
    return _matrix(w,layout.terminal_labels,layout)
