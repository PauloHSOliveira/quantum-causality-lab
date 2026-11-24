"""S4.21: exact A5 orbit compression and memory-bounded FO4 equality oracle.

Only universal EXACT equality on covariant FO combs is reduced. The 60x60
A5 product grid contains the existing certified 35x35 basis. Diagonal A5
conjugation yields 77 pair orbits. No approximate minimax inference follows.
The all-orbit oracle is executable; the conic builder is deliberately limited
to scalar necessary equality cuts, not a full-grid solver.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import math
import numpy as np

from .exact import rotations_icosahedron, matmul3, transpose3
from .basis import q5_matrix_float
from .qcs01_fo4_preflight import ORDER_TYPES, validated_basis_manifest
from .qcs01_universal_switch_basis import exact_basis_gate, EXPECTED_SELECTION_SHA
from .qcs01_switch_fo4 import rotation_to_su2
from .qcs01_fo4_pair_operator import make_pair_operator
from .qcs01_su2_reduced import inventory, reduced_pairing, coherent_control_bypass_blocks
from .qcs01_su2_fo4_causal import causal_map, causal_rhs, causal_adjoint, causal_residuals

SCHEMA = 'QCL-S4-21-FO4-A5-ORBIT-EQUALITY-1'
ORBIT_COUNT = 77
MAX_CUTS = 8


@lru_cache(maxsize=1)
def orbit_partition():
    """Exact group conjugation in Q(sqrt(5)); no tolerance or clustering.

    Return (representatives, owner, conjugator). For each ordered pair (i,j),
    owner[i][j] is its representative (a,b), and conjugator[i][j] is an exact
    group index g with (i,j)=(g a g^-1,g b g^-1).
    """
    rotations = rotations_icosahedron()
    if len(rotations) != 60 or len(set(rotations)) != 60:
        raise ValueError('Expected the exact 60-element group')
    index = {r:i for i,r in enumerate(rotations)}
    inv = [index[transpose3(r)] for r in rotations]
    mul = [[index[matmul3(a,b)] for b in rotations] for a in rotations]
    conj = [[mul[mul[g][i]][inv[g]] for i in range(60)] for g in range(60)]
    if any(len(set(row)) != 60 for row in conj):
        raise AssertionError('Conjugation is not a permutation')
    owner = [[None]*60 for _ in range(60)]
    conjugator = [[None]*60 for _ in range(60)]
    reps = []
    for i in range(60):
        for j in range(60):
            if owner[i][j] is not None:
                continue
            rep = (i,j)
            reps.append(rep)
            for g in range(60):
                a,b = conj[g][i],conj[g][j]
                if owner[a][b] not in (None,rep):
                    raise AssertionError('Overlapping conjugation orbits')
                if owner[a][b] is None:
                    owner[a][b],conjugator[a][b] = rep,g
    if len(reps) != ORBIT_COUNT or any(x is None for row in owner for x in row):
        raise AssertionError('Unexpected orbit count or incomplete partition')
    # Independent Burnside count from fixed points of the conjugation action.
    burnside = sum(sum(i == v for i,v in enumerate(row))**2 for row in conj)
    if burnside != 60*ORBIT_COUNT:
        raise AssertionError('Burnside count mismatch')
    return tuple(reps),tuple(map(tuple,owner)),tuple(map(tuple,conjugator))


def capacity():
    """Coefficient storage arithmetic, not a measured solver RSS prediction."""
    n = inventory(4)['real_parameters']
    shared = sum(s['multiplicity']**2 for s in inventory(4)['sectors'])
    return {
        'full_A5_pairs':3600,'frozen_basis_pairs':1225,'orbit_pairs':ORBIT_COUNT,
        'real_hermitian_variables':n,
        'hermitian_output_coordinates_per_pair':256,
        'raw_real_output_equalities_after_orbits':ORBIT_COUNT*256,
        'dense_real_equality_matrix_bytes':ORBIT_COUNT*256*n*8,
        'shared_complex_kernel_bytes_per_pair':16*shared*16,
        'shared_complex_kernel_bytes_all_orbits':ORBIT_COUNT*16*shared*16,
        'streamed_pair_kernels_retained':1,
        'full_explicit_matrix_allowed':False,
        'sparse_causal_operator_available':True,
        'note':'Sizes are raw coefficient storage only; sparse or conic canonical RSS is unmeasured.',
    }


def _noise(eta,lam):
    if not all(isinstance(x,(int,float)) and not isinstance(x,bool) and
               math.isfinite(x) and 0 <= x < 1 for x in (eta,lam)):
        raise ValueError('Fixed eta and lambda must be in [0,1) for rank-35 proof')


@dataclass(frozen=True)
class OrbitSystem:
    order: str
    eta: float
    lam: float
    unitaries: tuple
    representatives: tuple
    frozen_pairs_covered: int

    def _pairs(self,pairs):
        selected=self.representatives if pairs is None else tuple(pairs)
        if not selected or len(set(selected)) != len(selected) or any(p not in self.representatives for p in selected):
            raise ValueError('Require distinct representative pairs')
        return selected

    def pair_operator(self,pair):
        if pair not in self.representatives:
            raise ValueError('Not an orbit representative')
        i,j=pair
        return make_pair_operator(self.order,self.unitaries[i],self.unitaries[j],self.eta,self.lam)

    def forward(self,blocks,*,pairs=None):
        """All selected outputs; one dense per-pair reduced kernel at a time."""
        return np.stack([self.pair_operator(p).forward(blocks) for p in self._pairs(pairs)])

    def target(self,*,pairs=None):
        from .qcs01_switch_fo4 import target_switch
        return np.stack([target_switch(self.unitaries[i],self.unitaries[j],self.eta,self.lam)
                         for i,j in self._pairs(pairs)])

    def adjoint(self,duals,*,pairs=None):
        selected=self._pairs(pairs)
        y=np.asarray(duals,complex)
        if y.shape!=(len(selected),16,16) or not np.isfinite(y).all():
            raise ValueError('Require one finite external dual matrix per selected pair')
        out={s['spin']:np.zeros((s['psd_block_dim'],)*2,complex) for s in inventory(4)['sectors']}
        for p,d in zip(selected,y):
            h=self.pair_operator(p).adjoint(d)
            for j in out:out[j]+=h[j]
        return out

    def residual(self,blocks,*,pairs=None):
        return self.forward(blocks,pairs=pairs)-self.target(pairs=pairs)

    def joint_residual(self,blocks,*,pairs=None):
        """Full affine equality operator: causal + switch, on spin j keys."""
        causal=causal_map({2*j:x for j,x in blocks.items()},n_slots=4)
        rhs=causal_rhs(n_slots=4)
        return tuple({j:x-rhs[i][j] for j,x in stage.items()}
                     for i,stage in enumerate(causal)),self.residual(blocks,pairs=pairs)

    def joint_adjoint(self,causal_duals,switch_duals,*,pairs=None):
        a=causal_adjoint(causal_duals,n_slots=4)
        b=self.adjoint(switch_duals,pairs=pairs)
        return {j:a[2*j]+b[j] for j in b}

    def audit_candidate(self,blocks,*,pairs=None,tol=1e-5):
        if not isinstance(tol,(int,float)) or isinstance(tol,bool) or not 0<tol<=1e-5:
            raise ValueError('Numerical acceptance tolerance must be in (0,1e-5]')
        selected=self._pairs(pairs)
        causal=causal_residuals({2*j:x for j,x in blocks.items()},n_slots=4,tol=tol)
        rows=[]
        for p in selected:
            r=self.pair_operator(p).residual(blocks)
            rows.append({'pair':list(p),'frobenius_residual':float(np.linalg.norm(r,'fro'))})
        max_res=max(row['frobenius_residual'] for row in rows)
        all_orbits=len(selected)==len(self.representatives)
        return {'pairs_checked':len(rows),'all_orbits_checked':all_orbits,
                'max_switch_frobenius_residual':max_res,'causal':causal,
                'numeric_candidate_matches_all_orbits':bool(all_orbits and causal['valid_numeric'] and max_res<=tol),
                'tolerance':float(tol),'per_pair':rows,
                'rigorous_feasibility_certificate':False,'fo_feasibility':'UNKNOWN',
                'qcs01_status':'UNKNOWN'}


def make_system(root,*,order='ABAB',eta,lam):
    _noise(eta,lam)
    if order not in ORDER_TYPES:raise ValueError('Invalid FO order')
    root=Path(root)
    gate=exact_basis_gate(root,recompute_exact=False)
    frozen=validated_basis_manifest(root/'evidence/basis-35-manifest.json')['selection_indices']
    if gate['selection_sha256']!=EXPECTED_SELECTION_SHA:raise AssertionError('Wrong basis')
    reps,owner,_=orbit_partition()
    covered=sum(owner[i][j] in reps for i in frozen for j in frozen)
    if covered!=1225:raise AssertionError('Frozen basis pair coverage failure')
    units=tuple(rotation_to_su2(q5_matrix_float(r)) for r in rotations_icosahedron())
    return OrbitSystem(order,float(eta),float(lam),units,reps,covered)


def make_cuts(system,count):
    """One deterministic Hermitian equality functional per chosen pair."""
    if type(count) is not int or not 1<=count<=MAX_CUTS:raise ValueError('Expected 1..8 cuts')
    blocks=coherent_control_bypass_blocks(4)
    result=[]
    for p in system.representatives[:count]:
        op=system.pair_operator(p)
        y=op.residual(blocks)
        y=(y+y.conj().T)/2
        if np.linalg.norm(y,'fro')<1e-12:y=op.target.copy()
        y=y/np.linalg.norm(y,'fro')
        result.append((p,y))
    return tuple(result)


def cut_coefficients(system,pair,dual):
    """Real HS functional of the exact output equality: <H,X> = rhs."""
    y=np.asarray(dual,complex)
    if y.shape!=(16,16) or not np.isfinite(y).all() or np.linalg.norm(y-y.conj().T,'fro')>1e-10:
        raise ValueError('Expected finite Hermitian 16x16 dual')
    op=system.pair_operator(pair)
    h=op.adjoint(y)
    h={j:(x+x.conj().T)/2 for j,x in h.items()}
    return h,float(np.vdot(y,op.target).real)


def build_cut_sdp(system,cuts,*,allow=False):
    """Necessary relaxation, six PSD sectors + all causal stages + scalar cuts.

    Deliberately not the full 77-pair SDP. No solve/canonicalization here.
    A solution of this relaxation does not establish switch feasibility.
    """
    if allow is not True:raise PermissionError('Explicit cut-SDP assembly opt-in required')
    cuts=tuple(cuts)
    if not 1<=len(cuts)<=MAX_CUTS:raise ValueError('Expected 1..8 cuts')
    import cvxpy as cp
    from .qcs01_su2_fo4_nontrivial_sdp import _cvx_causal_map_fo4
    var={2*s['spin']:cp.Variable((s['psd_block_dim'],)*2,hermitian=True)
         for s in inventory(4)['sectors']}
    constraints=[x >> 0 for x in var.values()]
    for stage,rhs in zip(_cvx_causal_map_fo4(var),causal_rhs(n_slots=4)):
        for j,x in stage.items():constraints.append(x==rhs[j])
    for pair,y in cuts:
        h,b=cut_coefficients(system,pair,y)
        expr=sum(cp.sum(cp.multiply(h[j].conj(),var[2*j])) for j in h)
        constraints.append(cp.real(expr)==b)
    return cp.Problem(cp.Minimize(0),constraints),var


def report_preflight(system):
    return {'schema_version':SCHEMA,'order':system.order,'noise_eta':system.eta,
            'noise_lambda':system.lam,'basis_selection_sha256':EXPECTED_SELECTION_SHA,
            'basis_exact_certificate_recomputed':False,
            'frozen_basis_pairs_covered':system.frozen_pairs_covered,
            'representative_pairs':[list(p) for p in system.representatives],
            'orbit_partition_exact_arithmetic':True,
            'reduction_scope':'UNIVERSAL_EXACT_EQUALITY_ON_SU2_COVARIANT_COMBS_ONLY',
            'capacity':capacity(),'full_explicit_sdp_constructed':False,
            'solver_executed':False,'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}
