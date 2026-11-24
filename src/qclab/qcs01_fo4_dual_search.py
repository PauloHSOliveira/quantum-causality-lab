"""S4.22: adaptive scalar cuts and trace-normalized numerical dual search.

For X_j PSD and sum_j (2j+1) Tr(X_j)=64, let M(X) collect causal
equalities and selected switch scalar equalities, with RHS b. For any
Hermitian causal multipliers and real cut weights y,

    <y,M(X)-b> >= 64 min_j lambda_min((M* y)_j/(2j+1)) - <y,b>.

A strictly positive *rigorously bounded* right-hand side would exclude
even this relaxation. Floating point eigenvalues and link coefficients
are not rigorous bounds. Never promote this search to FO infeasibility.
No CVXPY, SCS or Clarabel solve, no full equality matrix.
"""
from __future__ import annotations
import math
import time
import numpy as np
from scipy.linalg import eigh
from .qcs01_fo4_orbit_system import cut_coefficients, MAX_CUTS
from .qcs01_su2_fo4_causal import causal_map, causal_rhs, causal_adjoint, hs
from .qcs01_su2_reduced import inventory, reduced_pairing, coherent_control_bypass_blocks

SCHEMA='QCL-S4-22-FO4-NUMERIC-DUAL-SEARCH-1'
TRACE=64.
MARGIN_THRESHOLD=1e-6


def herm(x):
    return (x+x.conj().T)/2


def zero_duals():
    return tuple({j:np.zeros_like(x) for j,x in stage.items()} for stage in causal_rhs(n_slots=4))


def multiplier_norm(duals,weights):
    return float(np.sqrt(sum(np.vdot(x,x).real for stage in duals for x in stage.values())+
                         np.dot(weights,weights)))


def _validate_duals(duals,weights,n_cuts):
    rhs=causal_rhs(n_slots=4)
    if len(duals)!=len(rhs):raise ValueError('Wrong causal multiplier stages')
    for d,b in zip(duals,rhs):
        if set(d)!=set(b):raise ValueError('Wrong causal multiplier sectors')
        for j,x in d.items():
            x=np.asarray(x,complex)
            if x.shape!=b[j].shape or not np.isfinite(x).all() or np.linalg.norm(x-x.conj().T,'fro')>1e-10:
                raise ValueError('Expected finite Hermitian causal multipliers')
    w=np.asarray(weights)
    if w.shape!=(n_cuts,) or np.iscomplexobj(w) or not np.isfinite(w).all():
        raise ValueError('Expected finite real scalar-cut weights')
    return w.astype(float)


def spectral_floor(blocks,*,trace=TRACE):
    """Numeric support-function minimum over the weighted-trace PSD slice.

    Returns the minimum eigenvalue, per-sector minima, and a minimizing
    rank-one block family. Uses the unweighted HS coordinates consistently.
    """
    if not isinstance(trace,(int,float)) or not math.isfinite(trace) or trace<=0:
        raise ValueError('Positive trace required')
    if not blocks:raise ValueError('Need PSD sectors')
    floors={}
    best=None
    for j,x in sorted(blocks.items()):
        x=np.asarray(x,complex)
        if type(j) is not int or j<0 or x.ndim!=2 or x.shape[0]!=x.shape[1] or not x.size or not np.isfinite(x).all():
            raise ValueError('Invalid sector')
        if np.linalg.norm(x-x.conj().T,'fro')>1e-9:
            raise ValueError('Expected Hermitian dual slack')
        values,vectors=eigh(herm(x)/(2*j+1),subset_by_index=[0,0],check_finite=False)
        floors[j]=float(values[0])
        if best is None or floors[j]<best[0]:
            best=(floors[j],j,vectors[:,0])
    floor,j,v=best
    minimizer={k:np.zeros_like(x,dtype=complex) for k,x in blocks.items()}
    minimizer[j]=trace/(2*j+1)*np.outer(v,v.conj())
    return floor,floors,minimizer


def evaluate_dual(coefficients,duals,weights):
    """Recompute numerical margin from causal and switch cut multipliers."""
    coefficients=tuple(coefficients)
    if not 1<=len(coefficients)<=MAX_CUTS:raise ValueError('Expected 1..8 cuts')
    w=_validate_duals(duals,weights,len(coefficients))
    a=causal_adjoint(duals,n_slots=4)
    h={j:herm(a[2*j]) for j in range(6)}
    rhs=sum(hs(y,b).real for y,b in zip(duals,causal_rhs(n_slots=4)))
    for alpha,(blocks,value) in zip(w,coefficients):
        if set(blocks)!=set(h) or not np.isfinite(value):raise ValueError('Malformed cut coefficients')
        for j in h:
            x=np.asarray(blocks[j],complex)
            if x.shape!=h[j].shape or not np.isfinite(x).all() or np.linalg.norm(x-x.conj().T,'fro')>1e-10:
                raise ValueError('Malformed cut sector')
            h[j]+=alpha*x
        rhs+=float(alpha*value)
    floor,sector_floors,minimizer=spectral_floor(h)
    margin=float(TRACE*floor-rhs)
    metrics={'numeric_weighted_min_eigenvalue':floor,
             'numeric_sector_weighted_min_eigenvalues':{str(j):v for j,v in sector_floors.items()},
             'rhs_pairing':float(rhs),'numeric_margin':margin,
             'physical_trace':TRACE,
             'rigorous_lower_bound':False,
             'numeric_separation_candidate':bool(margin>MARGIN_THRESHOLD)}
    return metrics,minimizer


def select_cut(system,blocks,pairs,used=(),*,deadline=None):
    """Scan a bounded set; select the largest Hermitian output residual.

    A cut direction is valid for exact equality even if the trial PSD
    matrix is not causal. Never interpret the trial as a feasible comb.
    """
    selected=None
    for pair in pairs:
        if deadline is not None and time.monotonic()>=deadline:break
        if pair in used:continue
        op=system.pair_operator(pair)
        residual=herm(op.residual(blocks))
        norm=float(np.linalg.norm(residual,'fro'))
        if selected is None or norm>selected[0]:
            direction=residual/norm if norm>1e-12 else herm(op.target)/np.linalg.norm(op.target,'fro')
            selected=(norm,pair,direction)
    return selected


def _gradient(coefficients,x):
    a=causal_map({2*j:b for j,b in x.items()},n_slots=4)
    rhs=causal_rhs(n_slots=4)
    g=tuple({j:herm(v-rhs[i][j]) for j,v in stage.items()} for i,stage in enumerate(a))
    w=np.array([reduced_pairing(h,x).real-b for h,b in coefficients],float)
    return g,w


def _projected_step(duals,weights,g,gw,step):
    norm=multiplier_norm(g,gw)
    if norm<=1e-15:return duals,weights
    d=tuple({j:herm(x+step*s[j]/norm) for j,x in stage.items()}
            for stage,s in zip(duals,g))
    w=weights+step*gw/norm
    scale=max(1.,multiplier_norm(d,w))
    return tuple({j:x/scale for j,x in stage.items()} for stage in d),w/scale


def search(system,*,rounds=2,iterations=20,scan_pairs=8,max_seconds=180.,on_round=None):
    """Heuristic projected subgradient search; bounded counts, soft deadline.

    The dual is concave as a minimum of affine functionals. Extreme PSD
    trace-slice minimizers give subgradients. Their average is used solely
    to select the next cut, not as a physical witness.
    """
    if type(rounds) is not int or not 1<=rounds<=MAX_CUTS:raise ValueError('rounds must be 1..8')
    if type(iterations) is not int or not 1<=iterations<=200:raise ValueError('iterations must be 1..200')
    if type(scan_pairs) is not int or not rounds<=scan_pairs<=77:raise ValueError('scan_pairs must be rounds..77')
    if not isinstance(max_seconds,(int,float)) or isinstance(max_seconds,bool) or not math.isfinite(max_seconds) or not 1<=max_seconds<=1800:
        raise ValueError('max_seconds must be 1..1800 (soft deadline)')
    start=time.monotonic();deadline=start+max_seconds
    # Spread scans across the deterministic list rather than only its prefix.
    indices=np.linspace(0,len(system.representatives)-1,scan_pairs,dtype=int)
    pairs=tuple(system.representatives[i] for i in indices)
    trial=coherent_control_bypass_blocks(4)
    cuts=[];coefficients=[];history=[]
    best_d=zero_duals();best_w=np.zeros(0);best=None
    for r in range(rounds):
        chosen=select_cut(system,trial,pairs,tuple(p for p,_ in cuts),deadline=deadline)
        if chosen is None or time.monotonic()>=deadline:break
        residual,pair,direction=chosen
        cuts.append((pair,direction));coefficients.append(cut_coefficients(system,pair,direction))
        best_w=np.append(best_w,0.)
        # Include the zero multiplier (margin 0) and previous best.
        best,_=evaluate_dual(coefficients,best_d,best_w)
        d=best_d;w=best_w.copy()
        # A nonzero new-cut direction helps avoid the degenerate y=0 oracle.
        w[-1]=1.
        scale=max(1.,multiplier_norm(d,w))
        d=tuple({j:x/scale for j,x in stage.items()} for stage in d);w=w/scale
        average=None;completed=0
        for k in range(iterations):
            if time.monotonic()>=deadline:break
            metrics,x=evaluate_dual(coefficients,d,w)
            if metrics['numeric_margin']>best['numeric_margin']:
                best=metrics;best_d=d;best_w=w.copy()
            completed+=1
            average={j:b.copy() for j,b in x.items()} if average is None else {
                j:average[j]+(b-average[j])/completed for j,b in x.items()}
            if best['numeric_separation_candidate']:break
            g,gw=_gradient(coefficients,x)
            d,w=_projected_step(d,w,g,gw,.75/np.sqrt(k+1))
        if average is not None:trial=average
        record={'round':r+1,'pair':list(pair),'selection_residual':residual,
                'iterations_completed':completed,'best_numeric_margin':best['numeric_margin'],
                'wall_seconds':time.monotonic()-start}
        history.append(record)
        if on_round is not None:on_round(record)
        if best['numeric_separation_candidate'] or time.monotonic()>=deadline:break
    return {'cuts':tuple(cuts),'causal_duals':best_d,'weights':best_w,
            'metrics':best,'history':history,'wall_seconds':time.monotonic()-start,
            'soft_deadline_reached':time.monotonic()>=deadline,
            'scan_pool_pairs':[list(p) for p in pairs],
            'qcs01_status':'UNKNOWN','fo_feasibility':'UNKNOWN'}
