"""S4.23: trace-slice Frank–Wolfe residual minimization, full matrix equations.

A finite subset of orbit equalities plus the full causal equations defines
a necessary relaxation. The 77-pair system is complete for exact universal
equality on covariant combs, subject to the previous basis theorem.

All computations here are floating point. Neither a tiny residual nor a
positive numerical dual margin is an exact feasibility certificate.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import time
import numpy as np
from .qcs01_fo4_dual_search import herm, spectral_floor, TRACE
from .qcs01_su2_fo4_causal import causal_map, causal_adjoint, causal_rhs, causal_residuals, hs
from .qcs01_su2_reduced import coherent_control_bypass_blocks, inventory, reduced_pairing

SCHEMA='QCL-S4-23-FO4-TRACE-SLICE-FW-1'
THRESHOLD=1e-6


def _norm(c,s):
    return float(np.sqrt(max(0.,_pairing((c,s),(c,s)))))


def _pairing(a,b):
    return float(sum(hs(x,y).real for x,y in zip(a[0],b[0]))+np.vdot(a[1],b[1]).real)


def _subtract(a,b):
    return (tuple({j:x[j]-y[j] for j in x} for x,y in zip(a[0],b[0])),a[1]-b[1])


def _add(a,b,alpha):
    return (tuple({j:x[j]+alpha*y[j] for j in x} for x,y in zip(a[0],b[0])),a[1]+alpha*b[1])


def _validate_count(count):
    if type(count) is not int or not 1<=count<=77:
        raise ValueError('pair_count must be 1..77')


def pair_selection(system,count):
    _validate_count(count)
    indices=np.linspace(0,len(system.representatives)-1,count,dtype=int)
    return tuple(system.representatives[int(i)] for i in indices)


@dataclass
class CachedSystem:
    """Cache the shared-control link kernels, never the full equality matrix."""
    system: object
    pairs: tuple
    operators: tuple
    weight: float
    stage_weights: tuple
    rhs: tuple
    kernel_bytes: int

    def forward(self,x):
        c=causal_map({2*j:v for j,v in x.items()},n_slots=4)
        return (tuple({j:self.stage_weights[i]*herm(v) for j,v in stage.items()}
                      for i,stage in enumerate(c)),
                self.weight*np.stack([herm(op.forward(x)) for op in self.operators]))

    def residual(self,x):
        return _subtract(self.forward(x),self.rhs)

    def adjoint(self,y):
        d=tuple({j:self.stage_weights[i]*v for j,v in stage.items()} for i,stage in enumerate(y[0]))
        a=causal_adjoint(d,n_slots=4)
        out={j:herm(a[2*j]) for j in range(6)}
        for op,z in zip(self.operators,y[1]):
            h=op.adjoint(self.weight*z)
            for j in out:out[j]+=herm(h[j])
        return out


def build_cached(system,*,pair_count=8,switch_weight=1.,causal_weight=1.,balance_stages=False,cache_limit_mib=384):
    _validate_count(pair_count)
    if not all(isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(v) and 1e-3<=v<=1e3
               for v in (switch_weight,causal_weight)):
        raise ValueError('weights must be finite and in [1e-3,1e3]')
    if type(balance_stages) is not bool:raise ValueError('balance_stages must be bool')
    if type(cache_limit_mib) is not int or not 1<=cache_limit_mib<=512:
        raise ValueError('cache_limit_mib must be integer 1..512')
    predicted=pair_count*inventory(4)['real_parameters']*16
    if predicted>cache_limit_mib*1024**2:raise MemoryError('Kernel cache payload exceeds configured budget')
    pairs=pair_selection(system,pair_count)
    ops=tuple(system.pair_operator(p) for p in pairs)
    used=sum(g.nbytes for op in ops for g in op.kernels.values())
    if used>cache_limit_mib*1024**2:raise MemoryError('Measured kernel cache exceeds budget')
    b=causal_rhs(n_slots=4)
    # Optional coordinate-count scaling is a heuristic preconditioner, not
    # an invariant norm or a change to the exact equality set.
    sw=tuple(float(causal_weight/(np.sqrt(sum(v.size for v in stage.values())) if balance_stages else 1.))
             for stage in b)
    w=float(switch_weight/np.sqrt(pair_count))
    rhs=(tuple({j:sw[i]*x for j,x in stage.items()} for i,stage in enumerate(b)),
         w*np.stack([herm(op.target) for op in ops]))
    return CachedSystem(system,pairs,ops,w,sw,rhs,used)


def trace_slice_audit(x,*,tol=1e-8):
    specs=inventory(4)['sectors']
    if set(x)!=set(range(6)):raise ValueError('Invalid spin keys')
    min_eig=float('inf');trace=0.;herm_err=0.
    for spec in specs:
        j=spec['spin'];v=np.asarray(x[j],complex);d=spec['psd_block_dim']
        if v.shape!=(d,d) or not np.isfinite(v).all():raise ValueError('Invalid candidate shape or values')
        herm_err=max(herm_err,float(np.linalg.norm(v-v.conj().T,'fro')))
        min_eig=min(min_eig,float(np.linalg.eigvalsh(herm(v)).min()))
        trace+=(2*j+1)*np.trace(v).real
    return {'trace':float(trace),'min_eigenvalue':min_eig,'hermiticity_error':herm_err,
            'valid_numeric':bool(abs(trace-TRACE)<=tol and min_eig>=-tol and herm_err<=tol)}


def evaluate(cached,x):
    """One support-oracle call. Lower bound is for the SCALED residual norm.

    r=M X-b, H=M* r, m=min eig(H_j/(2j+1)).
    For all exact PSD trace-slice Z, <r,M Z-b> >= 64m-<r,b>.
    Dividing by ||r|| gives a lower bound on the minimum residual norm.
    Numeric arithmetic is not a certified bound.
    """
    r=cached.residual(x)
    return _evaluate_residual(cached,r)


def _evaluate_residual(cached,r):
    norm=_norm(*r)
    h=cached.adjoint(r)
    floor,_,atom=spectral_floor(h)
    raw=float(TRACE*floor-_pairing(r,cached.rhs))
    signed=float(raw/norm) if norm>1e-15 else 0.
    gap=float(norm*norm-raw)
    return {'weighted_residual_norm':norm,'objective_half_squared':.5*norm*norm,
            'raw_dual_margin':raw,'signed_numeric_lower_bound':signed,
            'fw_gap':gap,'numeric_separation_candidate':bool(signed>THRESHOLD),
            'rigorous_bound':False},atom,r


def fw_step(cached,x,metrics,atom,r):
    """Exact quadratic line search along the feasible PSD trace-slice segment."""
    delta=_subtract(cached.forward(atom),cached.forward(x))
    d2=_pairing(delta,delta)
    alpha=float(np.clip(-_pairing(r,delta)/d2,0,1)) if d2>1e-30 else 0.
    new={j:herm(v+alpha*(atom[j]-v)) for j,v in x.items()}
    return new,_add(r,delta,alpha),alpha


def run(cached,*,iterations=100,max_seconds=180.,log_every=10,on_progress=None):
    if type(iterations) is not int or not 1<=iterations<=2000:raise ValueError('iterations must be 1..2000')
    if type(log_every) is not int or not 1<=log_every<=2000:raise ValueError('log_every must be 1..2000')
    if not isinstance(max_seconds,(int,float)) or isinstance(max_seconds,bool) or not math.isfinite(max_seconds) or not 1<=max_seconds<=1800:
        raise ValueError('max_seconds must be 1..1800')
    start=time.monotonic()
    x=coherent_control_bypass_blocks(4)
    if not trace_slice_audit(x)['valid_numeric']:raise AssertionError('Invalid initial trace-slice witness')
    best=None;best_x=None;history=[];completed=0
    initial=None;last=None
    for k in range(iterations+1):
        # Recompute residual from blocks every iteration: no accumulated drift.
        metrics,atom,r=evaluate(cached,x)
        if initial is None:initial=metrics.copy()
        if best is None or metrics['signed_numeric_lower_bound']>best['signed_numeric_lower_bound']:
            best=metrics.copy();best_x={j:v.copy() for j,v in x.items()}
        last=metrics
        stop=(k==iterations or time.monotonic()-start>=max_seconds or metrics['weighted_residual_norm']<=1e-10)
        if k%log_every==0 or stop:
            row={'iteration':k,**metrics,'best_signed_numeric_lower_bound':best['signed_numeric_lower_bound'],
                 'wall_seconds':time.monotonic()-start}
            history.append(row)
            if on_progress is not None:on_progress(row)
        if stop:break
        next_x,_,alpha=fw_step(cached,x,metrics,atom,r)
        if alpha<=1e-15:
            # No meaningful descent in this numeric oracle; not a proof.
            if history[-1]['iteration']!=k:
                history.append({'iteration':k,**metrics,'best_signed_numeric_lower_bound':best['signed_numeric_lower_bound'],'wall_seconds':time.monotonic()-start})
            break
        x=next_x
        completed+=1
    return {'primal':x,'dual_source':best_x,'initial':initial,'best_dual':best,'final':last,
            'history':history,'iterations_completed':completed,'wall_seconds':time.monotonic()-start,
            'soft_deadline_reached':time.monotonic()-start>=max_seconds}


def audit(cached,x):
    causal=causal_residuals({2*j:v for j,v in x.items()},n_slots=4,tol=1e-5)
    raw=[float(np.linalg.norm(op.residual(x),'fro')) for op in cached.operators]
    return {'trace_slice':trace_slice_audit(x),'causal':causal,
            'max_switch_frobenius_residual':max(raw),'pairs_checked':len(raw),
            'all_orbits_checked':len(raw)==77,
            'numeric_candidate_matches_all_orbits':bool(len(raw)==77 and causal['valid_numeric'] and max(raw)<=1e-5),
            'rigorous_certificate':False}
