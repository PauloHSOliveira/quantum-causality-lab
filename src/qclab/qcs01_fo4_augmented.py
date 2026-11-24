"""S4.24: augmented Lagrangian on the trace-normalized PSD slice.

All causal stages enter the augmented Lagrangian; full switch matrices
enter a least-squares objective. Inner Frank-Wolfe iterates preserve the
weighted trace and PSD in exact arithmetic, NOT causality. No conic solver.
All bounds and audits are numerical, never rigorous certificates.
"""
from __future__ import annotations
import math
import time
import numpy as np
from .qcs01_fo4_fw import _pairing, _subtract, _add, _norm, audit, trace_slice_audit
from .qcs01_fo4_dual_search import herm, spectral_floor, zero_duals, TRACE
from .qcs01_su2_reduced import coherent_control_bypass_blocks

SCHEMA='QCL-S4-24-FO4-AUGMENTED-LAGRANGIAN-1'
THRESHOLD=1e-6
TOL=1e-5


def _copy(x):
    return {j:v.copy() for j,v in x.items()}


def _causal_pair(a,b):
    return float(sum(np.vdot(x[j],y[j]).real for x,y in zip(a,b) for j in x))


def _causal_add(a,b,factor):
    return tuple({j:herm(x[j]+factor*y[j]) for j in x} for x,y in zip(a,b))


def _causal_norm(a):
    return float(np.sqrt(max(0.,_causal_pair(a,a))))


def objective(residual,multipliers,rho):
    c,s=residual
    return float(.5*np.vdot(s,s).real+_causal_pair(multipliers,c)+.5*rho*_causal_pair(c,c))


def direction(residual,multipliers,rho):
    c,s=residual
    return _causal_add(multipliers,c,rho),s.copy()


def dual_metrics(cached,y,*,floor=None):
    """Numerical support inequality for ANY Hermitian equality direction.

    With scaled operator M, b, and weighted trace 64,
    inf_X <y,M X-b> = 64 min_j eig_min((M*y)_j/(2j+1)) - <y,b>.
    Divide by ||y|| for a signed estimate of the minimum residual norm.
    This is a numerical estimate, not a verified rounding enclosure.
    """
    n=_norm(*y)
    if floor is None:
        floor,_,_=spectral_floor(cached.adjoint(y))
    raw=float(TRACE*floor-_pairing(y,cached.rhs))
    signed=float(raw/n) if n>1e-15 else 0.
    return {'direction_norm':n,'raw_dual_margin':raw,'signed_numeric_lower_bound':signed,
            'numeric_separation_candidate':bool(signed>THRESHOLD),'rigorous_bound':False}


def inner_evaluate(cached,x,multipliers,rho):
    r=cached.residual(x)
    y=direction(r,multipliers,rho)
    floor,_,atom=spectral_floor(cached.adjoint(y))
    d=dual_metrics(cached,y,floor=floor)
    gap=float(_pairing(y,r)-d['raw_dual_margin'])
    return {'augmented_objective':objective(r,multipliers,rho),
            'inner_fw_gap':gap,**d},atom,r,y


def inner_step(cached,x,atom,residual,multipliers,rho):
    """Minimize quadratic L along the PSD trace-slice segment exactly."""
    delta=_subtract(cached.forward(atom),_add(residual,cached.rhs,1.))
    y=direction(residual,multipliers,rho)
    denom=float(np.vdot(delta[1],delta[1]).real+rho*_causal_pair(delta[0],delta[0]))
    slope=_pairing(y,delta)
    alpha=float(np.clip(-slope/denom,0.,1.)) if denom>1e-30 else (1. if slope<0. else 0.)
    return {j:herm(v+alpha*(atom[j]-v)) for j,v in x.items()},alpha


def residual_metrics(cached,x,r=None):
    if r is None:r=cached.residual(x)
    c,s=r
    # Undo positive coordinate scaling. Comparison is against S4.23 raw
    # per-stage Frobenius norms and per-pair Frobenius switch residuals.
    causal=[float(np.sqrt(sum(np.vdot(v,v).real for v in stage.values()))/cached.stage_weights[i])
            for i,stage in enumerate(c)]
    switch=[float(np.linalg.norm(v,'fro')/cached.weight) for v in s]
    return {'weighted_residual_norm':_norm(c,s),'scaled_causal_norm':_causal_norm(c),
            'scaled_switch_norm':float(np.linalg.norm(s)),
            'causal_stage_residuals':causal,'max_causal_residual':max(causal),
            'max_switch_frobenius_residual':max(switch),
            'pairs_checked':len(switch)}


def _limits(outer,inner,rho,rho_max,growth,progress_ratio,max_seconds):
    if type(outer) is not int or not 1<=outer<=100:raise ValueError('outer must be 1..100')
    if type(inner) is not int or not 1<=inner<=2000:raise ValueError('inner must be 1..2000')
    vals=(rho,rho_max,growth,progress_ratio,max_seconds)
    if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) for v in vals):
        raise ValueError('Finite real search settings required')
    if not 1e-4<=rho<=rho_max<=1e4 or not 1<growth<=10 or not 0<progress_ratio<1 or not 1<=max_seconds<=1800:
        raise ValueError('Invalid penalty or time settings')


def run(cached,*,outer=5,inner=20,rho=1.,rho_max=100.,growth=2.,progress_ratio=.75,
        max_seconds=180.,initial=None,on_progress=None):
    _limits(outer,inner,rho,rho_max,growth,progress_ratio,max_seconds)
    x=coherent_control_bypass_blocks(4) if initial is None else _copy(initial)
    if not trace_slice_audit(x)['valid_numeric']:raise ValueError('Invalid initial PSD trace-slice point')
    initial_x=_copy(x)
    multipliers=zero_duals()
    start=time.monotonic();deadline=start+max_seconds
    history=[];steps=0;best=None;best_y=None;previous=None
    initial_metrics=residual_metrics(cached,x)
    current_rho=float(rho)
    for k in range(outer):
        if k and time.monotonic()>=deadline:break
        started=0
        # Best dual directions are retained even when negative, independent
        # of the current AL penalty. No clipping to zero.
        for i in range(inner+1):
            metrics,atom,r,y=inner_evaluate(cached,x,multipliers,current_rho)
            if best is None or metrics['signed_numeric_lower_bound']>best['signed_numeric_lower_bound']:
                best={key:metrics[key] for key in ('direction_norm','raw_dual_margin','signed_numeric_lower_bound',
                                                  'numeric_separation_candidate','rigorous_bound')}
                best_y=(tuple({j:v.copy() for j,v in stage.items()} for stage in y[0]),y[1].copy())
            if i==inner or time.monotonic()>=deadline or metrics['inner_fw_gap']<=1e-12:break
            new,alpha=inner_step(cached,x,atom,r,multipliers,current_rho)
            if alpha<=1e-15:break
            x=new;steps+=1;started+=1
        raw=residual_metrics(cached,x,r)
        # Evaluate with OLD multipliers and rho, then update multipliers.
        updated=_causal_add(multipliers,r[0],current_rho)
        norm=_causal_norm(r[0])
        next_rho=current_rho
        if previous is not None and norm>progress_ratio*previous:
            next_rho=min(float(rho_max),current_rho*growth)
        row={'outer_iteration':k+1,'inner_steps':started,'total_inner_steps':steps,
             'rho':current_rho,'rho_next':next_rho,'multiplier_norm_before':_causal_norm(multipliers),
             'multiplier_norm_after':_causal_norm(updated),**raw,
             'augmented_objective':metrics['augmented_objective'],'inner_fw_gap':metrics['inner_fw_gap'],
             'signed_numeric_lower_bound':metrics['signed_numeric_lower_bound'],
             'best_signed_numeric_lower_bound':best['signed_numeric_lower_bound'],
             'wall_seconds':time.monotonic()-start}
        history.append(row)
        if on_progress is not None:on_progress(row)
        multipliers=updated;current_rho=next_rho;previous=norm
        if (raw['max_causal_residual']<=TOL and raw['max_switch_frobenius_residual']<=TOL) or time.monotonic()>=deadline:
            break
    final=residual_metrics(cached,x)
    return {'primal':x,'initial_primal':initial_x,'dual_direction':best_y,
            'initial':initial_metrics,'final':final,'best_dual':best,
            'history':history,'inner_steps_completed':steps,'outer_iterations_completed':len(history),
            'wall_seconds':time.monotonic()-start,'soft_deadline_reached':time.monotonic()>=deadline,
            'primal_audit':audit(cached,x)}
