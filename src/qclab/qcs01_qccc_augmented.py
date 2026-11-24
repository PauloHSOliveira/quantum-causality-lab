"""S6.5 bounded adaptive QC-CC dual search; no rigorous claim."""
from __future__ import annotations
import time
import numpy as np
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_fo4_augmented import _limits
from .qcs01_mix_cone import uniform_bypass, mix_trace_audit, mix_spectral_floor
from .qcs01_qccc_operator import pairing
from .qcs01_mix_operator import herm
from .qcs01_qccc_causal import pairing as causal_pair
from .qcs01_su2_fo4_causal import hs

SCHEMA="QCL-S6-05-QCCC-AUGMENTED-1"
THRESHOLD=1e-6


def causal_add(a,b,alpha):
    if set(a)!=set(b):
        raise ValueError("Mismatched history families")
    return {h:{j:herm(v+alpha*b[h][j]) for j,v in s.items()} for h,s in a.items()}


def zero_multipliers(op):
    return {h:{j:np.zeros_like(v) for j,v in s.items()} for h,s in op.rhs()[0].items()}


def direction(residual,multipliers,rho):
    c,s=residual
    # Average squared switch residual over test pairs. The archived
    # multiplier is in UNscaled operator coordinates, ready for replay.
    return causal_add(multipliers,c,rho),s.copy()/len(s)


def objective(residual,multipliers,rho):
    c,s=residual
    return float(.5*np.vdot(s,s).real/len(s)+causal_pair(multipliers,c)+.5*rho*causal_pair(c,c))


def dual_metrics(op,y,*,floor=None):
    if floor is None:
        floor,_,_=mix_spectral_floor(op.adjoint(y))
    root_beta=causal_pair(y[0],op.rhs()[0])
    switch_beta=float(np.vdot(y[1],op.target).real)
    beta=root_beta+switch_beta
    norm=float(np.sqrt(max(0.,pairing(y,y))))
    raw=float(64*floor-beta)
    signed=raw/norm if norm>1e-15 else 0.
    return {"weighted_spectral_floor":float(floor),"rhs_pairing":beta,"causal_rhs_pairing":root_beta,"switch_rhs_pairing":switch_beta,
            "direction_norm":norm,"raw_dual_margin":raw,
            "signed_numeric_lower_bound":signed,
            "numeric_separation_candidate":bool(signed>THRESHOLD and raw>0),
            "rigorous_bound":False}


def line_step(op,x,atom,r,y,rho):
    # One linear map application to the atom, subtract M(x)=r+b.
    ac,asw=op.forward(atom)
    c,s=r
    dc=causal_add(causal_add(ac,c,-1.),op.rhs()[0],-1.)
    ds=asw-s-op.target
    slope=pairing(y,(dc,ds))
    denom=float(np.vdot(ds,ds).real/len(ds)+rho*causal_pair(dc,dc))
    alpha=float(np.clip(-slope/denom,0.,1.)) if denom>1e-30 else (1. if slope<0 else 0.)
    return {o:{j:herm(v+alpha*(atom[o][j]-v)) for j,v in x[o].items()} for o in ORDER_TYPES},alpha


def residual_metrics(r):
    c,s=r
    cn=float(np.sqrt(max(0.,causal_pair(c,c))))
    sn=float(np.linalg.norm(s))
    stage={h:float(np.sqrt(sum(np.vdot(v,v).real for v in t.values()))) for h,t in c.items()}
    return {"residual_norm":float(np.hypot(cn,sn)),
            "objective_weighted_residual_norm":float(np.hypot(cn,sn/np.sqrt(len(s)))),
            "causal_norm":cn,"switch_norm":sn,"causal_history_residuals":stage,
            "max_causal_residual":max(stage.values()),
            "max_switch_frobenius_residual":max(float(np.linalg.norm(v,"fro")) for v in s),
            "pairs_checked":len(s)}


def run(op,*,outer=5,inner=30,rho=1.,rho_max=100.,growth=2.,
        progress_ratio=.75,max_seconds=180.,on_progress=None):
    _limits(outer,inner,rho,rho_max,growth,progress_ratio,max_seconds)
    x=uniform_bypass()
    if not mix_trace_audit(x)["valid_numeric"]:
        raise ValueError("Invalid initial trace slice")
    multipliers=zero_multipliers(op)
    start=time.monotonic();deadline=start+max_seconds
    history=[];steps=0;best=None;best_y=None;previous=None
    initial=residual_metrics(op.residual(x))
    current=float(rho)
    for k in range(outer):
        if k and time.monotonic()>=deadline:break
        done=0
        for i in range(inner+1):
            r=op.residual(x)
            y=direction(r,multipliers,current)
            floor,_,atom=mix_spectral_floor(op.adjoint(y))
            metrics=dual_metrics(op,y,floor=floor)
            gap=float(pairing(y,r)-metrics["raw_dual_margin"])
            if best is None or metrics["signed_numeric_lower_bound"]>best["signed_numeric_lower_bound"]:
                best=metrics.copy()
                best_y=({h:{j:v.copy() for j,v in t.items()} for h,t in y[0].items()},y[1].copy())
            if i==inner or time.monotonic()>=deadline or gap<=1e-12:break
            new,alpha=line_step(op,x,atom,r,y,current)
            if alpha<=1e-15:break
            x=new;steps+=1;done+=1
        raw=residual_metrics(r)
        norm=raw["causal_norm"]
        updated=causal_add(multipliers,r[0],current)
        next_rho=min(float(rho_max),current*growth) if previous is not None and norm>progress_ratio*previous else current
        row={"outer_iteration":k+1,"inner_steps":done,"total_inner_steps":steps,
             "rho":current,"rho_next":next_rho,**raw,
             "augmented_objective":objective(r,multipliers,current),
             "inner_fw_gap":gap,"signed_numeric_lower_bound":metrics["signed_numeric_lower_bound"],
             "best_signed_numeric_lower_bound":best["signed_numeric_lower_bound"],
             "best_raw_dual_margin":best["raw_dual_margin"],"wall_seconds":time.monotonic()-start}
        history.append(row)
        if on_progress is not None:on_progress(row)
        multipliers=updated;current=next_rho;previous=norm
        if (raw["max_causal_residual"]<=1e-5 and raw["max_switch_frobenius_residual"]<=1e-5) or time.monotonic()>=deadline:break
    return {"primal":x,"dual_direction":best_y,"best_dual":best,
            "initial":initial,"final":residual_metrics(op.residual(x)),
            "primal_trace_audit":mix_trace_audit(x),"history":history,
            "inner_steps_completed":steps,"outer_iterations_completed":len(history),
            "wall_seconds":time.monotonic()-start,"soft_deadline_reached":time.monotonic()>=deadline}
