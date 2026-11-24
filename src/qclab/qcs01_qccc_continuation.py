"""Warm-start QC-CC search, separate from hash-bound S6.5 sources.

Reuses verified final primal and best archived dual. This is a new AL
run, not a bitwise checkpoint restart: final penalty/multiplier state
was not saved by S5.4. Retains the old best dual as a baseline.
"""
from __future__ import annotations
import time
from .qcs01_qccc_augmented import (
    ORDER_TYPES, _limits, mix_trace_audit, mix_spectral_floor, direction,
    dual_metrics, pairing, line_step, residual_metrics, causal_add, objective, zero_multipliers,
)

SCHEMA="QCL-S6-05-2-QCCC-CONTINUATION-1"

def run(op,*,initial_primal,seed_direction,outer=5,inner=30,rho=1.,rho_max=100.,growth=2.,
        progress_ratio=.75,max_seconds=180.,on_progress=None):
    _limits(outer,inner,rho,rho_max,growth,progress_ratio,max_seconds)
    x={o:{j:v.copy() for j,v in initial_primal[o].items()} for o in ORDER_TYPES}
    if not mix_trace_audit(x)["valid_numeric"]:
        raise ValueError("Invalid initial trace slice")
    multipliers=causal_add(zero_multipliers(op),seed_direction[0],1.)
    # Best archived direction is a heuristic multiplier seed, NOT the final AL state.
    start=time.monotonic();deadline=start+max_seconds
    history=[];steps=0;best=dual_metrics(op,seed_direction);best_y=seed_direction;previous=None
    seed_metrics=best.copy()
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
            "seed_dual":seed_metrics,"initial":initial,"final":residual_metrics(op.residual(x)),
            "primal_trace_audit":mix_trace_audit(x),"history":history,
            "inner_steps_completed":steps,"outer_iterations_completed":len(history),
            "wall_seconds":time.monotonic()-start,"soft_deadline_reached":time.monotonic()>=deadline}
