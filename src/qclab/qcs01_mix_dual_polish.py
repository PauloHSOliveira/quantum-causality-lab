"""Fixed-switch MIX dual polishing by spectral half-space projections.

Numerical only. For a fixed shared Y and each order o independently,
F_o(z)=64 min_j2 eig_min((D*(z)+L_o*(Y))_j2/(j2+1))-beta.
The global raw margin is min_o F_o. At a minimizing trace-64 atom X,
g=D(X) is a supergradient. To reach target m, every feasible z must
satisfy <g,z-z_current> >= m-F_o(z_current). Project onto that
necessary half-space; retain the best independently for each order.
"""
from __future__ import annotations
import math
import time
import numpy as np
from .qcs01_fo4_preflight import ORDER_TYPES
from .qcs01_mix_cone import (
    global_spectral_floor, homogeneous_causal_map, homogeneous_causal_adjoint,
)
from .qcs01_mix_augmented import dual_metrics
from .qcs01_su2_fo4_causal import hs

SCHEMA="QCL-S5-04-3-MIX-DUAL-POLISH-1"


def validate_settings(iterations, target, max_step, max_seconds):
    if type(iterations) is not int or not 1<=iterations<=10000:
        raise ValueError("iterations must be 1..10000 per order")
    if any(isinstance(v,bool) or not isinstance(v,(float,int)) or not math.isfinite(v)
           for v in (target,max_step,max_seconds)):
        raise ValueError("Expected finite real settings")
    if not 1e-8<=target<=1 or not 1e-6<=max_step<=10 or not 1<=max_seconds<=1800:
        raise ValueError("Invalid target, step cap or soft deadline")


def copy_family(z):
    return tuple({j:v.copy() for j,v in s.items()} for s in z)


def family_pair(a,b):
    return float(sum(hs(x,y).real for x,y in zip(a,b)))


def branch_evaluate(order, link, z, beta):
    a=homogeneous_causal_adjoint(z)
    h={j:a[j]+link[j] for j in a}
    floor,_,atom=global_spectral_floor({order:h})
    return float(64*floor-beta),atom[order]


def projection_step(z,g,gap,max_step):
    norm2=family_pair(g,g)
    if gap<=0 or norm2<=1e-24:
        return copy_family(z),0.
    alpha=min(gap/norm2,max_step/math.sqrt(norm2))
    result=tuple({j:v+alpha*t[j] for j,v in s.items()} for s,t in zip(z,g))
    return result,float(alpha)


def run(op,seed,*,iterations=1000,target=.002,max_step=.1,max_seconds=600.,on_progress=None):
    validate_settings(iterations,target,max_step,max_seconds)
    z,y=seed
    y=y.copy()
    beta=float(np.vdot(y,op.target).real)
    start=time.monotonic()
    deadline=start+max_seconds
    link=op.adjoint((op.rhs()[0],y))
    current={o:copy_family(z[o]) for o in ORDER_TYPES}
    best={o:copy_family(z[o]) for o in ORDER_TYPES}
    floors={}; best_margins={}; initial={}; steps={o:0 for o in ORDER_TYPES}
    atoms={}
    for o in ORDER_TYPES:
        floors[o],atoms[o]=branch_evaluate(o,link[o],current[o],beta)
        initial[o]=best_margins[o]=floors[o]
    history=[]
    stopped=set()
    rounds=0
    for k in range(iterations):
        if time.monotonic()>=deadline:break
        changed=False
        for o in ORDER_TYPES:
            if time.monotonic()>=deadline:break
            if o in stopped or best_margins[o]>=target:continue
            g=homogeneous_causal_map(atoms[o])
            next_z,alpha=projection_step(current[o],g,target-floors[o],max_step)
            if alpha==0:
                stopped.add(o)
                continue
            current[o]=next_z
            floors[o],atoms[o]=branch_evaluate(o,link[o],current[o],beta)
            steps[o]+=1
            changed=True
            if floors[o]>best_margins[o]:
                best_margins[o]=floors[o]
                best[o]=copy_family(current[o])
        rounds=k+1
        if k==0 or rounds%25==0 or not changed or min(best_margins.values())>=target:
            row={"round":rounds,"steps_by_order":steps.copy(),
                 "best_raw_margin_by_order":best_margins.copy(),
                 "best_global_raw_margin":min(best_margins.values()),
                 "wall_seconds":time.monotonic()-start}
            history.append(row)
            if on_progress is not None:on_progress(row)
        if not changed or min(best_margins.values())>=target:break
    # Full independent numerical support evaluations of seed and result.
    seed_metrics=dual_metrics(op,seed)
    metrics=dual_metrics(op,(best,y))
    if metrics["raw_dual_margin"] < seed_metrics["raw_dual_margin"]-1e-9:
        raise ArithmeticError("Polishing unexpectedly worsened raw margin")
    return {"dual_direction":(best,y),"seed_dual":seed_metrics,"best_dual":metrics,
            "initial_raw_margin_by_order":initial,
            "best_raw_margin_by_order":best_margins,"steps_by_order":steps,
            "target_reached_numeric":bool(metrics["raw_dual_margin"]>=target),
            "rounds_completed":rounds,"history":history,
            "wall_seconds":time.monotonic()-start,
            "soft_deadline_reached":time.monotonic()>=deadline}
