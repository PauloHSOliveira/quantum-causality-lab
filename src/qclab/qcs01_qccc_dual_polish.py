"""Fixed-switch global adaptive dual polishing, numerical only.

F(z)=min_{X PSD, Tr_phys X=64} <z,E(X)-b_E>+<Y,L(X)-S>.
At a minimizing atom X, g=E(X)-b_E is a supergradient. The
shared tree variables must be updated jointly, not independently
per leaf as in MIX. A nonpositive margin is inconclusive.
"""
import math
import time
import numpy as np
from .qcs01_mix_dual_polish import validate_settings
from .qcs01_mix_cone import mix_spectral_floor
from .qcs01_qccc_augmented import dual_metrics, zero_multipliers, causal_add
from .qcs01_qccc_causal import causal_adjoint, residual, pairing
from .qcs01_su2_fo4_causal import add

SCHEMA="QCL-S6-05-3-QCCC-DUAL-POLISH-1"


def copy_tree(z):
    return {h:{j:v.copy() for j,v in s.items()} for h,s in z.items()}


def evaluate(op,z,link,switch_beta):
    causal=causal_adjoint(z)
    slacks={h:add(v,link[h]) for h,v in causal.items()}
    floor,_,atom=mix_spectral_floor(slacks)
    beta=pairing(z,op.rhs()[0])+switch_beta
    return float(64*floor-beta),atom


def projection_step(z,g,gap,max_step):
    norm2=pairing(g,g)
    if gap<=0 or norm2<=1e-24:
        return copy_tree(z),0.
    alpha=min(gap/norm2,max_step/math.sqrt(norm2))
    return causal_add(z,g,alpha),float(alpha)


def run(op,seed,*,iterations=1000,target=.002,max_step=.1,max_seconds=600.,on_progress=None):
    validate_settings(iterations,target,max_step,max_seconds)
    z,y=seed
    y=y.copy()
    start=time.monotonic()
    deadline=start+max_seconds
    # Zero causal multipliers, NOT the nonzero adaptive RHS.
    link=op.adjoint((zero_multipliers(op),y))
    beta=float(np.vdot(y,op.target).real)
    current=copy_tree(z);best=copy_tree(z)
    margin,atom=evaluate(op,current,link,beta)
    best_margin=margin
    initial=margin
    steps=0;history=[]
    stop="ITERATION_LIMIT"
    for k in range(iterations):
        if best_margin>=target:
            stop="TARGET_REACHED";break
        if time.monotonic()>=deadline:
            stop="SOFT_DEADLINE";break
        g=residual(atom)  # E(atom)-b_E, including root contribution.
        current,alpha=projection_step(current,g,target-margin,max_step)
        if alpha==0:
            stop="ZERO_STEP";break
        margin,atom=evaluate(op,current,link,beta)
        steps=k+1
        if margin>best_margin:
            best_margin=margin;best=copy_tree(current)
        if steps==1 or steps%25==0 or best_margin>=target:
            row={"step":steps,"current_raw_margin":margin,
                 "best_raw_margin":best_margin,"wall_seconds":time.monotonic()-start}
            history.append(row)
            if on_progress is not None:on_progress(row)
    seed_metrics=dual_metrics(op,seed)
    metrics=dual_metrics(op,(best,y))
    if not np.isclose(initial,seed_metrics["raw_dual_margin"],atol=1e-9,rtol=1e-7):
        raise ArithmeticError("Cached seed evaluation disagrees with full adjoint")
    if not np.isclose(best_margin,metrics["raw_dual_margin"],atol=1e-9,rtol=1e-7):
        raise ArithmeticError("Cached best evaluation disagrees with full adjoint")
    if metrics["raw_dual_margin"]<seed_metrics["raw_dual_margin"]-1e-9:
        raise ArithmeticError("Raw margin regressed")
    reached=bool(metrics["raw_dual_margin"]>=target)
    if reached:stop="TARGET_REACHED"
    return {"dual_direction":(best,y),"seed_dual":seed_metrics,"best_dual":metrics,
            "target_reached_numeric":reached,"steps_completed":steps,"stop_reason":stop,
            "history":history,"wall_seconds":time.monotonic()-start,
            "soft_deadline_reached":time.monotonic()>=deadline}
