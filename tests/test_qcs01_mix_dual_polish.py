"""Numerical checks of the branchwise spectral projection and archive replay."""
import importlib
from pathlib import Path
import sys
import numpy as np
import pytest

from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_mix_operator import build_mix_operator
from qclab.qcs01_mix_cone import uniform_bypass, homogeneous_causal_map
from qclab.qcs01_mix_augmented import direction, dual_metrics, run as cold_run
from qclab.qcs01_mix_continuation import run as warm_run
from qclab.qcs01_mix_dual_polish import branch_evaluate, family_pair, projection_step, run

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
cold=importlib.import_module("run_qcs01_mix_augmented")
warm=importlib.import_module("run_qcs01_mix_continuation")
polish=importlib.import_module("run_qcs01_mix_dual_polish")


@pytest.fixture(scope="module")
def op():
    return build_mix_operator(ROOT,pair_count=3,cache_limit_mib=128)


def test_halfspace_projection_and_cap():
    z=({0:np.zeros((1,1),complex)},)
    g=({0:np.array([[2.]],complex)},)
    projected,alpha=projection_step(z,g,1.,10.)
    assert alpha==pytest.approx(.25)
    assert family_pair(projected,g)==pytest.approx(1.)
    clipped,_=projection_step(z,g,1.,.1)
    assert family_pair(clipped,clipped)==pytest.approx(.01)


def test_supergradient_bound(op):
    z,y=direction(op.residual(uniform_bypass()),op.rhs()[0],1.)
    link=op.adjoint((op.rhs()[0],y))
    beta=float(np.vdot(y,op.target).real)
    order="ABBA"
    f,x=branch_evaluate(order,link[order],z[order],beta)
    g=homogeneous_causal_map(x)
    changed,alpha=projection_step(z[order],g,.001,.1)
    new,_=branch_evaluate(order,link[order],changed,beta)
    assert new<=f+alpha*family_pair(g,g)+1e-9


def test_polish_keeps_shared_switch_and_raw_margin(op):
    seed=direction(op.residual(uniform_bypass()),op.rhs()[0],1.)
    result=run(op,seed,iterations=2,max_seconds=30.)
    assert np.array_equal(seed[1],result["dual_direction"][1])
    assert set(result["steps_by_order"])==set(ORDER_TYPES)
    assert result["best_dual"]["raw_dual_margin"]>=dual_metrics(op,seed)["raw_dual_margin"]-1e-9
    assert all(result["best_raw_margin_by_order"][o]>=result["initial_raw_margin_by_order"][o] for o in ORDER_TYPES)
    assert result["best_dual"]["rigorous_bound"] is False


def test_archive_round_trip(op,tmp_path):
    cfg={"pair_count":3,"cache_limit_mib":128,"outer":1,"inner":1,
         "rho":1.,"rho_max":100.,"growth":2.,"progress_ratio":.75,"max_seconds":60.}
    kw={k:cfg[k] for k in cold.SEARCH_KEYS}
    source=tmp_path/"cold.json"
    cold.save_result(source,op,cold_run(op,**kw),cfg)
    _,x,seed,meta=warm.load_origin(source)
    origin=tmp_path/"warm.json"
    result=warm_run(op,initial_primal=x,seed_direction=seed,**kw)
    result["origin"]=meta
    warm.save_result(origin,op,result,cfg)
    _,seed,meta=polish.load_seed(origin)
    pcfg={"pair_count":3,"cache_limit_mib":128,"iterations":2,
          "target":.002,"max_step":.1,"max_seconds":30.}
    result=run(op,seed,**{k:pcfg[k] for k in ("iterations","target","max_step","max_seconds")})
    out=tmp_path/"polished.json"
    polish.save_result(out,op,result,pcfg,meta)
    verified=polish.replay(out)
    assert verified["numerical_witness_verified"]
    assert verified["fixed_switch_multiplier_verified"]
    assert verified["origin_numerically_replayed"]
    assert verified["verifier_search_calls"]==0
    assert verified["mix_feasibility"]=="UNKNOWN"
