"""Adaptive global half-space refinement and numerical provenance."""
import importlib
from pathlib import Path
import sys
import json
import numpy as np
import pytest
from qclab.qcs01_qccc_operator import build_qccc_operator
from qclab.qcs01_qccc_augmented import (
    direction,dual_metrics,zero_multipliers,causal_add,run as cold_run,
)
from qclab.qcs01_qccc_causal import pairing,residual
from qclab.qcs01_qccc_continuation import run as warm_run
from qclab.qcs01_qccc_dual_polish import evaluate,projection_step,run
from qclab.qcs01_mix_cone import uniform_bypass

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
cold=importlib.import_module("run_qcs01_qccc_augmented")
warm=importlib.import_module("run_qcs01_qccc_continuation")
polish=importlib.import_module("run_qcs01_qccc_dual_polish")


@pytest.fixture(scope="module")
def op():
    return build_qccc_operator(ROOT,pair_count=3,cache_limit_mib=128)


def test_projection_and_cap():
    z={"":{1:np.zeros((2,2),complex)}}
    g={"":{1:np.diag([2.,0.]).astype(complex)}}
    p,a=projection_step(z,g,1.,10.)
    assert a==pytest.approx(.25)
    assert pairing(p,g)==pytest.approx(1.)
    p,a=projection_step(z,g,1.,.1)
    assert pairing(p,p)==pytest.approx(.01)
    p,a=projection_step(z,g,0.,.1)
    assert a==0 and pairing(p,p)==0


def test_global_supergradient_includes_affine_root(op):
    z,y=direction(op.residual(uniform_bypass()),zero_multipliers(op),1.)
    z[""][1]+=np.diag([.7,-.2])
    link=op.adjoint((zero_multipliers(op),y))
    beta=float(np.vdot(y,op.target).real)
    f,atom=evaluate(op,z,link,beta)
    assert f==pytest.approx(dual_metrics(op,(z,y))["raw_dual_margin"],abs=1e-9)
    g=residual(atom)
    p,a=projection_step(z,g,.05,.1)
    next_f,_=evaluate(op,p,link,beta)
    assert next_f<=f+a*pairing(g,g)+1e-9


def test_root_gauge_cannot_create_positive_margin(op):
    z=zero_multipliers(op)
    y=np.zeros_like(op.target)
    link=op.adjoint((z,y))
    z[""][1]=3*np.eye(2,dtype=complex)
    f,atom=evaluate(op,z,link,0.)
    assert f==pytest.approx(0.,abs=1e-10)
    gauge=zero_multipliers(op)
    gauge[""][1]=np.eye(2,dtype=complex)
    assert pairing(residual(atom),gauge)==pytest.approx(0.,abs=1e-10)


def test_polish_keeps_best_shared_dual(op):
    seed=direction(op.residual(uniform_bypass()),zero_multipliers(op),1.)
    result=run(op,seed,iterations=3,max_seconds=30.)
    assert np.array_equal(result["dual_direction"][1],seed[1])
    assert result["best_dual"]["raw_dual_margin"]>=result["seed_dual"]["raw_dual_margin"]-1e-9
    assert set(result["dual_direction"][0])==set(op.rhs()[0])
    assert result["steps_completed"]<=3
    assert not result["best_dual"]["rigorous_bound"]


@pytest.fixture
def archive(op,tmp_path,monkeypatch):
    for m in (cold,warm,polish):
        monkeypatch.setattr(m,"guarded_operator",lambda cfg:op)
    cfg=dict(pair_count=3,cache_limit_mib=128,outer=1,inner=1,
             rho=1.,rho_max=100.,growth=2.,progress_ratio=.75,max_seconds=60.)
    kw={k:cfg[k] for k in cold.SEARCH_KEYS}
    source=tmp_path/"cold.json"
    cold.save_result(source,op,cold_run(op,**kw),cfg)
    _,x,seed,meta=warm.load_origin(source)
    origin=tmp_path/"warm.json"
    result=warm_run(op,initial_primal=x,seed_direction=seed,**kw)
    result["origin"]=meta
    warm.save_result(origin,op,result,cfg)
    _,seed,meta=polish.load_seed(origin)
    pcfg=dict(pair_count=3,cache_limit_mib=128,iterations=2,
              target=.002,max_step=.1,max_seconds=30.)
    result=run(op,seed,**{k:pcfg[k] for k in ("iterations","target","max_step","max_seconds")})
    out=tmp_path/"polished.json"
    polish.save_result(out,op,result,pcfg,meta)
    return out


def test_replay_full_chain_without_optimizer(archive,monkeypatch):
    def forbidden(*a,**kw):
        raise AssertionError("Unexpected optimization")
    for m in (cold,warm,polish):
        monkeypatch.setattr(m,"run",forbidden)
    r=polish.replay(archive)
    assert r["numerical_witness_verified"]
    assert r["origin_numerically_replayed"]
    assert r["fixed_switch_multiplier_verified"]
    assert r["verifier_search_calls"]==0
    assert r["qc_cc_feasibility"]==r["qcs01_status"]=="UNKNOWN"


@pytest.mark.parametrize("field",["root_pairing","fixed_switch","origin"])
def test_reject_tampering(archive,field):
    r=json.loads(archive.read_text())
    if field=="root_pairing":r["best_dual"]["causal_rhs_pairing"]+=1
    elif field=="fixed_switch":r["fixed_switch_multiplier"]=False
    else:r["origin"]["report_sha256"]="0"*64
    archive.write_text(json.dumps(r))
    with pytest.raises(ValueError):polish.replay(archive)
