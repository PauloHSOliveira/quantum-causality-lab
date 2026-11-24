"""Warm-start numerical witness preservation and archive chain."""
import importlib
import json
from pathlib import Path
import sys
import numpy as np
import pytest
from qclab.qcs01_qccc_operator import build_qccc_operator
from qclab.qcs01_qccc_augmented import run as cold_run
from qclab.qcs01_qccc_continuation import run

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
cold=importlib.import_module("run_qcs01_qccc_augmented")
warm=importlib.import_module("run_qcs01_qccc_continuation")


@pytest.fixture(scope="module")
def experiment():
    cfg=dict(pair_count=3,cache_limit_mib=128,outer=1,inner=2,
             rho=1.,rho_max=100.,growth=2.,progress_ratio=.75,max_seconds=60.)
    op=build_qccc_operator(ROOT,pair_count=3,cache_limit_mib=128)
    kw={k:cfg[k] for k in cold.SEARCH_KEYS}
    result=cold_run(op,**kw)
    return op,cfg,kw,result


@pytest.fixture
def archive(tmp_path,monkeypatch,experiment):
    op,cfg,kw,r=experiment
    monkeypatch.setattr(cold,"guarded_operator",lambda cfg:op)
    monkeypatch.setattr(warm,"guarded_operator",lambda cfg:op)
    origin=tmp_path/"cold.json"
    cold.save_result(origin,op,r,cfg)
    _,x,seed,meta=warm.load_origin(origin)
    new=run(op,initial_primal=x,seed_direction=seed,**kw)
    new["origin"]=meta
    path=tmp_path/"warm.json"
    warm.save_result(path,op,new,cfg)
    return origin,path,r,new


def test_warm_start_and_baseline(archive):
    origin,path,r,new=archive
    assert new["origin"]["report_sha256"]==cold.digest(origin)
    assert new["origin"]["exact_checkpoint_restart"] is False
    assert new["initial"]["residual_norm"]==pytest.approx(r["final"]["residual_norm"])
    assert new["seed_dual"]["signed_numeric_lower_bound"]==pytest.approx(r["best_dual"]["signed_numeric_lower_bound"])
    assert new["best_dual"]["signed_numeric_lower_bound"]>=new["seed_dual"]["signed_numeric_lower_bound"]
    assert new["primal_trace_audit"]["valid_numeric"]


def test_replay_without_optimizer(archive,monkeypatch):
    def forbidden(*args,**kwargs):
        raise AssertionError("No optimizer during replay")
    monkeypatch.setattr(cold,"run",forbidden)
    monkeypatch.setattr(warm,"run",forbidden)
    checked=warm.replay(archive[1])
    assert checked["valid_provenance"] and checked["numerical_witness_verified"]
    assert checked["verifier_search_calls"]==0
    assert checked["origin_independently_replayed"] is True
    assert checked["qc_cc_feasibility"]==checked["qcs01_status"]=="UNKNOWN"


@pytest.mark.parametrize("field",["origin_hash","seed_margin","root_pairing"])
def test_reject_tampered_chain(archive,field):
    path=archive[1]
    r=json.loads(path.read_text())
    if field=="origin_hash":r["origin"]["report_sha256"]="0"*64
    elif field=="seed_margin":r["seed_dual"]["raw_dual_margin"]+=1
    else:r["best_dual"]["causal_rhs_pairing"]+=1
    path.write_text(json.dumps(r))
    with pytest.raises(ValueError):warm.replay(path)


def test_reject_changed_origin_witness(archive):
    origin,path,_,_=archive
    witness=origin.parent/json.loads(origin.read_text())["witness_file"]
    with witness.open("ab") as f:f.write(b"tampered")
    with pytest.raises(ValueError):warm.replay(path)
