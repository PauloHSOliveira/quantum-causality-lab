"""Warm start and archive replay regressions (no interval proof)."""
import importlib
from pathlib import Path
import sys
import pytest
from qclab.qcs01_mix_operator import build_mix_operator
from qclab.qcs01_mix_augmented import run as cold_run
from qclab.qcs01_mix_continuation import run

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
cold=importlib.import_module("run_qcs01_mix_augmented")
warm=importlib.import_module("run_qcs01_mix_continuation")


def test_continuation_round_trip(tmp_path):
    cfg={"pair_count":3,"cache_limit_mib":128,"outer":1,"inner":2,
         "rho":1.,"rho_max":100.,"growth":2.,"progress_ratio":.75,"max_seconds":60.}
    op=build_mix_operator(ROOT,pair_count=3,cache_limit_mib=128)
    kw={k:cfg[k] for k in cold.SEARCH_KEYS}
    r=cold_run(op,**kw)
    origin=tmp_path/"cold.json"
    cold.save_result(origin,op,r,cfg)
    _,x,seed,meta=warm.load_origin(origin)
    assert meta["report_sha256"]==cold.digest(origin)
    assert meta["exact_checkpoint_restart"] is False
    new=run(op,initial_primal=x,seed_direction=seed,**kw)
    assert new["initial"]["residual_norm"]==pytest.approx(r["final"]["residual_norm"])
    assert new["seed_dual"]["signed_numeric_lower_bound"]==pytest.approx(r["best_dual"]["signed_numeric_lower_bound"])
    assert new["best_dual"]["signed_numeric_lower_bound"]>=new["seed_dual"]["signed_numeric_lower_bound"]
    assert new["primal_trace_audit"]["valid_numeric"]
    new["origin"]=meta
    path=tmp_path/"warm.json"
    warm.save_result(path,op,new,cfg)
    checked=warm.replay(path)
    assert checked["numerical_witness_verified"]
    assert checked["verifier_search_calls"]==0
    assert checked["origin_independently_replayed"] is False
    assert checked["mix_feasibility"]=="UNKNOWN"
