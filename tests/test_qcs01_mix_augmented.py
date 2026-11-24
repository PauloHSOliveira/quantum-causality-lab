"""S5.4 full-layout numerical regressions; no certificate claims."""
import importlib
import json
from pathlib import Path
import sys
import numpy as np
import pytest

from qclab.qcs01_mix_operator import build_mix_operator, pairing
from qclab.qcs01_mix_cone import uniform_bypass, mix_spectral_floor, mix_trace_audit
from qclab.qcs01_mix_augmented import run, direction, objective, dual_metrics, line_step
from qclab.qcs01_su2_fo4_causal import hs

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
cli=importlib.import_module("run_qcs01_mix_augmented")


@pytest.fixture(scope="module")
def op():
    return build_mix_operator(ROOT,pair_count=3,cache_limit_mib=128)


@pytest.fixture(scope="module")
def archived(op,tmp_path_factory):
    cfg={"pair_count":3,"cache_limit_mib":128,"outer":2,"inner":3,
         "rho":1.,"rho_max":100.,"growth":2.,"progress_ratio":.75,"max_seconds":60.}
    result=run(op,**{k:cfg[k] for k in cli.SEARCH_KEYS})
    path=tmp_path_factory.mktemp("mix")/"result.json"
    cli.save_result(path,op,result,cfg)
    return path,result


def test_dual_support_inequality(op):
    x=uniform_bypass()
    r=op.residual(x)
    y=direction(r,op.rhs()[0],1.)
    h=op.adjoint(y)
    floor,_,atom=mix_spectral_floor(h)
    metrics=dual_metrics(op,y,floor=floor)
    assert metrics["raw_dual_margin"]<=pairing(y,r)+1e-9
    assert pairing(y,op.residual(atom))==pytest.approx(metrics["raw_dual_margin"],abs=1e-9)
    assert sum(hs(h[o],atom[o]).real for o in h)==pytest.approx(64*floor,abs=1e-9)
    assert metrics["rigorous_bound"] is False


def test_line_search_descends(op):
    x=uniform_bypass()
    r=op.residual(x)
    z=op.rhs()[0]
    y=direction(r,z,1.)
    _,_,atom=mix_spectral_floor(op.adjoint(y))
    new,alpha=line_step(op,x,atom,r,y,1.)
    assert 0<=alpha<=1
    assert objective(op.residual(new),z,1.)<=objective(r,z,1.)+1e-10
    assert mix_trace_audit(new)["valid_numeric"]


def test_search_archive_replay(archived):
    path,result=archived
    assert 0<result["outer_iterations_completed"]<=2
    assert result["inner_steps_completed"]<=6
    assert result["primal_trace_audit"]["valid_numeric"]
    report=cli.replay(path)
    assert report["valid_provenance"] and report["numerical_witness_verified"]
    assert report["verifier_search_calls"]==0
    assert report["mix_feasibility"]==report["qcs01_status"]=="UNKNOWN"
    assert report["rigorous_certificate"] is False


@pytest.mark.parametrize("field",["raw_dual_margin","witness_sha256","source_sha256"])
def test_tampered_report_rejected(archived,field):
    path,_=archived
    r=json.loads(path.read_text())
    if field=="raw_dual_margin":
        r["best_dual"][field]+=1.
    else:
        r[field]="0"*64
    bad=path.with_name("bad-"+field+".json")
    bad.write_text(json.dumps(r))
    with pytest.raises(ValueError):
        cli.replay(bad)
