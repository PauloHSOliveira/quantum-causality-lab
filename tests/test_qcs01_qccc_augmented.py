"""QC-CC search regression: affine RHS, spectral gap and replay."""
import importlib
import json
from pathlib import Path
import sys
import numpy as np
import pytest
from qclab.qcs01_qccc_augmented import (
    causal_add,zero_multipliers,direction,objective,dual_metrics,line_step,run,
)
from qclab.qcs01_qccc_operator import build_qccc_operator,pairing
from qclab.qcs01_qccc_causal import pairing as tree_pairing
from qclab.qcs01_mix_cone import uniform_bypass,mix_spectral_floor,mix_trace_audit

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
cli=importlib.import_module("run_qcs01_qccc_augmented")


@pytest.fixture(scope="module")
def op():
    return build_qccc_operator(ROOT,pair_count=3,cache_limit_mib=128)


def test_root_gauge_no_false_separation(op):
    z=zero_multipliers(op)
    z[""][1]=np.eye(2)
    y=np.zeros_like(op.target)
    d=dual_metrics(op,(z,y))
    assert d["causal_rhs_pairing"]==2
    assert d["switch_rhs_pairing"]==0
    assert d["weighted_spectral_floor"]==pytest.approx(1/32)
    assert d["raw_dual_margin"]==pytest.approx(0,abs=1e-12)
    assert not d["numeric_separation_candidate"]


def test_direction_is_objective_derivative(op):
    x=uniform_bypass()
    z=zero_multipliers(op)
    z[""][1]=np.diag([.3,-.2]).astype(complex)
    r=op.residual(x);rho=3.
    y=direction(r,z,rho)
    rng=np.random.default_rng(605)
    def rand(v):
        m=rng.normal(size=v.shape)+1j*rng.normal(size=v.shape)
        return (m+m.conj().T)/2
    d=({h:{j:rand(v) for j,v in s.items()} for h,s in r[0].items()},
       np.stack([rand(v) for v in r[1]]))
    eps=1e-6
    rp=(causal_add(r[0],d[0],eps),r[1]+eps*d[1])
    rm=(causal_add(r[0],d[0],-eps),r[1]-eps*d[1])
    assert (objective(rp,z,rho)-objective(rm,z,rho))/(2*eps)==pytest.approx(pairing(y,d),abs=1e-7)


def test_spectral_gap_and_line_step(op):
    x=uniform_bypass();z=zero_multipliers(op);rho=2.
    r=op.residual(x);y=direction(r,z,rho)
    floor,_,atom=mix_spectral_floor(op.adjoint(y))
    d=dual_metrics(op,y,floor=floor)
    assert pairing(y,op.residual(atom))==pytest.approx(d["raw_dual_margin"],abs=1e-9)
    gap=pairing(y,r)-d["raw_dual_margin"]
    assert gap>=-1e-10
    new,alpha=line_step(op,x,atom,r,y,rho)
    assert 0<=alpha<=1
    assert objective(op.residual(new),z,rho)<=objective(r,z,rho)+1e-10
    assert mix_trace_audit(new)["valid_numeric"]
    # Compare the analytic line minimizer against sampled steps.
    for t in np.linspace(0,1,9):
        trial={o:{j:(1-t)*v+t*atom[o][j] for j,v in s.items()} for o,s in x.items()}
        assert objective(op.residual(new),z,rho)<=objective(op.residual(trial),z,rho)+1e-9


def test_zero_direction_is_inconclusive(op):
    d=dual_metrics(op,(zero_multipliers(op),np.zeros_like(op.target)))
    assert d["raw_dual_margin"]==0
    assert d["signed_numeric_lower_bound"]==0
    assert not d["numeric_separation_candidate"]
    assert not d["rigorous_bound"]


@pytest.fixture(scope="module")
def result(op):
    return run(op,outer=1,inner=2,max_seconds=60.)


def test_bounded_search(op,result):
    assert 0<=result["inner_steps_completed"]<=2
    assert result["outer_iterations_completed"]==1
    assert result["primal_trace_audit"]["valid_numeric"]
    d=dual_metrics(op,result["dual_direction"])
    assert d==pytest.approx(result["best_dual"],abs=1e-9)
    assert not d["rigorous_bound"]


@pytest.fixture
def archive(tmp_path,monkeypatch,op,result):
    monkeypatch.setattr(cli,"guarded_operator",lambda cfg:op)
    cfg=dict(pair_count=3,cache_limit_mib=128,outer=1,inner=2,rho=1.,rho_max=100.,
             growth=2.,progress_ratio=.75,max_seconds=60.)
    path=tmp_path/"search.json"
    cli.save_result(path,op,result,cfg)
    return path


def test_replay_without_optimizer(archive,monkeypatch):
    def forbidden(*args,**kwargs):
        raise AssertionError("Replay must not optimize")
    monkeypatch.setattr(cli,"run",forbidden)
    replay=cli.replay(archive)
    assert replay["valid_provenance"]
    assert replay["numerical_witness_verified"]
    assert replay["verifier_search_calls"]==0
    assert replay["qc_cc_feasibility"]==replay["qcs01_status"]=="UNKNOWN"


@pytest.mark.parametrize("field",["causal_rhs_pairing","witness_sha256","qc_cc_feasibility"])
def test_replay_rejects_corruption(archive,field):
    r=json.loads(archive.read_text())
    if field=="causal_rhs_pairing":r["best_dual"][field]+=1
    else:r[field]="invalid"
    archive.write_text(json.dumps(r))
    with pytest.raises(ValueError):cli.replay(archive)
