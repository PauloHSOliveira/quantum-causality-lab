"""S6.6 adaptive interval reconstruction and strict acceptance gates."""
from pathlib import Path
import os
import subprocess
import sys
import numpy as np
import pytest

pytest.importorskip("flint")
from flint import arb,acb_mat,ctx
from qclab.qcs01_fo4_ball_certificate import _mid_numpy
from qclab.qcs01_qccc_ball_certificate import (
    convert_tree,adaptive_adjoint_ball,common_inputs,reconstruct_order,certify,
)
from qclab.qcs01_qccc_causal import rhs,causal_adjoint
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_su2_fo4_causal import paths

ROOT=Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec
    ctx.prec=96
    yield
    ctx.prec=old


def random_herm(shape,rng):
    a=rng.normal(size=shape)+1j*rng.normal(size=shape)
    return (a+a.conj().T)/200


def random_tree(a,b):
    rng=np.random.default_rng(660+a*10+b)
    return {h:{j:random_herm(v.shape,rng) for j,v in s.items()} for h,s in rhs(a,b).items()}


@pytest.mark.parametrize("a,b",[(1,0),(1,1),(2,1),(1,2),(2,2)])
def test_adaptive_interval_adjoint(a,b):
    z=random_tree(a,b)
    exact=adaptive_adjoint_ball(convert_tree(z,a,b),a,b)
    numeric=causal_adjoint(z,a,b)
    assert set(exact)==set(numeric)
    for h in exact:
        for j in exact[h]:
            np.testing.assert_allclose(_mid_numpy(exact[h][j]),numeric[h][j],rtol=1e-11,atol=1e-10)


def test_root_identity_gauge():
    z={h:{j:np.zeros_like(v) for j,v in s.items()} for h,s in rhs().items()}
    z[""][1]=np.eye(2)
    b=convert_tree(z)
    assert b[""][1].trace().real==2
    h=adaptive_adjoint_ball(b)
    for s in h.values():
        for j,v in s.items():
            expected=np.eye(v.nrows())*(j+1)/32
            np.testing.assert_allclose(_mid_numpy(v),expected,atol=1e-14)


@pytest.mark.parametrize("order",["AABB","BABA","BAAB"])
def test_unscaled_link_and_root_rhs(order):
    z=random_tree(2,2)
    z[""][1]+=np.eye(2)
    tree=convert_tree(z)
    pairs=((3,21),)
    y=np.stack([random_herm((16,16),np.random.default_rng(665))])
    external,channels,beta=common_inputs(y,pairs)
    system=make_system(ROOT,order=order,eta=.5,lam=.5)
    op=system.pair_operator(pairs[0])
    total=tree[""][1].trace().real+beta
    assert float(total.mid())==pytest.approx(np.trace(z[""][1]).real+np.vdot(y[0],op.target).real,abs=1e-11)
    actual=reconstruct_order(order,adaptive_adjoint_ball(tree)[order],external,channels,pairs)
    c=causal_adjoint(z)[order]
    l=op.adjoint(y[0])
    for j in actual:
        np.testing.assert_allclose(_mid_numpy(actual[j]),c[j]+l[j//2],rtol=1e-10,atol=1e-10)


def test_missing_history_rejected():
    with pytest.raises(ValueError):
        certify({},np.zeros((8,16,16)),proposed_floor=0.)


@pytest.mark.parametrize("failure",["none","one_sector","margin"])
def test_all_36_and_single_shift(monkeypatch,failure):
    # Synthetic acceptance fixtures only, not physical switch witnesses.
    import qclab.qcs01_qccc_ball_certificate as cert
    z={h:{j:np.zeros_like(v) for j,v in s.items()} for h,s in rhs().items()}
    monkeypatch.setattr(cert,"common_inputs",lambda *a:(None,None,arb(1 if failure=="margin" else -1)))
    monkeypatch.setattr(cert,"adaptive_adjoint_ball",lambda *a:{o:{} for o in ORDER_TYPES})
    def synthetic(order,*a,**kw):
        h={j:acb_mat(4*len(p),4*len(p)) for j,p in paths(10).items()}
        if failure=="margin":
            for j,v in h.items():
                for k in range(v.nrows()):v[k,k]=j+1
        if failure=="one_sector" and order=="BBAA":h[10][0,0]=-1
        return h
    monkeypatch.setattr(cert,"reconstruct_order",synthetic)
    # For this synthetic diagonal case use a direct exact diagonal gate.
    def diagonal_gate(v,shift):
        lo=min((v[k,k].real-shift).lower() for k in range(v.nrows()))
        return bool(lo>0),lo
    monkeypatch.setattr(cert,"positive_congruence",diagonal_gate)
    result=cert.certify(z,None,proposed_floor=0.)
    assert len(result["sector_checks"])==36
    assert result["margin_strictly_positive"] is (failure!="margin")
    assert all(v["positive_congruence_verified"] for v in result["sector_checks"]) is (failure!="one_sector")
    assert result["rigorous_certificate"] is (failure=="none")
    assert result["qc_cc_feasibility"]==result["qcs01_status"]==("EXCLUDED" if failure=="none" else "UNKNOWN")


def test_worker_cli_reaches_guard(tmp_path):
    script=ROOT/"scripts/verify_qcs01_qccc_ball_certificate.py"
    out=tmp_path/"result.json"
    env=os.environ.copy();env.pop("QCL_S425_CHILD",None)
    proc=subprocess.run([sys.executable,str(script),str(tmp_path/"source.json"),
                         "--output",str(out),"--_worker-checkpoint",str(tmp_path/"check.json"),
                         "--_worker-result",str(out)],env=env,capture_output=True,text=True,timeout=30)
    assert proc.returncode==1
    assert "Monitored worker required" in proc.stderr
    assert not out.exists()
