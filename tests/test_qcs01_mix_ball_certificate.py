"""S5.5 checks for unscaled shared Y and homogeneous interval adjoint."""
from pathlib import Path
import os
import subprocess
import sys
import numpy as np
import pytest

flint=pytest.importorskip("flint")
from flint import arb, acb_mat, ctx
from qclab.qcs01_fo4_ball_certificate import matrix, herm, _mid_numpy, dyadic
from qclab.qcs01_mix_ball_certificate import (
    homogeneous_adjoint_ball, common_inputs, reconstruct_order, certify,
)
from qclab.qcs01_mix_cone import homogeneous_causal_adjoint
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_fo4_preflight import ORDER_TYPES
from qclab.qcs01_su2_fo4_causal import causal_rhs

ROOT=Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec
    ctx.prec=96
    yield
    ctx.prec=old


def random_herm(shape,rng):
    x=rng.normal(size=shape)+1j*rng.normal(size=shape)
    return (x+x.conj().T)/2


@pytest.mark.parametrize("n",[1,2,4])
def test_homogeneous_interval_adjoint(n):
    rng=np.random.default_rng(550+n)
    z=tuple({j:random_herm(v.shape,rng) for j,v in s.items()}
            for s in causal_rhs(n_slots=n))
    b=tuple({j:herm(matrix(v)) for j,v in s.items()} for s in z)
    exact=homogeneous_adjoint_ball(b,n_slots=n)
    numeric=homogeneous_causal_adjoint(z,n_slots=n)
    for j in exact:
        np.testing.assert_allclose(_mid_numpy(exact[j]),numeric[j],rtol=1e-11,atol=1e-10)


@pytest.mark.parametrize("order",["AABB","BABA","BAAB"])
def test_unscaled_full_link_and_common_rhs(order):
    rng=np.random.default_rng(555)
    pairs=((3,21),)
    y=np.stack([random_herm((16,16),rng)])
    z=tuple({j:random_herm(v.shape,rng)/100 for j,v in s.items()}
            for s in causal_rhs())
    external,channels,beta=common_inputs(y,pairs)
    system=make_system(ROOT,order=order,eta=.5,lam=.5)
    op=system.pair_operator(pairs[0])
    assert float(beta.mid())==pytest.approx(np.vdot(y[0],op.target).real,abs=1e-11)
    actual=reconstruct_order(order,z,external,channels,pairs)
    c=homogeneous_causal_adjoint(z)
    l=op.adjoint(y[0])
    for j in actual:
        np.testing.assert_allclose(_mid_numpy(actual[j]),c[j]+l[j//2],rtol=1e-10,atol=1e-10)


def test_missing_order_rejected():
    with pytest.raises(ValueError):
        certify({},np.zeros((8,16,16)),proposed_floor=0.)


@pytest.mark.parametrize("bad_sector",[False,True])
def test_all_36_and_single_shift_gate(monkeypatch,bad_sector):
    # Test the acceptance logic with artificial scalar matrices, not a
    # physical MIX witness. The real full-size reconstruction is tested above.
    import qclab.qcs01_mix_ball_certificate as cert
    monkeypatch.setattr(cert,"common_inputs",lambda *args:(None,None,arb(-1)))
    def synthetic(order,*args,**kwargs):
        h={j:acb_mat([[0]]) for j in range(0,11,2)}
        if bad_sector and order=="BBAA":
            h[10]=acb_mat([[-1]])
        return h
    monkeypatch.setattr(cert,"reconstruct_order",synthetic)
    result=cert.certify({o:None for o in ORDER_TYPES},None,proposed_floor=0.)
    assert len(result["sector_checks"])==36
    assert result["rigorous_certificate"] is (not bad_sector)
    assert result["mix_feasibility"]==("UNKNOWN" if bad_sector else "EXCLUDED")
    assert result["qcs01_status"]=="UNKNOWN"


def test_worker_cli_reaches_guard(tmp_path):
    script=ROOT/"scripts/verify_qcs01_mix_ball_certificate.py"
    out=tmp_path/"result.json"
    env=os.environ.copy()
    env.pop("QCL_S425_CHILD",None)
    proc=subprocess.run([sys.executable,str(script),str(tmp_path/"source.json"),
                         "--output",str(out),"--_worker-checkpoint",str(tmp_path/"check.json"),
                         "--_worker-result",str(out)],env=env,capture_output=True,text=True,timeout=30)
    assert proc.returncode==1
    assert "Monitored worker required" in proc.stderr
    assert not out.exists()
