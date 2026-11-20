"""Sparse exact causal kernels, numerical witness, no unsafe CVXPY FO4 solve."""
from __future__ import annotations
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pytest
from qclab.qcs01_su2_fo4_causal import paths,hs,trace_last,append_identity
from qclab.qcs01_su2_fo4_sparse_sdp import (
    elementary_maps,numeric_sparse_apply,sparse_inventory,
    analytic_identity_calibration,run_calibration,verify_result,
)
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks


def rand(n,c,seed):
    g=np.random.default_rng(seed)
    return {j:g.normal(size=(d,d))+1j*g.normal(size=(d,d))
            for j,d in ((j,(2**c)*len(p)) for j,p in paths(n).items())}


@pytest.mark.parametrize('n',(2,4,6,8,10))
def test_sparse_trace_reproduces_exact_CG_partial_trace(n):
    c=2 if n==10 else 1
    x=rand(n,c,500+n)
    got=numeric_sparse_apply(x,n,c,'trace_last',n==10)
    expected=trace_last(x,n,c,trace_control=n==10)
    for j in got:np.testing.assert_allclose(got[j],expected[j],atol=1e-12)


@pytest.mark.parametrize('n',(2,4,6,8))
def test_sparse_append_reproduces_exact_identity(n):
    x=rand(n,1,800+n)
    got=numeric_sparse_apply(x,n,1,'append_identity')
    expected=append_identity(x,n,1)
    for j in got:np.testing.assert_allclose(got[j],expected[j],atol=1e-12)


@pytest.mark.parametrize('n',(2,4,6,8,10))
def test_sparse_csr_adjoint_matches_block_coordinate_adjoint(n):
    c=2 if n==10 else 1
    mats=elementary_maps(n,c,'trace_last',n==10)
    x=rand(n,c,121+n)
    y=rand(n-1,c-int(n==10),131+n)
    lhs=hs(numeric_sparse_apply(x,n,c,'trace_last',n==10),y)
    lhs2=0j
    for (jout,jin),T in mats.items():
        rhs=(T.conjugate().transpose()@y[jout].ravel()).reshape(x[jin].shape)
        lhs2+=np.vdot(x[jin],rhs)
    assert abs(lhs-lhs2)<1e-10


@pytest.mark.parametrize('n',(2,4,6,8))
def test_append_sparse_csr_adjoint_matches_block_pairing(n):
    mats=elementary_maps(n,1,'append_identity')
    x=rand(n,1,332+n);y=rand(n+1,1,441+n)
    lhs=hs(numeric_sparse_apply(x,n,1,'append_identity'),y)
    rhs=0j
    for (jout,jin),T in mats.items():
        rhs+=np.vdot(x[jin],(T.conjugate().transpose()@y[jout].ravel()).reshape(x[jin].shape))
    assert abs(lhs-rhs)<1e-10


def test_sparse_four_slot_capacity_under_three_megabytes_of_map_data():
    inv=sparse_inventory(4)
    assert inv['terminal_real_hermitian_parameters']==268736
    assert inv['causal_coordinate_scalar_entries']==21356
    assert inv['csr_nonzero_coefficients']==105048
    assert inv['csr_storage_bytes']<3_000_000
    assert not inv['four_slot_conic_canonicalized']
    assert not inv['solver_ram_measured']


@pytest.mark.parametrize('n',(1,2,4))
def test_exact_identity_channel_analytic_objective_witness(n):
    H,X,value=analytic_identity_calibration(n)
    assert abs(value-16.)<1e-10
    assert H.keys()==X.keys()
    assert all(np.linalg.norm(h-h.conj().T,'fro')<1e-10 for h in H.values())


def test_fo4_solver_is_explicitly_blocked_until_ram_measured():
    with pytest.raises(MemoryError,match='blocked'):
        run_calibration(n_slots=4,dry_run=False)


def test_fo4_symbolic_preflight_has_no_solver_calls():
    out=run_calibration(n_slots=4,dry_run=True)
    assert out['status']=='FO4_SPARSE_LINEAR_MAP_CAPACITY_ONLY_NO_SOLVER'
    assert out['solver_executed'] is False
    assert not out['canonicalization_executed']
    assert verify_result(out)['valid_symbolic_sparse_preflight']


def test_invalid_sparse_ops_rejected():
    with pytest.raises(ValueError):elementary_maps(3,1,'invalid')
    with pytest.raises(ValueError):elementary_maps(2,1,'trace_last',True)
    with pytest.raises(ValueError):elementary_maps(4,1,'append_identity',True)


def test_runner_and_independent_solver_free_verifier(tmp_path):
    root=Path(__file__).resolve().parents[1]
    output=tmp_path/'four-slot.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_fo4_causal.py'),
                    '--output',str(output)],cwd=root,check=True,capture_output=True)
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_fo4_causal.py'),str(output)],
                        cwd=root,check=True,capture_output=True,text=True)
    result=json.loads(proc.stdout)
    assert result['valid_numeric_causal_reduced']
    assert result['solver_calls']==0


def test_runner_and_sdp_preflight_verifier(tmp_path):
    root=Path(__file__).resolve().parents[1]
    output=tmp_path/'sdp-four-slot.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_fo4_causal_sdp.py'),
                    '--n-slots','4','--dry-run','--output',str(output)],cwd=root,check=True,capture_output=True)
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_fo4_causal_sdp.py'),str(output)],
                        cwd=root,check=True,capture_output=True,text=True)
    result=json.loads(proc.stdout)
    assert result['valid_symbolic_sparse_preflight']
    assert result['solver_calls']==0


def test_causal_verifier_rejects_tampered_metric(tmp_path):
    root=Path(__file__).resolve().parents[1];output=tmp_path/'four-slot.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_fo4_causal.py'),
                    '--output',str(output)],cwd=root,check=True,capture_output=True)
    obj=json.loads(output.read_text());obj['complex_causal_adjoint']['absolute_error']+=.01
    output.write_text(json.dumps(obj))
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_fo4_causal.py'),str(output)],
                        cwd=root,capture_output=True,text=True)
    assert proc.returncode!=0
    assert 'Tampered numerical metric' in proc.stderr


def test_sparse_solver_verifier_rejects_fake_qcs01_success():
    obj=run_calibration(n_slots=4,dry_run=True)
    obj['qcs01_status']='SOLVED'
    with pytest.raises(ValueError):verify_result(obj)


def test_sparse_zero_gate_respects_bad_shapes():
    # Generator paths reject irrational spin count before allocating tensors.
    for value in (0,11,False,1.5):
        with pytest.raises(ValueError):paths(value)

@pytest.mark.parametrize('n',(1,2))
def test_cvxpy_sparse_expression_matches_numeric_full_causal_map(n):
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        pytest.skip('CVXPY available only in external Mac conic environment')
    import cvxpy as cp
    from qclab.qcs01_su2_fo4_sparse_sdp import cvx_causal_map
    from qclab.qcs01_su2_fo4_causal import causal_map
    x={2*j:v for j,v in coherent_control_bypass_blocks(n).items()}
    pp={j:cp.Parameter(v.shape,complex=True,value=v) for j,v in x.items()}
    out=cvx_causal_map(pp,n)
    expected=causal_map(x,n_slots=n)
    for lhs,rhs in zip(out,expected):
        for j in rhs:
            np.testing.assert_allclose(lhs[j].value,rhs[j],atol=2e-12)
