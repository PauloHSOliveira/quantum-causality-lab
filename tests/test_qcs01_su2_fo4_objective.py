"""Scientific S4.14 objective and safe conic capacity regression tests."""
from __future__ import annotations
import json,subprocess,sys
from pathlib import Path
import numpy as np
import pytest
from qclab.qcs01_su2_fo4_objective import (
    SCHEMA,SCOPE,CONTROL_Z,EXTERNAL_PHASE,ANALYTIC_OPTIMUM,calibration_components,
    phase_target_choi,control_phase_witness,check_calibration,
)
from qclab.qcs01_su2_reduced import (
    coherent_control_bypass_blocks,uniform_fo_blocks,link_forward,reduced_pairing,
    lift_small,link_dense_reference,
)
from qclab.qcs01_su2_covariance import external_action,su2,choi_of_kraus
from qclab.qcs01_su2_fo4_causal import causal_residuals
from qclab.qcs01_su2_fo4_nontrivial_sdp import (
    SCHEMA as SDP_SCHEMA,run_small_conic,make_model,verify_report,no_fo4_solver_capacity,
)
ROOT=Path(__file__).resolve().parents[1]


def test_scope_and_no_qcs01_claim():
    assert 'NOT_QCS01' in SCOPE
    assert 'NOT_QCS01' in __import__('qclab.qcs01_su2_fo4_nontrivial_sdp',fromlist=['SCOPE']).SCOPE
    assert CONTROL_Z.shape==(2,2)
    assert EXTERNAL_PHASE.shape==(4,4)
    assert ANALYTIC_OPTIMUM==16


@pytest.mark.parametrize('n_slots',[1,2,4])
def test_two_distinct_physical_fo_witnesses(n_slots):
    result=check_calibration(n_slots)
    assert abs(result['phase_witness_objective']-16)<1e-10
    assert abs(result['identity_witness_objective'])<1e-10
    assert result['phase_witness_causal']['valid_numeric']
    assert result['identity_witness_causal']['valid_numeric']
    assert result['phase_witness_causal']['max_causal_block_frobenius_residual']<2e-12
    assert result['phase_witness_causal']['min_psd_block_eigenvalue']>-2e-12
    assert result['su2_objective_invariance_frobenius_error']<2e-12
    assert not result['full_ct_4096_dense_allocated']


@pytest.mark.parametrize('n_slots',[1,2,4])
def test_uniform_depolarizing_is_third_distinct_objective(n_slots):
    kernels,H,target=calibration_components(n_slots)
    uniform=uniform_fo_blocks(n_slots)
    v=link_forward(uniform,kernels,n_slots=n_slots)
    assert abs(float(np.vdot(v,target).real)-1.)<1e-10
    assert abs(float(reduced_pairing(H,uniform).real)-1.)<1e-10


def test_su2_invariance_for_multiple_nonreal_unitaries():
    target=phase_target_choi()
    rng=np.random.default_rng(14142)
    for _ in range(10):
        v=su2(rng.normal(size=4))
        r=external_action(v)
        np.testing.assert_allclose(r@target@r.conj().T,target,atol=1e-12)


def test_phase_choi_is_rank_one_and_eigenbound():
    target=phase_target_choi()
    vals=np.linalg.eigvalsh(target)
    assert vals[-1]==pytest.approx(4)
    assert np.linalg.norm(vals[:-1])<1e-12
    assert np.trace(target)==pytest.approx(4)


@pytest.mark.parametrize('n_slots',[1,2,4])
def test_objective_equals_output_chained_link_hs_adjoint(n_slots):
    kernels,H,target=calibration_components(n_slots)
    phase=control_phase_witness(n_slots)
    physical=link_forward(phase,kernels,n_slots=n_slots)
    assert reduced_pairing(H,phase)==pytest.approx(np.vdot(target,physical),abs=2e-10)


@pytest.mark.parametrize('n_slots',[1,2,4])
def test_convex_combination_of_two_valid_witnesses_scores_between_zero_and_sixteen(n_slots):
    kernels,H,_=calibration_components(n_slots)
    good=control_phase_witness(n_slots);bad=coherent_control_bypass_blocks(n_slots)
    mixed={j:.25*good[j]+.75*bad[j] for j in good}
    score=float(reduced_pairing(H,mixed).real)
    assert score==pytest.approx(4.,abs=1e-10)
    causal=causal_residuals({2*j:x for j,x in mixed.items()},n_slots=n_slots)
    assert causal['valid_numeric']


@pytest.mark.parametrize('n_slots',[1,2,4])
def test_phase_witness_is_hermitian_psd(n_slots):
    blocks=control_phase_witness(n_slots)
    for a in blocks.values():
        np.testing.assert_allclose(a,a.conj().T,atol=1e-12)
        assert np.linalg.eigvalsh(a).min()>-1e-11


@pytest.mark.parametrize('n_slots',[1,2])
def test_dense_small_reference_matches_reduced_phase_channel(n_slots):
    b=control_phase_witness(n_slots)
    small=lift_small(n_slots,b)
    slot=choi_of_kraus((np.eye(2),))
    actual=link_dense_reference(small,[slot]*n_slots,n_slots)
    np.testing.assert_allclose(actual,phase_target_choi(),atol=1e-12)


def test_linear_objective_gradient_hermitian():
    for n_slots in (1,2,4):
        _,H,_=calibration_components(n_slots)
        for x in H.values():
            np.testing.assert_allclose(x,x.conj().T,atol=1e-12)


def test_full_FO4_capacity_is_safe_by_default():
    r=run_small_conic(n_slots=4,dry_run=True)
    assert r['solver_executed'] is False
    assert r['canonicalization_executed'] is False
    assert r['sparse_inventory']['terminal_real_hermitian_parameters']==268736
    assert r['sparse_inventory']['causal_coordinate_scalar_entries']==21356
    assert verify_report(r)['valid_symbolic_fo4_capacity']


def test_full_FO4_solver_fails_closed():
    with pytest.raises(MemoryError,match='Full FO4 solve forbidden'):
        run_small_conic(n_slots=4,dry_run=False)
    with pytest.raises(MemoryError,match='guarded process'):
        make_model(4)


def test_invalid_solver_slot_counts():
    for n in (0,3,5):
        with pytest.raises(ValueError):run_small_conic(n_slots=n)


def test_conic_verifier_rejects_fake_QCS01_and_fake_FO4():
    a=run_small_conic(n_slots=4,dry_run=True)
    a['qcs01_status']='SOLVED'
    with pytest.raises(ValueError):verify_report(a)
    a=run_small_conic(n_slots=4,dry_run=True)
    a['four_slot_solver_integrated']=True
    with pytest.raises(ValueError):verify_report(a)
    a=run_small_conic(n_slots=4,dry_run=True)
    a['sparse_inventory']['csr_nonzero_coefficients']+=1
    with pytest.raises(ValueError):verify_report(a)


def test_objective_runner_and_source_checked_verifier(tmp_path):
    output=tmp_path/'objective.json'
    subprocess.run([sys.executable,str(ROOT/'scripts/run_qcs01_su2_fo4_objective.py'),
                    '--output',str(output)],check=True,cwd=ROOT,capture_output=True,text=True)
    child=subprocess.run([sys.executable,str(ROOT/'scripts/verify_qcs01_su2_fo4_objective.py'),
                          str(output)],check=True,cwd=ROOT,capture_output=True,text=True)
    audit=json.loads(child.stdout)
    assert audit['valid_numeric_nonconstant_fo_witness']
    assert audit['slots_checked']==[1,2,4]
    assert audit['solver_calls']==0


def test_objective_verifier_catches_numeric_and_source_tampering(tmp_path):
    output=tmp_path/'objective.json'
    subprocess.run([sys.executable,str(ROOT/'scripts/run_qcs01_su2_fo4_objective.py'),
                    '--output',str(output)],check=True,cwd=ROOT,capture_output=True,text=True)
    original=json.loads(output.read_text())
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location('s414verify',ROOT/'scripts/verify_qcs01_su2_fo4_objective.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    changed=json.loads(json.dumps(original));changed['cases'][0]['phase_witness_objective']=16.5
    output.write_text(json.dumps(changed))
    with pytest.raises(ValueError,match='Physical reference mismatch'):mod.verify(output)
    changed=json.loads(json.dumps(original));changed['source_sha256']['src/qclab/qcs01_su2_fo4_objective.py']='0'*64
    output.write_text(json.dumps(changed))
    with pytest.raises(ValueError,match='Source tampering'):mod.verify(output)


def test_guarded_FO4_probe_preflight_does_not_spawn(tmp_path):
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location('s414_probe',ROOT/'scripts/probe_qcs01_su2_fo4_canonicalization.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    safe=mod.guarded_probe()
    assert safe['worker_spawned'] is False
    assert safe['canonicalization_executed'] is False
    assert safe['qcs01_status']=='UNKNOWN'
    assert safe['fo4_psd_blocks']==[168,360,300,140,36,4]
    with pytest.raises(ValueError):mod.guarded_probe(rss_limit_mib=1)
    with pytest.raises(ValueError):mod.guarded_probe(wall_limit_seconds=0)
    with pytest.raises(ValueError):mod.guarded_probe(rss_limit_mib=20000)


def test_unguarded_direct_FO4_worker_refuses(tmp_path,monkeypatch):
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location('s414_probe',ROOT/'scripts/probe_qcs01_su2_fo4_canonicalization.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    monkeypatch.delenv('QCL_S414_FO4_WORKER_OPT_IN',raising=False)
    with pytest.raises(RuntimeError,match='guarded parent'):
        mod._worker(tmp_path/'result.json','CLARABEL')


def test_optin_WATCHDOG_requires_psutil_before_subprocess(monkeypatch):
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location('s414_probe',ROOT/'scripts/probe_qcs01_su2_fo4_canonicalization.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    monkeypatch.setitem(sys.modules,'psutil',None)
    with pytest.raises(RuntimeError,match='psutil required'):
        mod.guarded_probe(allow=True)


@pytest.mark.skipif(__import__('importlib').util.find_spec('cvxpy') is None,reason='CVXPY absent; execute conic calibration in Mac venv')
def test_small_CVXPY_conic_canonicalization_and_solver_one_slot():
    r=run_small_conic(n_slots=1,solver='CLARABEL',dry_run=False)
    assert r['solver_executed']
    assert r['status'].startswith('NUMERIC_CALIBRATED')
    assert verify_report(r)['valid_numeric_nonconstant_conic']
    assert r['verification']['objective']==pytest.approx(16,abs=2e-4)
