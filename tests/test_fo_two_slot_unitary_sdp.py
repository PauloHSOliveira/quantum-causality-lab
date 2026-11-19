"""Unitary two-slot comb: analytic and negative-verifier regression fixtures."""
import math
import json
from pathlib import Path
import numpy as np
import pytest
from qclab.fo_two_slot_unitary_sdp import (
    SCHEMA,SCOPE,DIMS,THETA,unitary_boxes,choi_unitary,objective,
    _pt_last,reference,sequential_comb,analytic_check,check_numeric,
    verify_serialized,run_sdp,_validated_solver_status)


def report_fixture():
    return {'schema_version':SCHEMA,'scope':SCOPE,'scientific_status':'CAPACITY_ONLY_NO_SOLVER',
            'solver_executed':False,'analytic_calibration':analytic_check()}


def test_unitaries_are_unitary():
    for u in unitary_boxes():np.testing.assert_allclose(u.conj().T@u,np.eye(2),atol=1e-14)


def test_nonreplacement_input_influences_output():
    for u in unitary_boxes():
        rho0=u@np.diag([1,0])@u.conj().T
        rho1=u@np.diag([0,1])@u.conj().T
        assert np.linalg.norm(rho0-rho1)>1.4


def test_channels_have_choi_cptp_and_rank_one():
    for u in unitary_boxes():
        j=choi_unitary(u)
        np.testing.assert_allclose(_pt_last(j),np.eye(2),atol=1e-14)
        vals=np.linalg.eigvalsh(j)
        assert vals[-1]==pytest.approx(2,abs=1e-14)
        assert np.max(np.abs(vals[:-1]))<1e-14


def test_choi_relative_phase_is_complex():
    assert abs(choi_unitary(unitary_boxes()[1])[0,3].imag)>0.5


def test_objective_hermitian_and_dims():
    h=objective()
    assert h.shape==(32,32)
    np.testing.assert_allclose(h,h.conj().T,atol=1e-14)


def test_objective_independent_choi_construction():
    h=np.zeros((32,32),complex)
    for k,u in enumerate(unitary_boxes()):
        p=np.diag([int(i==k) for i in range(2)])
        j=choi_unitary(u)
        h+=.5*np.kron(np.kron(j.T,j.T),p)
    np.testing.assert_allclose(objective(),h,atol=1e-14)


def test_single_query_analytic_075():
    assert reference()['single_query_optimum']==pytest.approx(.75,abs=1e-13)


def test_two_query_optimum_formula():
    r=reference()
    assert r['two_query_adaptive_upper_bound']==pytest.approx((2+math.sqrt(3))/4)


def test_sequential_achievability():
    assert reference()['sequential_two_query_success']==pytest.approx(.9330127018922193)


def test_parallel_bell_achievability():
    r=reference()
    assert r['parallel_entangled_bell_success']==pytest.approx(r['two_query_adaptive_upper_bound'])


def test_parallel_product_is_suboptimal_for_this_probe():
    r=reference()
    assert r['parallel_product_plus_probe_success']==pytest.approx(.8307189138830737)
    assert r['parallel_product_plus_probe_success']<r['two_query_adaptive_upper_bound']


def test_analytic_comb_witness_is_psd():
    w=sequential_comb()
    for name in ('w','w2','w1'):
        assert np.linalg.eigvalsh(w[name]).min()>-1e-12


def test_analytic_comb_first_causal_normalization():
    w=sequential_comb()
    np.testing.assert_allclose(_pt_last(w['w1']),np.eye(1),atol=1e-14)


def test_analytic_comb_second_causal_normalization():
    w=sequential_comb()
    np.testing.assert_allclose(_pt_last(w['w2']),np.kron(w['w1'],np.eye(2)),atol=1e-14)


def test_analytic_comb_final_causal_normalization():
    w=sequential_comb()
    np.testing.assert_allclose(_pt_last(w['w']),np.kron(w['w2'],np.eye(2)),atol=1e-14)


def test_analytic_comb_objective_matches_helstrom():
    w=sequential_comb()
    assert np.trace(objective()@w['w']).real==pytest.approx(reference()['two_query_adaptive_upper_bound'],abs=1e-12)


def test_analytic_calibration_passes():
    assert analytic_check()['valid_analytic_calibration']


def test_dry_run_verification():
    assert verify_serialized(report_fixture())['capacity_only']


def test_reject_forged_scope():
    r=report_fixture();r['scope']='QCS01_PROVED'
    with pytest.raises(ValueError,match='scope'):verify_serialized(r)


def test_reject_tampered_analytic_value():
    r=report_fixture();r['analytic_calibration']['reference']['two_query_adaptive_upper_bound']=1.0
    with pytest.raises(ValueError,match='analytic'):verify_serialized(r)


def test_reject_dry_run_forged_execution():
    r=report_fixture();r['solver_executed']=True
    with pytest.raises(ValueError,match='Dry-run'):verify_serialized(r)


def test_reject_dry_run_with_witnesses():
    r=report_fixture();r['witnesses']={}
    with pytest.raises(ValueError,match='Dry-run'):verify_serialized(r)


def test_reject_nonfinite_analytic():
    r=report_fixture();r['analytic_calibration']['reference']['two_query_adaptive_upper_bound']=float('nan')
    with pytest.raises(ValueError,match='analytic'):verify_serialized(r)


def test_reject_malformed_numeric_witness():
    w=sequential_comb()
    mats=(w['w'],w['w2'],w['w1'],np.zeros((16,16)),np.zeros((4,4)),np.zeros((1,1)))
    assert not check_numeric(*mats)['valid_numeric']


def test_optional_conic_solver():
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='CVXPY missing'):run_sdp()
    else:
        import cvxpy as cp
        if 'CLARABEL' not in cp.installed_solvers():pytest.skip('Clarabel missing')
        report=run_sdp()
        assert report['verification']['valid_numeric']
        assert verify_serialized(report)['valid_numeric']

def test_optimal_inaccurate_is_accepted_only_after_independent_validation():
    passed={'valid_numeric':True}
    assert _validated_solver_status('optimal','optimal',passed)=='NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01'
    assert _validated_solver_status('optimal','optimal_inaccurate',passed)=='NUMERIC_VALIDATED_CVXPY_CONIC_SOLVER_INACCURATE; NOT_QCS01'
    assert _validated_solver_status('optimal_inaccurate','optimal',passed)=='NUMERIC_VALIDATED_CVXPY_CONIC_SOLVER_INACCURATE; NOT_QCS01'


def test_inaccurate_solver_status_cannot_bypass_numeric_checks():
    with pytest.raises(RuntimeError, match='Independent numerical'):
        _validated_solver_status('optimal','optimal_inaccurate',{'valid_numeric':False})
    with pytest.raises(RuntimeError, match='Unexpected conic solver statuses'):
        _validated_solver_status('optimal','infeasible',{'valid_numeric':True})


def test_unknown_solver_status_is_rejected_even_when_numeric_claim_is_pass():
    with pytest.raises(RuntimeError, match='Unexpected conic solver statuses'):
        _validated_solver_status('optimal','unbounded',{'valid_numeric':True})
