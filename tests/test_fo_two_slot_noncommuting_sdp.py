"""Noncommuting two-slot FO comb: Helstrom, primal/dual, causality, corruption."""
from copy import deepcopy
import json
import numpy as np
import pytest
from qclab.fo_two_slot_noncommuting_sdp import (
    SCHEMA,SCOPE,DIMS,states,channel_choi,helstrom_reference,analytic_comb_witnesses,
    reward_matrix,check_numeric,verify_analytic_construction,verify_serialized,run_sdp)


def analytical():
    return analytic_comb_witnesses()


def signed_report():
    w=analytical()
    return {'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':True,
            'scientific_status':'NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01',
            'solver':{'backend':'cvxpy/CLARABEL'},
            'analytic_reference':verify_analytic_construction(),
            'witnesses':{k:{'real':m.real.tolist(),'imag':m.imag.tolist()} for k,m in w.items()},
            'verification':check_numeric(*[w[k] for k in DIMS])}


def test_noncummutative_states():
    a,b=states()
    assert np.linalg.norm(a@b-b@a,'fro')>0.3
    for rho in (a,b):
        assert np.all(np.linalg.eigvalsh(rho)>0)
        np.testing.assert_allclose(np.trace(rho),1)


def test_replacement_channels_are_choi_cptp():
    for rho in states():
        j=channel_choi(rho)
        np.testing.assert_allclose(np.einsum('iojo->ij',j.reshape(2,2,2,2)),np.eye(2))
        assert np.linalg.eigvalsh(j).min()>0


def test_reward_matrix_from_two_identical_channels():
    expected=sum((.5*np.kron(np.kron(channel_choi(rho).T,channel_choi(rho).T),
                                 np.diag([int(k==h) for k in range(2)]))
                  for h,rho in enumerate(states())),np.zeros((32,32),complex))
    np.testing.assert_allclose(reward_matrix(),expected)
    assert reward_matrix().shape==(32,32)


def test_independent_helstrom_formula():
    r0,r1=states()
    sigma0=np.kron(r0,r0);sigma1=np.kron(r1,r1)
    formula=.5+.25*np.linalg.norm(sigma0-sigma1,ord='nuc')
    assert abs(helstrom_reference()['optimum']-formula)<1e-13
    assert abs(formula-.8069414026930973)<1e-12


def test_diagonal_only_benchmark():
    assert abs(helstrom_reference()['diagonal_only_optimum']-.695)<1e-13
    assert helstrom_reference()['basis_diagonal_advantage']>.11


def test_helstrom_povm_effect_and_dual():
    r=helstrom_reference()
    m=r['effect'];yh=r['dual_y'];eye=np.eye(4)
    assert np.linalg.eigvalsh(m).min()>-1e-12
    assert np.linalg.eigvalsh(eye-m).min()>-1e-12
    assert np.linalg.eigvalsh(yh-.5*r['sigma0']).min()>-1e-12
    assert np.linalg.eigvalsh(yh-.5*r['sigma1']).min()>-1e-12
    assert abs(np.trace(yh).real-r['optimum'])<1e-12


def test_explicit_general_comb_primal_dual_and_all_causalities():
    a=verify_analytic_construction()['witness_verification']
    assert a['valid_numeric']
    # Analytic witnesses use float64 eigendecompositions and contractions.
    # Allow roundoff while remaining stricter than the verifier's 1e-9 tolerance.
    assert abs(a['duality_gap']) <= 1e-12
    assert all(abs(v) <= 1e-12 for v in a['causal_frobenius_residuals'].values())
    assert min(a['min_psd_eigenvalues'].values())>-1e-12


def test_joint_effect_is_embedded_in_valid_comb():
    m=analytical()['w']
    r=helstrom_reference()['effect']
    indices=[[((((0*2+o1)*2+0)*2+o2)*2+f) for o1 in range(2) for o2 in range(2)]
             for f in range(2)]
    for f,idx in enumerate(indices):
        np.testing.assert_allclose(m[np.ix_(idx,idx)],(r if f==0 else np.eye(4)-r).T)


def test_full_choi_contraction_equals_joint_helstrom_success():
    w=analytical()['w'];h=reward_matrix()
    value=float(np.trace(h@w).real)
    r=helstrom_reference()
    assert abs(value-r['optimum'])<1e-13


def test_independent_verifier_roundtrip():
    assert verify_serialized(signed_report())['valid_numeric']


def test_reject_scope_tampering():
    x=signed_report();x['scope']='QUANTUM_SWITCH_PROVED'
    with pytest.raises(ValueError,match='scope'):verify_serialized(x)


def test_reject_analytic_reference_tampering():
    x=signed_report();x['analytic_reference']['reference']['optimum']=.9
    with pytest.raises(ValueError,match='analytic'):verify_serialized(x)


def test_reject_psd_corruption():
    x=signed_report();x['witnesses']['w']['real'][0][0]=-1
    with pytest.raises(ValueError,match='Invalid numeric'):verify_serialized(x)


def test_reject_second_causal_constraint_corruption():
    x=signed_report();x['witnesses']['w2']['real'][0][0]+=0.1
    with pytest.raises(ValueError,match='Invalid numeric'):verify_serialized(x)


def test_reject_dual_corruption():
    x=signed_report();x['witnesses']['dual_z']['real'][0][0]=0
    with pytest.raises(ValueError,match='Invalid numeric'):verify_serialized(x)


def test_reject_nonfinite():
    x=signed_report();x['witnesses']['w']['real'][0][0]=float('nan')
    with pytest.raises(ValueError,match='Malformed witness'):verify_serialized(x)


def test_reject_forged_optimum():
    x=signed_report();x['verification']['primal']=1.
    with pytest.raises(ValueError,match='Tampered'):verify_serialized(x)


def test_dry_run_never_claims_solver_execution():
    x={'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':False,
       'scientific_status':'CAPACITY_ONLY_NO_SOLVER',
       'analytic_reference':verify_analytic_construction()}
    assert verify_serialized(x)['capacity_only']
    x['witnesses']={}
    with pytest.raises(ValueError,match='capacity-only'):verify_serialized(x)


def test_solver_optional():
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='CVXPY not installed'):run_sdp()
    else:
        import cvxpy as cp
        if 'CLARABEL' not in cp.installed_solvers():
            pytest.skip('Clarabel unavailable')
        r=run_sdp(solver='CLARABEL')
        assert r['verification']['valid_numeric']
        assert verify_serialized(r)['valid_numeric']


def test_complex_hermitian_phase_twist_checks_transposes(monkeypatch):
    """Choi link transposes remain correct for complex, non-real matrices."""
    import qclab.fo_two_slot_noncommuting_sdp as mod
    a,b=states()
    rotated=np.array([[b[0,0],1j*b[0,1]],[-1j*b[1,0],b[1,1]]],complex)
    assert np.linalg.norm(rotated-rotated.T)>0.5
    monkeypatch.setattr(mod,'states',lambda:(a,rotated))
    v=mod.verify_analytic_construction()['witness_verification']
    assert v['valid_numeric']
    assert abs(v['primal']-.8069414026930973)<1e-12
