"""Quantum PSD pilot regression: coherent effects, exact and numerical witnesses."""
from copy import deepcopy
from fractions import Fraction as F
import numpy as np
import pytest
from qclab.quantum_tester_sdp import (
 SCHEMA,SCOPE,exact_one_slot_witness,verify_exact_serialized,
 problem_states,helstrom_reference,matrix_from_real_params,real_params_from_matrix,
 run_quantum_tester,verify_numeric_serialized,evaluate_witness,
)


def test_exact_one_slot_coherent_witness():
    cert=exact_one_slot_witness()
    assert verify_exact_serialized(cert)=={'valid_exact':True,'optimum':'3/4','coherence_advantage':'1/10'}
    assert cert['primal_m'][0][1]=='-2/5'
    assert F(cert['primal_objective'])-F(cert['restricted_diagonal_optimum'])==F(1,10)


def test_exact_verifier_rejects_modified_matrices():
    cert=exact_one_slot_witness()
    fake=deepcopy(cert);fake['primal_m'][0][1]='-1/4'
    with pytest.raises(ValueError,match='altered'):verify_exact_serialized(fake)
    fake=deepcopy(cert);fake['rho1'][0][0]='1/3'
    with pytest.raises(ValueError,match='State'):verify_exact_serialized(fake)


@pytest.mark.parametrize('n',[1,2])
def test_state_discrimination_problem_is_noncommutative(n):
    a,b=problem_states(n)
    assert np.linalg.norm(a@b-b@a)>1e-5
    assert np.min(np.linalg.eigvalsh(a))>0
    assert np.min(np.linalg.eigvalsh(b))>0
    _,_,opt,diag=helstrom_reference(a,b)
    assert opt-diag>0.09


def test_complex_hermitian_parameterization_roundtrip():
    a=np.array([[.2,.2+.3j], [.2-.3j,.5]])
    p=real_params_from_matrix(a)
    assert len(p)==4
    np.testing.assert_allclose(matrix_from_real_params(p,2),a,atol=1e-15)
    b=np.eye(4,dtype=complex)
    b[0,3]=.03-.4j;b[3,0]=.03+.4j
    np.testing.assert_allclose(matrix_from_real_params(real_params_from_matrix(b),4),b)


@pytest.mark.parametrize('n',[1,2])
def test_real_cutting_plane_primal_and_dual_both_solved(n):
    result=run_quantum_tester(n,backend='cutting_plane')
    assert result['solver']['solver_family']=='SEMIDEFINITE_OUTER_APPROXIMATION_BY_LINEAR_PROGRAMMING'
    assert not result['solver']['is_actual_conic_sdp_solver']
    assert result['verification']['valid_numeric']
    assert result['n_psd_blocks']==4
    assert result['n_real_scalar_variables']==2*(2**n)**2
    assert verify_numeric_serialized(result)['valid_numeric']


def test_numerical_not_proof():
    result=run_quantum_tester(1)
    assert result['status']=='NUMERIC_NOT_CERTIFIED'
    assert result['verification']['numeric_not_a_certificate']


def test_numeric_verifier_rejects_modified_psd():
    result=run_quantum_tester(1)
    result['witnesses']['povm_m_real'][0][0]=10
    with pytest.raises(ValueError,match='invalid'):verify_numeric_serialized(result)


def test_numeric_verifier_rejects_modified_dual():
    result=run_quantum_tester(2)
    result['witnesses']['dual_y_real']=[[0.0]*4 for _ in range(4)]
    with pytest.raises(ValueError,match='invalid'):verify_numeric_serialized(result)


def test_numeric_verifier_rejects_metadata():
    result=run_quantum_tester(1)
    result['scope']='QCS01_SOLVED'
    with pytest.raises(ValueError,match='schema/scope'):verify_numeric_serialized(result)


def test_invalid_problem_and_solver_backend():
    with pytest.raises(ValueError,match='only 1 or 2'):problem_states(4)
    with pytest.raises(ValueError,match='backend'):run_quantum_tester(1,backend='madeup')


def test_cvxpy_optional_backend_is_fail_closed():
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='CVXPY_MISSING'):run_quantum_tester(1,backend='cvxpy')
    else:
        pytest.skip('Optional conic backend tested by integration run when solver is installed')


def test_complex_eigenvector_cut_linearization():
    from qclab.quantum_cutting_plane import ray_coefficient as _ray_coefficient
    rng=np.random.default_rng(99)
    for d in (2,4):
        x=rng.normal(size=d*d)
        v=rng.normal(size=d)+1j*rng.normal(size=d)
        v=v/np.linalg.norm(v)
        np.testing.assert_allclose(_ray_coefficient(v)@x,
                                   np.vdot(v,matrix_from_real_params(x,d)@v).real,atol=1e-12)


def test_conic_optional_backend_when_available():
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        pytest.skip('CVXPY is not installed; conic solver not executed')
    import cvxpy as cp
    candidates=[x for x in ('CLARABEL','SCS') if x in cp.installed_solvers()]
    if not candidates:pytest.skip('No conic SDP-capable backend installed')
    result=run_quantum_tester(1,backend='cvxpy',solver=candidates[0])
    assert result['solver']['is_actual_conic_sdp_solver']
    assert verify_numeric_serialized(result)['valid_numeric']


def test_offline_report_verifier_requires_no_optimizer():
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    p=Path(__file__).resolve().parents[1]/'scripts/verify_quantum_tester_sdp.py'
    spec=spec_from_file_location('qcl_verify_quantum_tester',p)
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    report=mod.verify(Path(__file__).resolve().parents[1]/'evidence/fo-quantum-povm-pilot.json')
    assert report['verifier_solver_calls']==0 and report['exact']['valid_exact']
    assert all(r['valid_numeric'] for r in report['numerical'])


def test_numeric_verifier_rejects_changed_reported_optimum():
    result=run_quantum_tester(1)
    result['verification']['primal_success']=0.99
    with pytest.raises(ValueError,match='numerical result differs'):verify_numeric_serialized(result)


def test_numeric_verifier_rejects_mislabeling_conic_solver():
    result=run_quantum_tester(1)
    result['solver']['is_actual_conic_sdp_solver']=True
    with pytest.raises(ValueError,match='mislabeled'):verify_numeric_serialized(result)
