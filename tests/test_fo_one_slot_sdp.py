"""FO one-slot causal SDP exact fixture and fail-closed independent verifier."""
from copy import deepcopy
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import numpy as np
import pytest
from qclab.fo_one_slot_sdp import (
    SCHEMA,SCOPE,exact_one_slot_comb_witness,check_numeric,
    rational_problem,real_problem,verify_serialized,run_one_slot_comb)
from qclab.certification import psd_exact,eye,inner,trace


def _numeric_fixture():
    q=exact_one_slot_comb_witness()
    matrices=[np.array([[float(F(v)) for v in row] for row in q[k]],dtype=complex)
              for k in ('w_real','w1_real','dual_x_real','dual_y_real')]
    return q,matrices


def _serialized(mats):
    return {key:{'real':arr.real.tolist(),'imag':arr.imag.tolist()}
            for key,arr in zip(('w','w1','dual_x','dual_y'),mats)}


def _report():
    cert,mats=_numeric_fixture()
    return {'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':True,
            'solver':{'backend':'cvxpy/CLARABEL'},
            'analytic_certificate':cert,
            'witnesses':_serialized(mats),
            'verification':check_numeric(*mats)}


def test_exact_compositional_primal_dual_certificate():
    cert=exact_one_slot_comb_witness()
    assert all(cert['checks'].values())
    assert cert['objective_primal']==cert['objective_dual']=='3/4'
    assert cert['gap']=='0'
    assert F(cert['objective_primal'])==F(3,4)


def test_four_psd_matrices_and_causal_traces():
    _,mats=_numeric_fixture()
    v=check_numeric(*mats)
    assert v['valid_numeric']
    assert v['causal_frobenius_residuals']=={'first':0.,'final':0.}
    assert abs(v['primal']-.75)<1e-12
    assert min(v['min_psd_eigenvalues'].values())>-1e-12


def test_exact_h_matches_numeric_h():
    _,_,_,_,h=rational_problem()
    np.testing.assert_allclose(real_problem(),np.array([[float(x) for x in row] for row in h]))
    assert real_problem().shape==(16,16)


def test_report_verifier_reconstructs_without_solver():
    report=_report()
    v=verify_serialized(report)
    assert v['valid_numeric']
    assert abs(v['duality_gap'])<1e-12


def test_invalid_scope_rejected():
    d=_report();d['scope']='QCS01_PROVED'
    with pytest.raises(ValueError,match='schema/scope'):
        verify_serialized(d)


def test_analytic_certificate_edit_rejected():
    d=_report();d['analytic_certificate']['objective_primal']='1'
    with pytest.raises(ValueError,match='altered'):
        verify_serialized(d)


def test_causal_trace_corruption_rejected():
    d=_report();d['witnesses']['w1']['real'][0][0]+=.2
    with pytest.raises(ValueError,match='invalid comb witness'):
        verify_serialized(d)


def test_primal_psd_corruption_rejected():
    d=_report();d['witnesses']['w']['real'][0][0]=-1.0
    with pytest.raises(ValueError,match='invalid comb witness'):
        verify_serialized(d)


def test_dual_corruption_rejected():
    d=_report();d['witnesses']['dual_y']['real'][0][0]=0
    with pytest.raises(ValueError,match='invalid comb witness'):
        verify_serialized(d)


def test_nonfinite_rejected():
    d=_report();d['witnesses']['w']['real'][0][0]=float('nan')
    with pytest.raises(ValueError,match='nonfinite'):
        verify_serialized(d)


def test_tampered_reported_objective_rejected():
    d=_report();d['verification']['primal']=.9
    with pytest.raises(ValueError,match='Tampered'):
        verify_serialized(d)


def test_solver_provenance_rejected():
    d=_report();d['solver']['backend']='LP_HIGHS'
    with pytest.raises(ValueError,match='provenance'):
        verify_serialized(d)


def test_cvxpy_optional_available_only():
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='CVXPY_MISSING'):
            run_one_slot_comb()
    else:
        import cvxpy as cp
        if 'CLARABEL' not in cp.installed_solvers():
            pytest.skip('CVXPY available without Clarabel')
        report=run_one_slot_comb()
        assert report['verification']['valid_numeric']
        assert verify_serialized(report)['valid_numeric']
        assert report['solver']['canonical_primal_A_shape'][0]>0


def test_external_choi_contraction_agrees_with_discrimination_objective():
    """Independent composition using existing labeled process-tensor engine."""
    from qclab.channels import Choi,apply_choi
    from qclab.tensors import LabeledOperator
    from qclab.fo_comb import apply_comb_to_slots
    from qclab.quantum_tester_sdp import problem_states
    _,mats=_numeric_fixture();w=mats[0]
    process=LabeledOperator(w,('P','I1','O1','F'),(2,2,2,2))
    scores=[]
    for h,rho in enumerate(problem_states(1)):
        choi=Choi(np.kron(np.eye(2),rho),'I1','O1',2,2)
        out_channel=apply_comb_to_slots(process,(choi,))
        sigma=apply_choi(out_channel,np.diag([1,0]).astype(complex))
        assert abs(np.trace(sigma)-1)<1e-12
        scores.append(sigma[h,h].real)
    np.testing.assert_allclose(scores,[.68,.82],atol=1e-12)
    assert abs(sum(scores)/2-.75)<1e-12
