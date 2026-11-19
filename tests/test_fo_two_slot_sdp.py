"""Exact two-slot comb proof, full-Hermitian numerical checks and adversarial tests."""
from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import numpy as np
import pytest
from qclab.fo_two_slot_sdp import (DIMS,SCHEMA,SCOPE,exact_certificate,
    objective_diagonal,p_b,_arrays_from_rationals,check_numeric,verify_serialized)


def fixture():
    cert=exact_certificate()
    w=_arrays_from_rationals(cert)
    return {'schema_version':SCHEMA,'scope':SCOPE,'solver_executed':True,
            'scientific_status':'NUMERIC_VALIDATED_CVXPY_CONIC; NOT_QCS01',
            'analytic_certificate':cert,
            'witnesses':{k:{'real':v.real.tolist(),'imag':v.imag.tolist()} for k,v in w.items()},
            'verification':check_numeric(*[w[k] for k in DIMS]),
            'solver':{'backend':'cvxpy/CLARABEL'}}


def test_exact_certificate_full_hermitian_optimum():
    c=exact_certificate()
    assert all(c['checks'].values())
    assert c['objective_primal']==c['objective_dual']=='15/16'
    assert c['gap']=='0'
    assert c['adaptation_advantage']=='1/16'
    assert c['chosen_second_input_by_first_output']==[0,1]


def test_numeric_full_psd_and_three_causal_constraints():
    c=exact_certificate(); mats=_arrays_from_rationals(c)
    v=check_numeric(*[mats[k] for k in DIMS]); assert v['valid_numeric']
    assert max(v['causal_frobenius_residuals'].values())==0
    assert min(v['min_psd_eigenvalues'].values())==0
    assert v['duality_gap']==0


def test_h_choi_classical_channels_and_independent_enumeration():
    h=objective_diagonal()
    assert len(h)==32
    for f,i1,o1,i2,o2 in product(range(2),repeat=5):
        idx=((((i1*2+o1)*2+i2)*2+o2)*2+f)
        assert h[idx]==F(1,2)*((F(3,4),F(1,4)) if f==0 else (F(1,4),F(3,4)))[o1]*p_b(f,i2,o2)
    best=F(0)
    best_fixed=[F(0),F(0)]
    for i2_by_o1 in product(range(2),repeat=2):
        t=F(0)
        for o1,o2 in product(range(2),repeat=2):
            t+=max(h[((((0*2+o1)*2+i2_by_o1[o1])*2+o2)*2+f)] for f in range(2))
        best=max(best,t)
        if i2_by_o1[0]==i2_by_o1[1]:
            best_fixed[i2_by_o1[0]]=max(best_fixed[i2_by_o1[0]],t)
    assert best==F(15,16)
    assert best_fixed==[F(7,8),F(7,8)]


def test_no_unaccounted_quantum_advantage_certified_by_dual():
    v=fixture()['verification']
    assert v['valid_numeric']
    assert v['primal']==v['dual']==15/16


def test_offline_verification_of_witnesses():
    assert verify_serialized(fixture())['valid_numeric']


def test_bad_scope_is_rejected():
    x=fixture();x['scope']='QCS01_PROVED'
    with pytest.raises(ValueError,match='scope'):
        verify_serialized(x)


def test_analytic_certificate_tampering_is_rejected():
    x=fixture();x['analytic_certificate']['objective_dual']='1'
    with pytest.raises(ValueError,match='altered'):
        verify_serialized(x)


def test_primal_psd_corruption_is_rejected():
    x=fixture();x['witnesses']['w']['real'][0][0]=-1
    with pytest.raises(ValueError,match='failed'):
        verify_serialized(x)


def test_causality_corruption_is_rejected():
    x=fixture();x['witnesses']['w2']['real'][0][0]+=0.25
    with pytest.raises(ValueError,match='failed'):
        verify_serialized(x)


def test_dual_psd_corruption_is_rejected():
    x=fixture();x['witnesses']['dual_z']['real'][0][0]=0
    with pytest.raises(ValueError,match='failed'):
        verify_serialized(x)


def test_nonfinite_rejected():
    x=fixture();x['witnesses']['w']['real'][0][0]=float('nan')
    with pytest.raises(ValueError,match='nonfinite'):
        verify_serialized(x)


def test_claimed_objective_tampering_rejected():
    x=fixture();x['verification']['primal']=1
    with pytest.raises(ValueError,match='Tampered'):
        verify_serialized(x)


def test_missing_witness_rejected():
    x=fixture();x['witnesses'].pop('w1')
    with pytest.raises(ValueError,match='Missing'):
        verify_serialized(x)


def test_dry_run_provenance_enforced():
    x={'schema_version':SCHEMA,'scope':SCOPE,
       'analytic_certificate':exact_certificate(),
       'scientific_status':'CAPACITY_ONLY_NO_SOLVER','solver_executed':False}
    assert verify_serialized(x)['capacity_only']
    x['witnesses']={}
    with pytest.raises(ValueError,match='dry-run'):
        verify_serialized(x)


def test_objective_is_choi_contraction_with_independent_classical_channels():
    """Independent diagonal Choi tensor contraction (I1 O1 I2 O2 F)."""
    from qclab.fo_two_slot_sdp import A_OUT,B_OUT1
    h=np.diag(np.array([float(x) for x in objective_diagonal()]))
    reconstructed=np.zeros((32,32),dtype=float)
    for hyp in (0,1):
        ja=np.diag([float(A_OUT[hyp][o]) for i in (0,1) for o in (0,1)])
        jb=np.diag([float(p_b(hyp,i,o)) for i in (0,1) for o in (0,1)])
        proj=np.diag([int(f==hyp) for f in (0,1)])
        reconstructed+=0.5*np.kron(np.kron(ja,jb),proj)
    np.testing.assert_array_equal(reconstructed,h)


def test_full_hermitian_psd_checker_rejects_imaginary_nonhermitian():
    mats=_arrays_from_rationals(exact_certificate())
    mats['w'][0,1]=1j
    assert not check_numeric(*[mats[k] for k in DIMS])['valid_numeric']
