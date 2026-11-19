"""Rational classical quantum-parallel bound, noisy CPTP maps, causal SDPs."""
from fractions import Fraction as F
from itertools import product
from copy import deepcopy
import numpy as np
import pytest
from qclab.fo_two_slot_noisy_separation import (
    SCHEMA,SCOPE,EPS,P_ONES,SEQ_DIMS,PAR_DIMS,prob,
    classical_parallel_scores,classical_adaptive_scores,policy_success,
    exact_certificate,choi_channel,channel_apply,noncommutation_reference,
    reward_sequential,reward_parallel,_reorder_four_slots_choi,
    policy_witness,_pt_last,verify_serialized,run_sdp,check_sequential,check_parallel)


def test_classical_parallel_four_inputs_exact():
    assert classical_parallel_scores()=={(0,0):F(25,32),(0,1):F(197,256),
                                         (1,0):F(197,256),(1,1):F(25,32)}


def test_classical_adaptive_all_eight_deterministic_policies():
    scores=classical_adaptive_scores()
    assert len(scores)==8
    assert max(scores.values())==F(205,256)
    assert scores[(1,(0,1))]==F(205,256)
    assert len([x for x in scores.values() if x==F(205,256)])==1


def test_explicit_policy_and_all_four_histories():
    assert policy_success()==F(205,256)
    assert policy_success(mixed=True)==F(13428173,16777216)
    for o1,o2 in product(range(2),repeat=2):
        assert prob(o2,1,o1,mixed=True)>0
        assert prob(o2,o1,o2,mixed=True)>0


def test_exact_robust_continuity_lower_and_upper():
    c=exact_certificate()
    assert all(c['checks'].values())
    assert c['classical_gap']=='5/256'
    assert c['per_strategy_continuity_bound']=='1/128'
    assert c['robust_adaptive_lower']=='203/256'
    assert c['robust_parallel_upper']=='101/128'
    assert c['robust_separation_lower']=='1/256'
    assert F(c['physical_separation_lower'])>F(1,100)


def test_mixture_weight_and_probability_stochasticity():
    assert EPS==F(1,256)
    for h,i in product(range(2),repeat=2):
        assert 0<prob(h,i,0,mixed=True)<1
        assert prob(h,i,0,mixed=True)+prob(h,i,1,mixed=True)==1


def test_choi_cptp_and_psd_for_both_hypotheses():
    for h in (0,1):
        j=choi_channel(h)
        np.testing.assert_allclose(_pt_last(j),np.eye(2),atol=1e-15)
        assert np.linalg.eigvalsh(j).min()>1e-2
        assert np.trace(j)==pytest.approx(2.)


def test_channels_preserve_coherence_and_have_noncommuting_outputs():
    r=noncommutation_reference()
    assert r['commutator_frobenius']>1e-3
    assert r['coherence_output_h0']==pytest.approx(1/512)
    assert r['coherence_output_h1']==pytest.approx(1/512)
    assert r['input_dependence_h0']>.3


def test_direct_quantum_channel_action_agrees_with_choi():
    rho=np.array([[.5,.2+.1j],[.2-.1j,.5]])
    for h in (0,1):
        j=choi_channel(h)
        expected=np.einsum('ab,aobp->op',rho,j.reshape(2,2,2,2),optimize=True)
        np.testing.assert_allclose(expected,channel_apply(h,rho),atol=1e-15)


def test_reward_choi_joint_pairing_and_parallel_permutation():
    Hs=reward_sequential();Hp=reward_parallel()
    assert Hs.shape==Hp.shape==(32,32)
    assert np.linalg.norm(Hs-Hp)>1e-4
    for h in (0,1):
        j=choi_channel(h)
        a=_reorder_four_slots_choi(np.kron(j,j))
        assert a.shape==(16,16)
        assert np.linalg.norm(a-a.conj().T)<1e-15
        np.testing.assert_allclose(_reorder_four_slots_choi(a),np.kron(j,j))


def test_policy_witness_causality_and_objective():
    s=policy_witness()
    assert np.linalg.eigvalsh(s['w']).min()==0
    assert np.linalg.eigvalsh(s['w2']).min()==0
    np.testing.assert_array_equal(_pt_last(s['w1']),np.eye(1))
    np.testing.assert_array_equal(_pt_last(s['w2']),np.kron(s['w1'],np.eye(2)))
    np.testing.assert_array_equal(_pt_last(s['w']),np.kron(s['w2'],np.eye(2)))
    assert np.trace(reward_sequential()@s['w']).real==pytest.approx(float(policy_success(mixed=True)),abs=1e-15)


def test_policy_achieves_better_than_parallel_rigorous_upper():
    assert float(policy_success(mixed=True))>float(F(exact_certificate()['robust_parallel_upper']))


def test_sequential_corruption_rejected():
    w=policy_witness()
    # Not a dual solution. Supply zeros to test fail-closed behavior.
    zeros=[np.zeros(shape,complex) for shape in list(SEQ_DIMS.values())[3:]]
    r=check_sequential(w['w'],w['w2'],w['w1'],*zeros)
    assert not r['valid_numeric']
    w['w2'][0,0]+=2
    r=check_sequential(w['w'],w['w2'],w['w1'],*zeros)
    assert not r['valid_numeric']


def test_parallel_corruption_rejected():
    zero={k:np.zeros(shape,complex) for k,shape in PAR_DIMS.items()}
    r=check_parallel(*[zero[k] for k in PAR_DIMS])
    assert not r['valid_numeric']


def test_dry_run_independent_provenance():
    doc={'schema_version':SCHEMA,'scope':SCOPE,
         'scientific_status':'CAPACITY_ONLY_NO_SOLVER','solver_executed':False,
         'analytic_certificate':exact_certificate(),
         'quantum_channel_diagnostics':noncommutation_reference()}
    assert verify_serialized(doc)['capacity_only']
    doc['witnesses']={}
    with pytest.raises(ValueError,match='Dry-run'):verify_serialized(doc)


def test_reject_forged_qcs01():
    doc={'schema_version':SCHEMA,'scope':'QCS01_PROVED','solver_executed':False}
    with pytest.raises(ValueError,match='scope'):verify_serialized(doc)


def test_reject_analytic_certificate_corruption():
    doc={'schema_version':SCHEMA,'scope':SCOPE,
         'scientific_status':'CAPACITY_ONLY_NO_SOLVER','solver_executed':False,
         'analytic_certificate':exact_certificate(),
         'quantum_channel_diagnostics':noncommutation_reference()}
    doc['analytic_certificate']['classical_parallel_optimum']='0'
    with pytest.raises(ValueError,match='certificate'):verify_serialized(doc)


def test_reject_diagnostics_corruption():
    doc={'schema_version':SCHEMA,'scope':SCOPE,
         'scientific_status':'CAPACITY_ONLY_NO_SOLVER','solver_executed':False,
         'analytic_certificate':exact_certificate(),
         'quantum_channel_diagnostics':noncommutation_reference()}
    doc['quantum_channel_diagnostics']['commutator_frobenius']=0
    with pytest.raises(ValueError,match='diagnostics'):verify_serialized(doc)


def test_solver_optional():
    import importlib.util
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='CVXPY missing'):run_sdp()
    else:
        import os
        import cvxpy as cp
        if os.environ.get('QCL_RUN_CONIC_IN_TESTS')!='1':
            pytest.skip('Conic solver is exercised explicitly by runner; opt in with QCL_RUN_CONIC_IN_TESTS=1')
        if 'CLARABEL' not in cp.installed_solvers():pytest.skip('Clarabel unavailable')
        report=run_sdp(solver='CLARABEL')
        assert report['verification']['sequential']['valid_numeric']
        assert report['verification']['parallel']['valid_numeric']
        assert verify_serialized(report)['valid_numeric']


def test_exact_full_quantum_parallel_dual_is_psd_and_upper_bound():
    from qclab.fo_two_slot_noisy_separation import quantum_parallel_base_exact_dual,_pt_parallel_output
    x,z=quantum_parallel_base_exact_dual()
    h=np.zeros((32,32),complex)
    for hyp in (0,1):
        j=choi_channel(hyp,mixed=False)
        proj=np.diag([int(f==hyp) for f in range(2)])
        h+=.5*np.kron(_reorder_four_slots_choi(np.kron(j,j)).T,proj)
    assert np.linalg.eigvalsh(np.kron(x,np.eye(2))-h).min()>-1e-14
    assert np.linalg.eigvalsh(np.kron(z,np.eye(4))-_pt_parallel_output(x)).min()>-1e-14
    assert z[0,0].real==pytest.approx(25/32)


def test_classical_parallel_primal_reaches_exact_quantum_dual():
    from qclab.fo_two_slot_noisy_separation import parallel_classical_witness
    witness=parallel_classical_witness(0,0,mixed=False)
    assert np.linalg.eigvalsh(witness['t']).min()==0
    assert np.trace(witness['rho'])==1
    np.testing.assert_array_equal(_pt_last(witness['t']),np.kron(witness['rho'],np.eye(4)))
    h=np.zeros((32,32),complex)
    for hyp in (0,1):
        j=choi_channel(hyp,mixed=False)
        proj=np.diag([int(f==hyp) for f in range(2)])
        h+=.5*np.kron(_reorder_four_slots_choi(np.kron(j,j)).T,proj)
    assert np.trace(h@witness['t']).real==pytest.approx(25/32,abs=1e-15)


def test_mixed_parallel_choi_contraction_matches_direct_probabilities():
    from qclab.fo_two_slot_noisy_separation import parallel_classical_witness
    for i,j in product(range(2),repeat=2):
        witness=parallel_classical_witness(i,j)
        expected=sum((max(F(1,2)*prob(0,i,o,mixed=True)*prob(0,j,q,mixed=True),
                          F(1,2)*prob(1,i,o,mixed=True)*prob(1,j,q,mixed=True))
                      for o,q in product(range(2),repeat=2)),F(0))
        got=np.trace(reward_parallel()@witness['t']).real
        assert got==pytest.approx(float(expected),abs=1e-14)


def test_channels_as_linear_maps_do_not_commute_under_composition():
    r=noncommutation_reference()
    assert r['map_composition_commutator_frobenius']>.4


def test_reject_nonfinite_claimed_commutator():
    doc={'schema_version':SCHEMA,'scope':SCOPE,
         'scientific_status':'CAPACITY_ONLY_NO_SOLVER','solver_executed':False,
         'analytic_certificate':exact_certificate(),
         'quantum_channel_diagnostics':noncommutation_reference()}
    doc['quantum_channel_diagnostics']['commutator_frobenius']=float('nan')
    with pytest.raises(ValueError,match='diagnostics'):verify_serialized(doc)
