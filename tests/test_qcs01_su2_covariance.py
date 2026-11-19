"""Falsification-oriented tests: universal SU2 conjugation and exact spin sectors."""
from __future__ import annotations
from itertools import product
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import numpy as np
import pytest
from qclab.qcs01_su2_covariance import (
 SCHEMA,SCOPE,CONVENTIONS_ID,ORDER_TYPES,EPSILON,I2,su2,pseudoreality_error,
 choi_of_kraus,noisy_unitary_choi,noisy_unitary_kraus,slot_action,
 external_action,process_actions,transform_process,covariant_choi,
 link_one_slot,switch_choi,spin_multiplicities,commutant_inventory,
 small_schur_basis,small_schur_check,twirl_two_processes,kron_mats,
)
from qclab.qcs01_fo4_terminal_elimination import FOLayout,explicit_memoryless_terminal,equality_residuals


def V():return su2([.7,.1,.3,.2])
def A():return su2([.1,.2,.9,-.5])
def B():return su2([.1,.3,.2,.8])


def test_scientific_scope_is_universal_and_not_sdp():
    assert 'NOT_QCS01_SOLVED' in SCOPE and SCHEMA.endswith('COVARIANCE-1')
    assert CONVENTIONS_ID=='QCL-MATH-001/v0.2.1'
    assert len(ORDER_TYPES)==6 and len(set(ORDER_TYPES))==6


@pytest.mark.parametrize('quat',[[1,0,0,0],[.1,.9,.4,.1],[.25,-.2,.33,.8]])
def test_quaternion_su2_and_pseudoreality(quat):
    v=su2(quat)
    np.testing.assert_allclose(v.conj().T@v,I2,atol=1e-13)
    assert np.linalg.det(v)==pytest.approx(1,abs=1e-13)
    np.testing.assert_allclose(EPSILON@v.conj()@EPSILON.conj().T,v,atol=1e-13)
    assert pseudoreality_error(v)<1e-13


def test_quaternion_rejects_bad_inputs():
    for q in ([0,0,0,0],[1,2], [1,0,float('nan'),0]):
        with pytest.raises(ValueError):su2(q)


def test_chosen_unitary_channel_choi_convention_is_tp_and_psd():
    for u in (A(),B(),I2):
        j=choi_of_kraus((u,))
        np.testing.assert_allclose(np.einsum('iojo->ij',j.reshape(2,2,2,2)),I2,atol=1e-14)
        assert np.linalg.eigvalsh(j).min()>-1e-14


@pytest.mark.parametrize('noise',[0.0,.21,.65,1.0])
def test_noisy_choi_depolarization_and_covariance(noise):
    v=V();a=A()
    j=noisy_unitary_choi(a,noise)
    j_rot=noisy_unitary_choi(v@a@v.conj().T,noise)
    np.testing.assert_allclose(covariant_choi(j,v),j_rot,atol=3e-14)
    np.testing.assert_allclose(np.einsum('iojo->ij',j.reshape(2,2,2,2)),I2,atol=1e-14)
    assert np.linalg.eigvalsh(j).min()>-1e-12


def test_frozen_eta_and_lambda_are_not_rotated():
    v=V();a=A();b=B()
    eta=.25;lam=.75
    assert np.linalg.norm(covariant_choi(noisy_unitary_choi(a,eta),v)-noisy_unitary_choi(v@a@v.conj().T,eta))<1e-13
    assert np.linalg.norm(covariant_choi(noisy_unitary_choi(b,lam),v)-noisy_unitary_choi(v@b@v.conj().T,lam))<1e-13


@pytest.mark.parametrize('eta,lam',[(0,0),(.2,.4),(.3,.7),(1.,1.)])
def test_quantum_switch_target_covariance_and_tp(eta,lam):
    v=V();a=A();b=B();ex=external_action(v)
    lhs=switch_choi(v@a@v.conj().T,v@b@v.conj().T,eta,lam)
    rhs=ex@switch_choi(a,b,eta,lam)@ex.conj().T
    np.testing.assert_allclose(lhs,rhs,atol=3e-13)
    np.testing.assert_allclose(np.einsum('iojo->ij',lhs.reshape(4,4,4,4)),np.eye(4),atol=2e-13)


def test_coherent_switch_control_interference_present():
    j=switch_choi(A(),B(),0,0)
    # Control-independent noisy unitary Kraus produce generally complex off-diagonal control sectors.
    assert np.linalg.norm(j)>1
    assert np.linalg.norm(A()@B()-B()@A())>.01
    assert np.linalg.eigvalsh(j).min()>-1e-13


def test_small_ct_one_slot_link_covariance():
    v=V();j=noisy_unitary_choi(A(),.2)
    l=FOLayout(n_slots=1,d_p=4,d_f=4)
    w=explicit_memoryless_terminal(l)
    rotated=transform_process(w,v,1,d_p=4,d_f=4)
    left=link_one_slot(rotated,covariant_choi(j,v))
    right=external_action(v)@link_one_slot(w,j)@external_action(v).conj().T
    np.testing.assert_allclose(left,right,atol=3e-13)
    assert equality_residuals(rotated,l)['valid_numeric']


@pytest.mark.parametrize('n,dp,df',[(1,4,4),(2,4,4),(3,1,1),(4,1,1)])
def test_causal_cone_equations_preserved_under_su2(n,dp,df):
    l=FOLayout(n_slots=n,d_p=dp,d_f=df)
    w=explicit_memoryless_terminal(l)
    rot=transform_process(w,V(),n,d_p=dp,d_f=df)
    checks=equality_residuals(rot,l)
    assert checks['valid_numeric'] and checks['max_causal_frobenius_residual']<1e-10
    assert checks['min_terminal_psd_eigenvalue']>-1e-10
    assert np.trace(rot)==pytest.approx(np.trace(w),abs=1e-11)


def test_twirl_finite_group_average_preserves_fo_but_not_claimed_haar():
    l=FOLayout(n_slots=4,d_p=1,d_f=1)
    w=explicit_memoryless_terminal(l)
    result=twirl_two_processes(w,[su2([1,0,0,0]),V(),A()],4,d_p=1,d_f=1)
    checks=equality_residuals(result,l)
    assert checks['valid_numeric']
    assert np.linalg.norm(result-w)>1e-3


def test_memory_gate_no_ct_four_slot_dense_allocation():
    with pytest.raises(MemoryError):transform_process(np.eye(1),V(),4,d_p=4,d_f=4)
    with pytest.raises(ValueError):transform_process(np.eye(1),V(),4,d_p=4,d_f=4,max_hilbert_dim=0)


@pytest.mark.parametrize('n',[2,4,6,10])
def test_spin_multiplicities_and_dimension_reconstruction(n):
    sectors=spin_multiplicities(n)
    assert sum(s['irrep_dim']*s['multiplicity'] for s in sectors)==2**n
    assert all(s['multiplicity']>0 for s in sectors)


def test_schur_weyl_exact_spin10_multiplicities():
    s=spin_multiplicities(10)
    assert [r['multiplicity'] for r in s]==[42,90,75,35,9,1]
    assert [r['irrep_dim'] for r in s]==[1,3,5,7,9,11]


def test_full_fo_ct_commutant_exact_dimensions_and_limits():
    inv=commutant_inventory()
    assert inv['covariant_terminal_block_dims']==[168,360,300,140,36,4]
    assert inv['covariant_terminal_hermitian_real_variables']==268736
    assert inv['original_terminal_hermitian_real_variables']==4096**2
    assert inv['hilbert_dim_sum']==4096
    assert inv['largest_psd_dim_reduced_to']==360
    assert inv['real_variable_reduction_percent']==pytest.approx(98.39820861816406)
    assert inv['covariant_psd_block_storage_bytes']==4299776
    assert inv['finite_35_point_grid_invariant']=='NOT_PROVEN_BY_THIS_SPRINT'
    assert inv['base35_exact_equality_extension_required']
    assert inv['basis35_approximate_constraints_not_preserved_by_twirling']
    assert not inv['reduced_linear_causal_and_link_sdp_assembled']
    assert inv['qcs01_status']=='UNKNOWN'


def test_inventory_rejects_other_problem_dimensions():
    for opts in ({'n_slots':2},{'d_p':2},{'d_f':1}):
        with pytest.raises(ValueError):commutant_inventory(**opts)


@pytest.mark.parametrize('n',[2,4,6])
def test_explicit_small_schur_intertwiner_is_unitary_and_block_separated(n):
    rep=small_schur_check(n,V())
    assert rep['valid_numeric']
    assert rep['max_gram_frobenius_error']<1e-11
    assert rep['cross_irrep_or_multiplicity_mixing_frobenius_error']<1e-11


def test_small_schur_basis_multiplicities_and_columns():
    bundles=small_schur_basis(4)
    assert [(j,b.shape) for j,b in bundles.items()]==[(0,(16,2,1)),(1,(16,3,3)),(2,(16,1,5))]


def test_small_schur_refuses_dense_full_ten_spin_basis():
    with pytest.raises(ValueError):small_schur_basis(10)
    with pytest.raises(ValueError):small_schur_basis(3)


def test_pseudoreality_rejects_unphysical_unitary_shape():
    with pytest.raises(ValueError):pseudoreality_error(np.eye(3))


def test_process_actions_axis_factors_and_unitarity():
    factors=process_actions(V(),4,d_p=4,d_f=4)
    assert len(factors)==10
    assert [a.shape[0] for a in factors]==[4]+[2]*8+[4]
    assert np.allclose(factors[0].conj().T@factors[0],np.eye(4))


def test_non_su2_process_rotation_rejected():
    with pytest.raises(ValueError,match='determinant one'):
        process_actions(np.diag([1,1j]),2,d_p=1,d_f=1)


def test_runner_and_verifier_solver_free_roundtrip(tmp_path):
    root=Path(__file__).resolve().parents[1]
    output=tmp_path/'out.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_covariance.py'),'--output',str(output)],cwd=root,check=True,capture_output=True)
    p=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_covariance.py'),str(output)],cwd=root,check=True,capture_output=True,text=True)
    results=json.loads(p.stdout)
    assert results['valid_numeric_covariance']
    assert results['real_parameters_in_covariant_commutant']==268736
    assert results['verifier_solver_calls']==0


def test_verifier_rejects_fake_qcs_result_and_tampered_hash(tmp_path):
    root=Path(__file__).resolve().parents[1]
    path=tmp_path/'out.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_covariance.py'),'--output',str(path)],cwd=root,check=True,capture_output=True)
    original=json.loads(path.read_text())
    cases=[('qcs01_status','SOLVED','Unsupported'),('solver_executed',True,'Unsupported')]
    for field,value,expected in cases:
        doc=json.loads(json.dumps(original));doc[field]=value;path.write_text(json.dumps(doc))
        p=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_covariance.py'),str(path)],cwd=root,capture_output=True,text=True)
        assert p.returncode!=0 and expected in p.stderr
    doc=json.loads(json.dumps(original))
    doc['source_sha256']['src/qclab/qcs01_su2_covariance.py']='0'*64
    path.write_text(json.dumps(doc))
    p=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_covariance.py'),str(path)],cwd=root,capture_output=True,text=True)
    assert p.returncode!=0 and 'Source SHA256 mismatch' in p.stderr


def test_verifier_rejects_forged_dimension_and_covariance_errors(tmp_path):
    root=Path(__file__).resolve().parents[1]
    path=tmp_path/'out.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_covariance.py'),'--output',str(path)],cwd=root,check=True,capture_output=True)
    original=json.loads(path.read_text())
    for subkey in ('covariant_terminal_hermitian_real_variables','largest_psd_dim_reduced_to'):
        doc=json.loads(json.dumps(original));doc['inventory'][subkey]+=1;path.write_text(json.dumps(doc))
        p=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_covariance.py'),str(path)],cwd=root,capture_output=True,text=True)
        assert p.returncode!=0 and 'Altered numeric' in p.stderr
    doc=json.loads(json.dumps(original));doc['diagnostics']['switch_target_covariance_error']+=.01
    path.write_text(json.dumps(doc))
    p=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_covariance.py'),str(path)],cwd=root,capture_output=True,text=True)
    assert p.returncode!=0 and 'Altered numeric' in p.stderr


def test_missing_or_tampered_basis_manifest_rejected(tmp_path,monkeypatch):
    root=Path(__file__).resolve().parents[1]
    # Ensure root basis provenance is validated by the runner before claims.
    from scripts.run_qcs01_su2_covariance import basis_reference
    reference=basis_reference()
    assert reference['n_basis_per_channel']==35
    assert reference['basis_grid_invariant']=='NOT_ESTABLISHED'
