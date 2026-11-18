"""FO process normalization, baseline mathematics, and capacity tests."""
import numpy as np
import pytest
from qclab.channels import (choi_from_kraus,unitary,depolarizing,
                            apply_choi,sequential_chois,X,H,Z,I2,is_cptp)
from qclab.baseline_compat import (compare_baseline_math,
                    documented_matlab_link_formula,source_line_vectorization)
from qclab.fo_comb import (fo_type_orders,slot_labels,memoryless_comb,
                           apply_comb_to_slots,verify_memoryless_causal_chain,
                           causal_hilbert_factors)
from qclab.fo_capacity import fo_capacity_inventory,capacity_gate


def test_baseline_state_to_channel_complex_nondiagonal_and_dimension_variants():
    rng=np.random.default_rng(51)
    for di,do in [(2,2),(3,3),(2,3)]:
        for _ in range(8):
            m=rng.normal(size=(di,di))+1j*rng.normal(size=(di,di))
            rho=m@m.conj().T;rho=rho/np.trace(rho)
            k=rng.normal(size=(do,di))+1j*rng.normal(size=(do,di))
            j=choi_from_kraus([k])
            out=compare_baseline_math(rho,j)
            assert out['formula_max_abs_error']<1e-12
            assert out['vectorization_max_abs_error']<1e-12
            assert out['matlab_executed'] is False
            np.testing.assert_allclose(apply_choi(j,rho),k@rho@k.conj().T,atol=1e-12)


def test_baseline_nonhermitian_rejected_in_vector_formula():
    j=unitary(I2)
    with pytest.raises(ValueError):
        source_line_vectorization(np.array([[1,1j],[0,1]]),j)


def test_six_order_types_and_strict_physical_labels():
    orders=fo_type_orders()
    assert len(orders)==6
    assert len(set(orders))==6
    for order in orders:
        assert set(slot_labels(order))=={'A1','A2','B1','B2'}
    with pytest.raises(ValueError):slot_labels(('A','A','A','B'))


def test_memoryless_fo_one_slot_causal_trace_and_link():
    pre=unitary(H).relabel('P','I1')
    post=unitary(Z).relabel('O1','F')
    slot=unitary(X)
    report=verify_memoryless_causal_chain(pre,(),post)
    assert report['valid'] and report['witness_dim']==16
    w=memoryless_comb(pre,(),post)
    out=apply_comb_to_slots(w,(slot,))
    expected=sequential_chois([pre,slot,post])
    np.testing.assert_allclose(out.data,expected.data,atol=1e-11)


def test_memoryless_fo_two_slots_causal_trace_and_link():
    pre=unitary(H).relabel('P','I1')
    mid=unitary(Z).relabel('O1','I2')
    post=unitary(I2).relabel('O2','F')
    for slot1,slot2 in [(unitary(X),unitary(H)),(depolarizing(),unitary(Z)),
                         (unitary(Z),depolarizing())]:
        report=verify_memoryless_causal_chain(pre,(mid,),post)
        assert report['valid'] and report['witness_dim']==64
        w=memoryless_comb(pre,(mid,),post)
        out=apply_comb_to_slots(w,(slot1,slot2))
        expected=sequential_chois([pre,slot1,mid,slot2,post])
        np.testing.assert_allclose(out.data,expected.data,atol=1e-10)
        assert is_cptp(out)


def test_invalid_causal_processing_rejected():
    pre=unitary(H)
    mid=unitary(Z)
    bad=choi_from_kraus([np.zeros((2,2))])
    with pytest.raises(ValueError):memoryless_comb(pre,(mid,),bad)
    with pytest.raises(MemoryError):memoryless_comb(pre,(mid,mid,mid),unitary(I2))


def test_fo_four_slot_real_counts_and_fail_closed():
    r=fo_capacity_inventory(4,n_test_pairs=1225)
    assert r['n_psd_blocks']==5
    assert r['psd_block_shapes']==[[8,8],[32,32],[128,128],[512,512],[4096,4096]]
    assert r['n_real_scalar_variables']==17056832
    assert r['n_causal_equalities_raw']==1118480
    assert r['n_test_equalities_raw']==1225*256
    assert r['n_equalities']==1118480+1225*256
    assert r['estimated_canonicalization_ram'] is None
    result=capacity_gate(r,ram_budget_bytes=8*1024**3)
    assert not result['allowed']
    assert 'REAL_VARIABLE_CAP_EXCEEDED' in result['reasons']
    assert any('UNMEASURED' in reason for reason in result['reasons'])
    assert [e['label'] for e in r['hilbert_factors']] == ['P','I1','O1','I2','O2','I3','O3','I4','O4','F']


def test_fo_toy_counts_and_memory_requirement():
    r=fo_capacity_inventory(1,d_p=2,d_f=2,n_test_pairs=1)
    assert r['psd_block_shapes']==[[4,4],[16,16]]
    assert r['n_real_scalar_variables']==4**2+16**2
    assert r['n_equalities']==4+8**2+4**2
    assert not capacity_gate(r,ram_budget_bytes=1024**3)['allowed']
    # Deliberate override only permits storage-only tests: never described as a solver run.
    assert capacity_gate(r,ram_budget_bytes=1024**3,require_validated_solver_estimate=False)['allowed']


def test_capacity_gate_rejects_nonsensical_inputs():
    r=fo_capacity_inventory(2,d_p=2,d_f=2)
    with pytest.raises(ValueError):capacity_gate(r,ram_budget_bytes=0)
    with pytest.raises(ValueError):fo_capacity_inventory(5)
    with pytest.raises(ValueError):fo_capacity_inventory(2,n_test_pairs=-1)


def test_su2_icosahedral_lifts_reproduce_rotations():
    from qclab.fo_problem import canonical_icosahedral_unitaries
    from qclab.exact import rotations_icosahedron
    from qclab.representations import pauli_transfer_matrix
    lifts=canonical_icosahedral_unitaries()
    assert len(lifts)==60
    for i in [0,1,7,15,59]:
        R=rotations_icosahedron()[i]
        expected=np.array([[float(x.a)+float(x.b)*np.sqrt(5) for x in row] for row in R])
        got=pauli_transfer_matrix(unitary(lifts[i]))[1:,1:]
        np.testing.assert_allclose(got,expected,atol=1e-12)


def test_true_switch_target_and_fo_abab_candidate_qubit_control_preserved_in_scope():
    from qclab.fo_problem import four_slot_switch_samples
    samples=four_slot_switch_samples([0,1],[1,2])
    assert len(samples)==4
    assert all(np.isclose(s['target_trace_real'],4) and np.isclose(s['candidate_trace_real'],4) for s in samples)
    assert all(s['frobenius_gap_diagnostic']>0.01 for s in samples)
    assert all(s['half_diamond_error'] is None and not s['error_certified'] for s in samples)


def test_full_four_slot_causal_normalization_with_qubit_slots_and_scalar_externals():
    # Full 4-slot trace recursion with physical qubit slots, P=F=1;
    # intentionally NOT the control-target interface used in QCS-01.
    pre=choi_from_kraus([np.array([[1],[0]],dtype=complex)],'P','I1')
    bridges=tuple(unitary(U) for U in [H,Z,X])
    post=choi_from_kraus([np.array([[1,0]],dtype=complex),
                          np.array([[0,1]],dtype=complex)],'O4','F')
    checks=verify_memoryless_causal_chain(pre,bridges,post)
    assert checks['n_slots']==4 and checks['witness_dim']==256
    assert len(checks['errors'])==5 and max(checks['errors'])<1e-11
    w=memoryless_comb(pre,bridges,post)
    out=apply_comb_to_slots(w,(unitary(X),unitary(Z),unitary(H),unitary(I2)))
    assert out.data.shape==(1,1)
    np.testing.assert_allclose(out.data,[[1]],atol=1e-10)


def test_4slot_ct_dense_comb_allocation_refused():
    from qclab.fo_problem import control_discard_pre,control_zero_post
    with pytest.raises(MemoryError):
        memoryless_comb(control_discard_pre(),tuple(unitary(I2) for _ in range(3)),control_zero_post())


def test_audit_verifier_rejects_tampering(tmp_path):
    import json
    from pathlib import Path
    import importlib.util
    root=Path(__file__).resolve().parents[1]
    source=root/'scripts/verify_sprint4_audit.py'
    spec=importlib.util.spec_from_file_location('sprint4verifier',source)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    original=json.loads((root/'evidence/sprint4-pilot-audit.json').read_text())
    assert module.verify(original)['verified']
    altered=json.loads(json.dumps(original))
    altered['fo_four_slot_abab']['capacity']['n_psd_blocks']=4
    with pytest.raises(AssertionError):module.verify(altered)
    altered=json.loads(json.dumps(original))
    altered['solver']['status']='OPTIMAL'
    with pytest.raises(AssertionError):module.verify(altered)
    altered=json.loads(json.dumps(original))
    altered['fo_four_slot_abab']['test_pairs'][0]['half_diamond_error']=0.123
    with pytest.raises(AssertionError):module.verify(altered)


def test_independent_fo_primal_checker_accepts_valid_and_rejects_corruption():
    from qclab.fo_validation import validate_fo_primal_witness
    from qclab.tensors import LabeledOperator
    pre=unitary(I2).relabel('P','I1')
    bridge=unitary(H).relabel('O1','I2')
    post=unitary(Z).relabel('O2','F')
    w1=LabeledOperator(pre.data,('P','I1'),(2,2))
    w2=LabeledOperator(np.kron(pre.data,bridge.data),('P','I1','O1','I2'),(2,2,2,2))
    terminal=memoryless_comb(pre,(bridge,),post)
    result=validate_fo_primal_witness((w1,w2),terminal)
    assert result['valid_numeric'] and not result['certified_exact_psd']
    assert len(result['psd_blocks'])==3
    corrupted=LabeledOperator(w2.data*1.001,w2.labels,w2.dimensions)
    other=validate_fo_primal_witness((w1,corrupted),terminal)
    assert not other['valid_numeric'] and other['max_causal_residual']>0
    bad=w2.data.copy()
    bad[0,1]+=2.0
    corrupted_nh=validate_fo_primal_witness((w1,LabeledOperator(bad,w2.labels,w2.dimensions)),terminal)
    assert not corrupted_nh['valid_numeric'] and corrupted_nh['max_hermiticity_residual']>1


def test_independent_fo_primal_checker_detects_nonnormalized_psd_terminal():
    from qclab.fo_validation import validate_fo_primal_witness
    from qclab.tensors import LabeledOperator
    pre=unitary(I2).relabel('P','I1')
    post=unitary(H).relabel('O1','F')
    w1=LabeledOperator(pre.data,('P','I1'),(2,2))
    terminal=memoryless_comb(pre,(),post)
    scaled=LabeledOperator(terminal.data*2,terminal.labels,terminal.dimensions)
    out=validate_fo_primal_witness((w1,),scaled)
    assert not out['valid_numeric']
