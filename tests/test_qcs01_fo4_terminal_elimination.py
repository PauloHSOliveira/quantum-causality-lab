"""Proof-aligned exact FO terminal elimination, complex HS adjoint, safety gate."""
from itertools import product
import numpy as np
import pytest
from qclab.qcs01_fo4_terminal_elimination import (
    SCHEMA,SCOPE,CONVENTIONS_ID,ORDER_TYPES,FOLayout,
    _trace,_embed_identity,reduce_prefixes,full_causal_linear_map,
    full_causal_adjoint,equality_residuals,hs_pairing,verify_adjoint,
    explicit_memoryless_terminal,
)


def fixtures():
    return [FOLayout(n_slots=1,d_p=2,d_f=2),
            FOLayout(n_slots=2,d_p=2,d_f=2),
            FOLayout(n_slots=2,d_p=4,d_f=4),
            FOLayout(n_slots=3,d_p=1,d_f=1),
            FOLayout(n_slots=4,d_p=1,d_f=1)]


def duals_for(rng,layout,hermitian=False):
    values=[]
    for labels in layout.constraint_labels():
        shape=layout.shape_for(labels)
        a=rng.normal(size=shape)+1j*rng.normal(size=shape)
        if hermitian:a=(a+a.conj().T)/2
        values.append(a)
    return tuple(values)


def test_strict_scope_does_not_claim_qcs01_or_mix_or_qccc():
    assert SCHEMA=='QCL-S4-FO4-TERMINAL-ELIMINATION-1'
    assert 'NOT_QCS01_SDP' in SCOPE
    assert CONVENTIONS_ID=='QCL-MATH-001/v0.2.1'
    assert ORDER_TYPES==('AABB','ABAB','ABBA','BAAB','BABA','BBAA')


def test_symbolic_ct_sizes_and_small_actual_variable_reduction():
    i=FOLayout().symbolic_inventory()
    assert i['full_psd_block_dims']==[8,32,128,512,4096]
    assert i['terminal_only_psd_block_dims']==[4096]
    assert i['normalized_terminal_trace']==64
    assert i['full_real_hermitian_variables']==17056832
    assert i['terminal_only_real_hermitian_variables']==16777216
    assert i['exactly_eliminated_real_prefix_variables']==279616
    assert i['raw_equality_entries_unchanged']==1118480
    assert i['terminal_only_complex128_bytes']==268435456
    assert i['full_complex128_bytes']==272909312
    assert not i['largest_psd_dimension_reduced']
    assert 1.6<i['removed_percentage']<1.7


def test_preserved_ct_tensor_axes_and_labels():
    l=FOLayout()
    assert l.terminal_labels==('P','I1','O1','I2','O2','I3','O3','I4','O4','F')
    assert l.dimensions==(4,2,2,2,2,2,2,2,2,4)
    assert l.prefix_labels(1)==('P','I1')
    assert l.prefix_labels(3)==('P','I1','O1','I2','O2','I3')
    assert l.prefix_labels(4)==('P','I1','O1','I2','O2','I3','O3','I4')
    assert l.constraint_labels()[1]==('P','I1','O1')


@pytest.mark.parametrize('layout',fixtures())
def test_full_causal_terminal_witnesses_match_all_constraints(layout):
    w=explicit_memoryless_terminal(layout)
    result=equality_residuals(w,layout)
    assert result['valid_numeric']
    assert result['max_causal_frobenius_residual']<1e-12
    assert np.trace(w).real==pytest.approx(layout.d_p*layout.d_slot**layout.n_slots)
    assert result['max_hermiticity_frobenius_residual']<1e-12
    assert result['min_terminal_psd_eigenvalue']>-1e-12
    assert len(result['causal_frobenius_residuals'])==layout.n_slots+1


@pytest.mark.parametrize('layout',fixtures())
def test_extracted_prefixes_match_explicit_causal_chains(layout):
    pre=np.kron(np.eye(layout.d_p),np.diag([1,0]))
    j=np.outer([1,0,0,1],[1,0,0,1]).astype(complex)
    expected=[pre]
    for _ in range(1,layout.n_slots):expected.append(np.kron(expected[-1],j))
    got=reduce_prefixes(explicit_memoryless_terminal(layout),layout)
    for a,b in zip(got,expected):np.testing.assert_allclose(a,b,atol=1e-13)
    for a in got:assert np.linalg.eigvalsh(a).min()>-1e-12


@pytest.mark.parametrize('layout',fixtures())
def test_positive_but_noncausal_terminal_is_rejected(layout):
    w=explicit_memoryless_terminal(layout)
    corrupt=w.copy();corrupt[0,0]+=.15
    assert np.linalg.eigvalsh(corrupt).min()>-1e-11
    v=equality_residuals(corrupt,layout)
    assert not v['valid_numeric']
    assert v['max_causal_frobenius_residual']>1e-5


@pytest.mark.parametrize('layout',fixtures())
def test_complex_adjoint_identity_for_all_levels(layout):
    rng=np.random.default_rng(13000+layout.n_slots+layout.d_p)
    d=layout.terminal_dim
    w=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    duals=duals_for(rng,layout)
    report=verify_adjoint(w,duals,layout)
    assert report['absolute_error']<1e-9


def test_nonhermitian_complex_bilinearity_full_causal_linear_map():
    l=FOLayout(n_slots=2,d_p=2,d_f=2)
    rng=np.random.default_rng(9021)
    m=lambda:rng.normal(size=(l.terminal_dim,l.terminal_dim))+1j*rng.normal(size=(l.terminal_dim,l.terminal_dim))
    a,b=m(),m()
    x=.37+.21j;y=-.3+.17j
    lhs=full_causal_linear_map(x*a+y*b,l)
    aa=full_causal_linear_map(a,l);bb=full_causal_linear_map(b,l)
    for q,u,v in zip(lhs,aa,bb):np.testing.assert_allclose(q,x*u+y*v,atol=1e-11)


def test_complex_adjoint_linearity():
    l=FOLayout(n_slots=2,d_p=2,d_f=2)
    rng=np.random.default_rng(2500)
    aa=duals_for(rng,l);bb=duals_for(rng,l)
    x=.73+.44j;y=-.52+.19j
    target=full_causal_adjoint(tuple(x*a+y*b for a,b in zip(aa,bb)),l)
    answer=x*full_causal_adjoint(aa,l)+y*full_causal_adjoint(bb,l)
    np.testing.assert_allclose(target,answer,atol=1e-11)


def test_hermitian_constraint_adjoint_is_hermitian():
    l=FOLayout(n_slots=3,d_p=1,d_f=1)
    r=full_causal_adjoint(duals_for(np.random.default_rng(9),l,hermitian=True),l)
    np.testing.assert_allclose(r,r.conj().T,atol=1e-12)


def test_independent_basis_adjoint_identity():
    l=FOLayout(n_slots=2,d_p=1,d_f=1)
    rng=np.random.default_rng(2)
    duals=duals_for(rng,l)
    adj=full_causal_adjoint(duals,l)
    for r,c in ((0,0),(1,5),(l.terminal_dim-1,2)):
        e=np.zeros((l.terminal_dim,l.terminal_dim),complex);e[r,c]=1
        observed=hs_pairing(full_causal_linear_map(e,l),duals)
        assert abs(observed-np.vdot(e,adj))<1e-12


def test_trace_adjoint_elementary_with_permuted_noncontiguous_axes():
    l=FOLayout(n_slots=2,d_p=2,d_f=2)
    rng=np.random.default_rng(42)
    a=rng.normal(size=(l.terminal_dim,l.terminal_dim))+1j*rng.normal(size=(l.terminal_dim,l.terminal_dim))
    reduced=('P','I1','O2','F')
    y=rng.normal(size=l.shape_for(reduced))+1j*rng.normal(size=l.shape_for(reduced))
    tr=_trace(a,l.terminal_labels,('O1','I2'),l)
    embed=_embed_identity(y,reduced,l.terminal_labels,l)
    assert abs(np.vdot(tr,y)-np.vdot(a,embed))<1e-10


def test_four_slot_ct_dense_gate_blocks_before_matrix_validation():
    l=FOLayout()
    with pytest.raises(MemoryError,match='4096'):
        reduce_prefixes(np.zeros((1,1)),l)
    with pytest.raises(MemoryError,match='4096'):
        full_causal_adjoint((),l)
    with pytest.raises(MemoryError,match='4096'):
        explicit_memoryless_terminal(l)


def test_no_dense_gate_bypass_via_invalid_boolean_or_zero():
    l=FOLayout()
    with pytest.raises(ValueError):reduce_prefixes(np.zeros((1,1)),l,max_hilbert_dim=0)
    with pytest.raises(ValueError):reduce_prefixes(np.zeros((1,1)),l,max_hilbert_dim=True)


def test_invalid_layout_rejected():
    for kwargs in ({'n_slots':0},{'n_slots':5},{'n_slots':True},{'d_p':False},
                   {'d_f':0},{'d_slot':0}):
        with pytest.raises(ValueError):FOLayout(**kwargs)


def test_bad_input_and_dual_shapes_rejected():
    l=FOLayout(n_slots=1,d_p=2,d_f=2)
    with pytest.raises(ValueError):reduce_prefixes(np.eye(4),l)
    with pytest.raises(ValueError):full_causal_adjoint([np.eye(2)],l)
    with pytest.raises(ValueError):full_causal_adjoint([np.eye(2),np.eye(4)],l)
    bad=np.eye(l.terminal_dim,dtype=complex);bad[0,0]=np.inf
    with pytest.raises(ValueError):full_causal_linear_map(bad,l)


def test_existing_capacity_integration():
    try:
        from qclab.fo_capacity import fo_capacity_inventory
    except ImportError:
        pytest.skip('fo_capacity not mounted in isolated patch; executed on full GitHub checkout')
    full=fo_capacity_inventory(4,n_test_pairs=1225)
    reduced=FOLayout().symbolic_inventory()
    assert full['n_real_scalar_variables']==reduced['full_real_hermitian_variables']
    assert full['psd_block_shapes']==[[d,d] for d in reduced['full_psd_block_dims']]
    assert full['n_causal_equalities_raw']==reduced['raw_equality_entries_unchanged']


def test_existing_structured_circuit_compatibility():
    from qclab.qcs01_fo4_structured_link import control_bypass_circuit
    c=control_bypass_circuit()
    assert c.pre.shape==(16,16)
    assert FOLayout().terminal_dim==4096
    # Circuit-only fixture cannot justify removal of terminal PSD cone.
    assert FOLayout().symbolic_inventory()['terminal_only_psd_block_dims']==[4096]


def test_nonqubit_slot_one_slot_generic_dim_and_hs_adjoint():
    l=FOLayout(n_slots=1,d_p=2,d_slot=3,d_f=2)
    rng=np.random.default_rng(178)
    w=rng.normal(size=(l.terminal_dim,l.terminal_dim))+1j*rng.normal(size=(l.terminal_dim,l.terminal_dim))
    duals=duals_for(rng,l)
    assert verify_adjoint(w,duals,l)['absolute_error']<1e-10
    with pytest.raises(ValueError, match='qubit'):
        explicit_memoryless_terminal(l)


def test_subprocess_runner_and_verifier_round_trip(tmp_path):
    import subprocess,sys,json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    report=tmp_path/'report.json'
    result=subprocess.run([sys.executable,str(root/'scripts/run_qcs01_fo4_terminal_elimination.py'),
                           '--output',str(report)],cwd=root,capture_output=True,text=True,check=True)
    doc=json.loads(report.read_text())
    assert doc['solver_executed'] is False
    assert doc['largest_ct_terminal_dense_allocated'] is False
    assert doc['terminal_only_capacity_per_order']['normalized_terminal_trace']==64
    outcome=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_terminal_elimination.py'),
                            str(report)],cwd=root,capture_output=True,text=True,check=True)
    assert json.loads(outcome.stdout)['valid_symbolic_equivalence_audit'] is True
    assert json.loads(outcome.stdout)['verifier_solver_calls']==0


def test_verifier_detects_tampered_evidence_and_fake_qcs01(tmp_path):
    import subprocess,sys,json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    report=tmp_path/'report.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_fo4_terminal_elimination.py'),
                    '--output',str(report)],cwd=root,capture_output=True,check=True)
    initial=json.loads(report.read_text())
    scenarios=(('qcs01_status','SOLVED','Unsupported QCS-01 conclusion'),
               ('solver_executed',True,'Unsupported solver/canonicalization claim'),
               ('basis_samples_evaluated',1225,'Unsupported dense operator'))
    for key,value,expected in scenarios:
        altered=json.loads(json.dumps(initial))
        altered[key]=value;report.write_text(json.dumps(altered))
        proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_terminal_elimination.py'),
                             str(report)],cwd=root,capture_output=True,text=True)
        assert proc.returncode!=0 and expected in proc.stderr


def test_verifier_rejects_source_hash_tamper_and_numeric_forgery(tmp_path):
    import subprocess,sys,json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    report=tmp_path/'report.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_fo4_terminal_elimination.py'),
                    '--output',str(report)],cwd=root,capture_output=True,check=True)
    initial=json.loads(report.read_text())
    tampered=json.loads(json.dumps(initial))
    tampered['source_sha256']['src/qclab/qcs01_fo4_terminal_elimination.py']='0'*64
    report.write_text(json.dumps(tampered))
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_terminal_elimination.py'),
                         str(report)],cwd=root,capture_output=True,text=True)
    assert proc.returncode!=0 and 'SHA256 source mismatch' in proc.stderr
    tampered=json.loads(json.dumps(initial))
    tampered['numeric_probes'][0]['complex_hs_adjoint']['absolute_error']+=1e-3
    report.write_text(json.dumps(tampered))
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_terminal_elimination.py'),
                         str(report)],cwd=root,capture_output=True,text=True)
    assert proc.returncode!=0 and 'Altered numerical probe' in proc.stderr


def test_runner_invalid_budget_and_gate_values():
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    spec=spec_from_file_location('elimrun',root/'scripts/run_qcs01_fo4_terminal_elimination.py')
    module=module_from_spec(spec);spec.loader.exec_module(module)
    with pytest.raises(ValueError):module.run(max_hilbert_dim=1024)
    with pytest.raises(ValueError):module.run(max_hilbert_dim=0)
    with pytest.raises(ValueError):module.run(ram_budget_gib=0)
