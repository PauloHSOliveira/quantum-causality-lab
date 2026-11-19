"""QCS-01 four-slot six FO type orders: safe symbolic dimensions and physical labels."""
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
import pytest
from qclab.qcs01_fo4_preflight import (
    SCHEMA,SCOPE,CONVENTIONS_ID,ORDER_TYPES,ORDERS,
    physical_slots,symbolic_capacity,strict_gate,validated_basis_manifest,
    build_preflight,kron_slot_chois,bind_repeated_chois)


@pytest.fixture
def manifest(tmp_path):
    src=Path(__file__).resolve().parents[1]/'evidence/basis-35-manifest.json'
    doc=json.loads(src.read_text())
    path=tmp_path/'basis.json'
    path.write_text(json.dumps(doc))
    return path


def test_all_six_distinct_type_orders():
    assert ORDERS==ORDER_TYPES==('AABB','ABAB','ABBA','BAAB','BABA','BBAA')
    assert len(ORDERS)==len(set(ORDERS))==6


@pytest.mark.parametrize('order',ORDER_TYPES)
def test_four_physical_slot_labels_unique_and_type_bound(order):
    rows=physical_slots(order)
    assert tuple(row['physical_label'] for row in rows if row['type']=='A')==('A1','A2')
    assert tuple(row['physical_label'] for row in rows if row['type']=='B')==('B1','B2')
    assert tuple(row['input_axis'] for row in rows)==('I1','I2','I3','I4')
    assert tuple(row['output_axis'] for row in rows)==('O1','O2','O3','O4')
    assert tuple(row['box_choi_binding'] for row in rows)==tuple(order)


def test_reject_invalid_orders():
    for order in ('ABABAB','AAAA','ABBB','ABBAA','', 'aabb', 'A1B1A2B2'):
        with pytest.raises(ValueError):physical_slots(order)


def test_symbolic_dimensions_and_raw_equalities_match_frozen_baseline():
    inv=symbolic_capacity()
    assert inv['hilbert_axes']==['P','I1','O1','I2','O2','I3','O3','I4','O4','F']
    assert inv['hilbert_dimensions']==[4,2,2,2,2,2,2,2,2,4]
    assert inv['psd_block_shapes']==[[8,8],[32,32],[128,128],[512,512],[4096,4096]]
    assert inv['n_psd_blocks']==5
    assert inv['n_real_scalar_variables']==17056832
    assert inv['causal_equality_counts_raw']==[16,256,4096,65536,1048576]
    assert inv['n_causal_equalities_raw']==1118480
    assert inv['n_test_equalities_raw']==1225*256
    assert inv['n_equalities_raw']==1432080
    assert inv['dense_psd_complex128_bytes']==272909312
    assert inv['estimated_canonicalization_ram'] is None
    assert not inv['canonicalization_observed'] and not inv['solver_observed']


def test_existing_fo_capacity_matches_new_independent_counts():
    # Runs as an integration test in the real QCL repository; works offline
    # if prior Sprint 4 foundational modules are installed.
    try:
        from qclab.fo_capacity import fo_capacity_inventory
    except ImportError:
        pytest.skip('Older fo_capacity dependency not present in isolated patch')
    baseline=fo_capacity_inventory(4,n_test_pairs=1225)
    new=symbolic_capacity()
    assert baseline['psd_block_shapes']==new['psd_block_shapes']
    assert baseline['n_real_scalar_variables']==new['n_real_scalar_variables']
    assert baseline['n_causal_equalities_raw']==new['n_causal_equalities_raw']
    assert baseline['n_test_equalities_raw']==new['n_test_equalities_raw']
    assert baseline['dense_complex128_storage_bytes']==new['dense_psd_complex128_bytes']


def test_budget_gate_fails_closed_even_with_large_budget():
    r=symbolic_capacity()
    g=strict_gate(r,ram_budget_bytes=64*1024**3,max_real_variables=100_000_000)
    assert not g['allowed'] and g['decision']=='BLOCKED'
    assert 'CANONICALIZATION_RAM_UNMEASURED' in g['reasons']
    assert 'SOLVER_RAM_UNMEASURED' in g['reasons']


def test_eight_gib_gate_blocks_variables_and_unmeasured_memory():
    g=strict_gate(symbolic_capacity())
    assert not g['allowed']
    assert 'REAL_VARIABLE_CAP_EXCEEDED' in g['reasons']
    assert 'SOLVER_RAM_UNMEASURED' in g['reasons']


def test_invalid_budget_rejected():
    with pytest.raises(ValueError):strict_gate(symbolic_capacity(),ram_budget_bytes=0)
    with pytest.raises(ValueError):strict_gate(symbolic_capacity(),max_real_variables=False)


def test_negative_and_bool_dim_inputs_rejected():
    for kw in ({'n_test_pairs':-1},{'n_test_pairs':True},{'d_p':0},{'d_f':-1},{'d_slot':True}):
        with pytest.raises(ValueError):symbolic_capacity(**kw)


def test_basis_manifest_selection_frozen(manifest):
    r=validated_basis_manifest(manifest)
    assert r['test_pairs']==1225 and r['basis_cardinality_per_box']==35
    assert len(r['selection_indices'])==35
    assert r['scope']=='EXACT_EQUALITY_BASIS_ONLY_NOT_APPROXIMATE_DIAMOND_CERTIFICATE'


def test_reject_basis_tamper_duplicates(manifest):
    doc=json.loads(manifest.read_text());doc['rotation_indices_zero_based_ordered'][1]=doc['rotation_indices_zero_based_ordered'][0]
    manifest.write_text(json.dumps(doc))
    with pytest.raises(ValueError,match='differs'):validated_basis_manifest(manifest)


def test_reject_basis_tamper_hash(manifest):
    doc=json.loads(manifest.read_text());doc['selection_sha256']='fake';manifest.write_text(json.dumps(doc))
    with pytest.raises(ValueError,match='differs'):validated_basis_manifest(manifest)


def test_six_orders_same_capacity_but_physically_distinct(manifest):
    r=build_preflight(manifest)
    assert r['schema_version']==SCHEMA and r['scope']==SCOPE
    assert r['conventions_id']==CONVENTIONS_ID
    assert [p['type_order'] for p in r['orders']]==list(ORDER_TYPES)
    assert len({tuple(s['physical_label'] for s in p['physical_slots']) for p in r['orders']})==6
    assert all(p['gate']['decision']=='BLOCKED' for p in r['orders'])
    assert r['fo_class']=='UNION_OF_SIX_FIXED_ORDER_COMB_SETS'
    assert r['qcs01_status']=='UNKNOWN'
    assert r['mix_feasibility']=='UNKNOWN' and r['qc_cc_feasibility']=='UNKNOWN'


def test_multilinear_in_each_independent_slot_and_complex_coefficients():
    rng=np.random.default_rng(48)
    x=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    y=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    fixed=[np.eye(4),np.diag([1,2,3,4]),np.ones((4,4)),np.eye(4)*2]
    a,b=.3+.7j,-.4+.2j
    for k in range(4):
        left=list(fixed);left[k]=a*x+b*y
        x_part=list(fixed);x_part[k]=x
        y_part=list(fixed);y_part[k]=y
        np.testing.assert_allclose(kron_slot_chois(left),
            a*kron_slot_chois(x_part)+b*kron_slot_chois(y_part),atol=1e-12)


def test_repeated_boxes_are_identified_only_at_insertion():
    x=np.diag([1,2,3,4])
    y=np.diag([4,3,2,1])
    for order in ORDER_TYPES:
        selected=bind_repeated_chois(order,x,y)
        assert len(selected)==4
        for item,kind in zip(selected,order):
            assert item is (x if kind=='A' else y)
        assert kron_slot_chois(selected).shape==(256,256)


def test_repeated_channel_binding_is_not_linear_in_box_A():
    a=np.eye(4)
    b=np.diag([1,2,3,4])
    other=np.diag([1,2,2,2])
    whole=kron_slot_chois(bind_repeated_chois('ABAB',a+b,other))
    separately=(kron_slot_chois(bind_repeated_chois('ABAB',a,other))+
                kron_slot_chois(bind_repeated_chois('ABAB',b,other)))
    assert np.linalg.norm(whole-separately)>1.


def test_reject_invalid_choi_shapes_and_nonfinite():
    with pytest.raises(ValueError):kron_slot_chois([np.eye(2)]*4)
    with pytest.raises(ValueError):kron_slot_chois([np.eye(4)]*3)
    bad=np.eye(4,dtype=complex);bad[0,0]=np.nan
    with pytest.raises(ValueError):kron_slot_chois([bad]+[np.eye(4)]*3)


def test_solver_free_verifier_roundtrip_and_tamper_detection(manifest,tmp_path):
    """End-to-end verifier, hashes and fail-closed negative cases."""
    import importlib.util
    import hashlib
    project=Path(__file__).resolve().parents[1]
    verifier=project/'scripts/verify_qcs01_fo4_preflight.py'
    spec=importlib.util.spec_from_file_location('qcs01_fo4_verifier',verifier)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    report=build_preflight(project/'evidence/basis-35-manifest.json')
    report['source_sha256']={name:hashlib.sha256((project/name).read_bytes()).hexdigest()
                             for name in module.SOURCES}
    path=tmp_path/'report.json'
    def save(r):path.write_text(json.dumps(r,sort_keys=True,indent=2))
    save(report)
    checked=module.verify(path)
    assert checked['valid_symbolic_preflight'] is True
    assert checked['solver_calls']==0
    tamper=json.loads(path.read_text())
    tamper['orders'][0]['gate']['decision']='ALLOW'
    save(tamper)
    with pytest.raises(ValueError):module.verify(path)
    tamper=json.loads(json.dumps(report))
    tamper['source_sha256'][module.SOURCES[0]]='0'*64
    save(tamper)
    with pytest.raises(ValueError,match='SHA-256'):module.verify(path)
    tamper=json.loads(json.dumps(report))
    tamper['solver_executed']=True
    save(tamper)
    with pytest.raises(ValueError,match='solver execution'):module.verify(path)


def test_manifest_changed_indices_rejected_even_with_unmodified_metadata(manifest):
    doc=json.loads(manifest.read_text())
    doc['rotation_indices_zero_based_ordered'][0]=2
    doc['rotation_indices_zero_based_ordered']=sorted(doc['rotation_indices_zero_based_ordered'])
    manifest.write_text(json.dumps(doc))
    with pytest.raises(ValueError,match='differs'):validated_basis_manifest(manifest)
