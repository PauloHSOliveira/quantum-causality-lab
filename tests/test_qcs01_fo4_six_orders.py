import numpy as np
import pytest
from qclab.qcs01_su2_covariance import su2
from qclab.qcs01_su2_fo4_objective import control_phase_witness
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks
from qclab.qcs01_fo4_six_orders import six_order_problem_specification, probe_single_pair_all_orders


def test_inventory_all_six_order_union_not_single_combo():
    s=six_order_problem_specification(eta=.1,lam=.2)
    assert [p['order'] for p in s['per_order']]==['AABB','ABAB','ABBA','BAAB','BABA','BBAA']
    assert all(p['grid_equalities_instantiated']==0 and p['feasibility']=='UNKNOWN' for p in s['per_order'])
    assert s['terminal_psd_dims']==[168,360,300,140,36,4]
    assert s['terminal_real_hermitian_variables_per_order']==268736
    assert s['raw_complex_grid_equalities_per_order']==313600
    assert s['sdp_constructed'] is False
    assert s['class_MIX'].startswith('SEPARATE_')

@pytest.mark.parametrize('params',[{'eta':1,'lam':.2},{'eta':.2,'lam':1},
                                  {'eta':-1,'lam':.2},{'eta':.2},{'lam':.2}])
def test_rank_gate_fails_closed(params):
    with pytest.raises(ValueError):six_order_problem_specification(**params)


def test_one_candidate_diagnostic_not_feasibility():
    a=su2([.2,.1,.4,.8]);b=su2([.7,.3,.1,-.6])
    blocks={2*j:x for j,x in coherent_control_bypass_blocks(4).items()}
    r=probe_single_pair_all_orders(blocks,a,b,.1,.2)
    assert r['qcs01_status']=='UNKNOWN' and r['solver_executed'] is False
    assert len(r['per_order'])==6
    assert all(v['sample_pairs_checked']==1 and v['fo_feasibility']=='UNKNOWN' for v in r['per_order'])
    assert r['causal_max_residual']<1e-10
