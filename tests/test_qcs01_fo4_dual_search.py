"""S4.22: trace-slice sign, physical lower bound, search and report guards."""
from pathlib import Path
import json
import sys
import numpy as np
import pytest
from qclab.qcs01_fo4_dual_search import (
    spectral_floor,zero_duals,evaluate_dual,search,multiplier_norm,
)
from qclab.qcs01_fo4_orbit_system import make_system,cut_coefficients,make_cuts
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks,reduced_pairing
from qclab.qcs01_su2_fo4_causal import causal_map,causal_rhs,hs

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from run_qcs01_fo4_dual_search import save_result
from verify_qcs01_fo4_dual_search import verify

@pytest.fixture(scope='module')
def system():
    return make_system(ROOT,order='ABAB',eta=.5,lam=.5)

def test_weighted_trace_minimum():
    h={0:np.diag([2.,3.]),1:np.diag([-6.,9.])}
    floor,per,x=spectral_floor(h,trace=64.)
    assert floor==pytest.approx(-2.)
    assert per[0]==pytest.approx(2.)
    assert sum((2*j+1)*np.trace(b).real for j,b in x.items())==pytest.approx(64.)
    assert reduced_pairing(h,x).real==pytest.approx(-128.)
    assert all(np.linalg.eigvalsh(b).min()>=-1e-12 for b in x.values())

def test_spectral_floor_rejects_nonhermitian_and_nonfinite():
    with pytest.raises(ValueError):spectral_floor({0:np.array([[1,2],[0,1]])})
    with pytest.raises(ValueError):spectral_floor({0:np.array([[np.inf]])})

def test_real_fo_candidate_satisfies_dual_lower_bound(system):
    p,y=make_cuts(system,1)[0]
    coeff=[cut_coefficients(system,p,y)]
    d=zero_duals()
    d[0][1][:]=np.diag([.02,-.04])
    w=np.array([.2])
    m,_=evaluate_dual(coeff,d,w)
    x=coherent_control_bypass_blocks(4)
    a=causal_map({2*j:b for j,b in x.items()},n_slots=4)
    rhs=causal_rhs(n_slots=4)
    lhs=sum(hs(v,{j:z-b[j] for j,z in stage.items()}).real for v,stage,b in zip(d,a,rhs))
    lhs+=w[0]*(reduced_pairing(coeff[0][0],x).real-coeff[0][1])
    assert lhs>=m['numeric_margin']-1e-10
    assert m['rigorous_lower_bound'] is False

def test_artificial_contradictory_cut_sign():
    # Artificial coefficient fixture only: equality 0=-1 is impossible.
    h={j:np.zeros_like(b) for j,b in coherent_control_bypass_blocks(4).items()}
    m,_=evaluate_dual([(h,-1.)],zero_duals(),np.array([1.]))
    assert m['numeric_margin']==pytest.approx(1.)
    assert m['numeric_separation_candidate'] is True
    assert m['rigorous_lower_bound'] is False

def test_zero_multiplier_and_nonfinite_guard(system):
    p,y=make_cuts(system,1)[0]
    coeff=[cut_coefficients(system,p,y)]
    m,_=evaluate_dual(coeff,zero_duals(),np.zeros(1))
    assert m['numeric_margin']==pytest.approx(0.)
    assert not m['numeric_separation_candidate']
    with pytest.raises(ValueError):evaluate_dual(coeff,zero_duals(),np.array([np.nan]))

def test_invalid_search_limits(system):
    for kw in ({'rounds':0},{'iterations':0},{'rounds':3,'scan_pairs':2},{'max_seconds':float('inf')}):
        with pytest.raises(ValueError):search(system,**kw)

def test_bounded_search_and_independent_witness_roundtrip(system,tmp_path):
    config={'rounds':1,'iterations':2,'scan_pairs':2,'max_seconds':120.}
    r=search(system,**config)
    assert len(r['cuts'])==1
    assert r['metrics']['numeric_margin']>=-1e-12
    assert multiplier_norm(r['causal_duals'],r['weights'])<=1.+1e-10
    assert r['history'][0]['iterations_completed']<=2
    path=tmp_path/'result.json'
    report=save_result(path,system,r,config)
    checked=verify(path)
    assert checked['numerical_witness_verified']
    assert checked['numeric_margin']==pytest.approx(report['metrics']['numeric_margin'],abs=1e-8)
    assert checked['rigorous_certificate'] is False
    # Altered scientific status is rejected.
    report['qcs01_status']='SOLVED'
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError,match='contract'):verify(path)

def test_witness_tamper_rejected(system,tmp_path):
    config={'rounds':1,'iterations':1,'scan_pairs':1,'max_seconds':120.}
    result=search(system,**config)
    path=tmp_path/'report.json'
    report=save_result(path,system,result,config)
    witness=tmp_path/report['witness_file']
    with witness.open('ab') as f:f.write(b'altered')
    with pytest.raises(ValueError,match='modified'):verify(path)
