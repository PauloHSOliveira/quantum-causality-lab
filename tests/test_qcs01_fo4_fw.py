"""S4.23 regression: scaled adjoint, FW descent, numerical provenance."""
from pathlib import Path
import sys
import numpy as np
import pytest
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_fo4_fw import (
    build_cached, evaluate, fw_step, run, audit, trace_slice_audit, _pairing,
)
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks,reduced_pairing
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from run_qcs01_fo4_fw import save_result
from verify_qcs01_fo4_fw import verify

@pytest.fixture(scope='module')
def system():
    return make_system(ROOT,order='ABAB',eta=.5,lam=.5)

@pytest.fixture(scope='module')
def cached(system):
    return build_cached(system,pair_count=2,balance_stages=True)

def test_cache_budget_and_selection(system,cached):
    assert len(cached.pairs)==2
    assert cached.kernel_bytes==2*268736*16
    with pytest.raises(MemoryError):build_cached(system,pair_count=2,cache_limit_mib=1)
    with pytest.raises(ValueError):build_cached(system,pair_count=0)
    with pytest.raises(ValueError):build_cached(system,switch_weight=0)

def test_scaled_adjoint(cached):
    x=coherent_control_bypass_blocks(4)
    r=cached.residual(x)
    assert _pairing(r,cached.forward(x))==pytest.approx(reduced_pairing(cached.adjoint(r),x).real,abs=1e-9)

def test_line_search_and_trace_slice(cached):
    x=coherent_control_bypass_blocks(4)
    m,atom,r=evaluate(cached,x)
    z,_,alpha=fw_step(cached,x,m,atom,r)
    n,_,_=evaluate(cached,z)
    assert 0<=alpha<=1
    assert n['weighted_residual_norm']<=m['weighted_residual_norm']+1e-10
    assert trace_slice_audit(atom)['valid_numeric']
    assert trace_slice_audit(z)['valid_numeric']
    assert m['fw_gap']>=-1e-8
    assert m['signed_numeric_lower_bound']<=m['weighted_residual_norm']+1e-8

def test_partial_audit_does_not_claim_universal(cached):
    r=audit(cached,coherent_control_bypass_blocks(4))
    assert r['causal']['valid_numeric']
    assert r['pairs_checked']==2
    assert not r['numeric_candidate_matches_all_orbits']

def test_search_monotonic_and_roundtrip(cached,tmp_path):
    result=run(cached,iterations=3,max_seconds=120,log_every=1)
    norms=[r['weighted_residual_norm'] for r in result['history']]
    assert all(b<=a+1e-10 for a,b in zip(norms,norms[1:]))
    assert result['best_dual']['signed_numeric_lower_bound']>=result['initial']['signed_numeric_lower_bound']-1e-10
    config={'pair_count':2,'switch_weight':1.,'causal_weight':1.,'balance_stages':True,
            'cache_limit_mib':384,'iterations':3,'max_seconds':120.,'log_every':1}
    path=tmp_path/'report.json'
    report=save_result(path,cached,result,config)
    checked=verify(path)
    assert checked['numerical_witness_verified']
    assert checked['signed_numeric_lower_bound']==pytest.approx(report['best_dual']['signed_numeric_lower_bound'],abs=1e-8)
    assert checked['qcs01_status']=='UNKNOWN'
    with (tmp_path/report['witness_file']).open('ab') as f:f.write(b'tamper')
    with pytest.raises(ValueError,match='modified'):verify(path)

def test_search_rejects_invalid_limits(cached):
    with pytest.raises(ValueError):run(cached,iterations=0)
    with pytest.raises(ValueError):run(cached,max_seconds=float('nan'))
