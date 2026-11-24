"""S4.24 regression: AL gradient, line search, penalty updates, provenance."""
from pathlib import Path
import json
import sys
import numpy as np
import pytest
from qclab.qcs01_fo4_orbit_system import make_system
from qclab.qcs01_fo4_fw import build_cached,trace_slice_audit,_pairing,run as fw_run
from qclab.qcs01_fo4_dual_search import zero_duals
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks,reduced_pairing
from qclab.qcs01_fo4_augmented import (
    objective,direction,inner_evaluate,inner_step,run,residual_metrics,dual_metrics,_causal_add,
)
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from run_qcs01_fo4_augmented import save_result,load_warm_start
from verify_qcs01_fo4_augmented import verify
from run_qcs01_fo4_fw import save_result as save_fw

@pytest.fixture(scope='module')
def system():
    return make_system(ROOT,order='ABAB',eta=.5,lam=.5)

@pytest.fixture(scope='module')
def cached(system):
    return build_cached(system,pair_count=2)

def cfg():
    return {'pair_count':2,'switch_weight':1.,'causal_weight':1.,'balance_stages':False,
            'cache_limit_mib':384,'outer':2,'inner':3,'rho':1.,'rho_max':100.,
            'growth':2.,'progress_ratio':.75,'max_seconds':120.}

def test_direction_is_gradient(cached):
    x=coherent_control_bypass_blocks(4)
    r=cached.residual(x)
    _,atom,_,_=inner_evaluate(cached,x,zero_duals(),1.)
    z={j:(x[j]+atom[j])/2 for j in x}
    r=cached.residual(z)
    y=_causal_add(zero_duals(),r[0],.7)
    d={j:atom[j]-z[j] for j in z}
    eps=1e-5
    p=cached.residual({j:z[j]+eps*d[j] for j in z})
    m=cached.residual({j:z[j]-eps*d[j] for j in z})
    numeric=(objective(p,y,2.)-objective(m,y,2.))/(2*eps)
    exact=reduced_pairing(cached.adjoint(direction(r,y,2.)),d).real
    assert numeric==pytest.approx(exact,rel=1e-6,abs=1e-7)

def test_quadratic_line_search_and_dual_inequality(cached):
    x=coherent_control_bypass_blocks(4)
    y=zero_duals()
    m,atom,r,d=inner_evaluate(cached,x,y,2.)
    new,alpha=inner_step(cached,x,atom,r,y,2.)
    assert 0<=alpha<=1
    assert trace_slice_audit(new)['valid_numeric']
    assert objective(cached.residual(new),y,2.)<=m['augmented_objective']+1e-9
    assert m['inner_fw_gap']>=-1e-8
    assert _pairing(d,cached.residual(new))>=m['raw_dual_margin']-1e-8
    assert dual_metrics(cached,d)['rigorous_bound'] is False

def test_multiplier_and_penalty_update(cached):
    r=run(cached,outer=3,inner=2,rho=1.,rho_max=2.,growth=2.,progress_ratio=.01,max_seconds=120.)
    assert r['outer_iterations_completed']==3
    assert r['inner_steps_completed']<=6
    prev=None
    for row in r['history']:
        assert 1.<=row['rho']<=row['rho_next']<=2.
        if prev is not None:
            assert row['rho']==prev['rho_next']
            assert row['multiplier_norm_before']==pytest.approx(prev['multiplier_norm_after'])
        prev=row
    assert trace_slice_audit(r['primal'])['valid_numeric']
    assert r['primal_audit']['pairs_checked']==2
    assert not r['primal_audit']['numeric_candidate_matches_all_orbits']

def test_raw_residuals_match_audit(system):
    c=build_cached(system,pair_count=2,balance_stages=True,causal_weight=10.)
    r=run(c,outer=1,inner=2,max_seconds=120.)
    assert r['final']['max_causal_residual']==pytest.approx(r['primal_audit']['causal']['max_causal_block_frobenius_residual'],abs=1e-9)
    assert r['final']['max_switch_frobenius_residual']==pytest.approx(r['primal_audit']['max_switch_frobenius_residual'],abs=1e-9)

def test_report_roundtrip_and_tamper(cached,tmp_path):
    config=cfg()
    r=run(cached,**{k:v for k,v in config.items() if k in ('outer','inner','rho','rho_max','growth','progress_ratio','max_seconds')})
    path=tmp_path/'report.json'
    report=save_result(path,cached,r,config)
    checked=verify(path)
    assert checked['numerical_witness_verified']
    assert checked['rigorous_certificate'] is False
    assert checked['max_causal_residual']==pytest.approx(report['final']['max_causal_residual'],abs=1e-8)
    report['final']['max_causal_residual']+=1.
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError,match='Numerical mismatch'):verify(path)
    report=save_result(path,cached,r,config)
    with (tmp_path/report['witness_file']).open('ab') as f:f.write(b'tamper')
    with pytest.raises(ValueError,match='modified'):verify(path)

def test_warm_start_uses_verified_prior_iterate(cached,tmp_path):
    prev=fw_run(cached,iterations=2,max_seconds=120.,log_every=1)
    path=tmp_path/'previous.json'
    conf={k:cfg()[k] for k in ('pair_count','switch_weight','causal_weight','balance_stages','cache_limit_mib')}
    conf.update(iterations=2,max_seconds=120.,log_every=1)
    save_fw(path,cached,prev,conf)
    blocks,origin=load_warm_start(path,cached)
    assert origin['source_causal_validity_not_assumed']
    r=run(cached,outer=1,inner=1,max_seconds=120.,initial=blocks)
    assert r['initial']==residual_metrics(cached,blocks)
    assert all(np.array_equal(r['initial_primal'][j],prev['primal'][j]) for j in blocks)

def test_invalid_limits_and_start(cached):
    for kw in ({'outer':0},{'inner':0},{'rho':0},{'rho_max':.1},{'growth':1.},
               {'progress_ratio':1.},{'max_seconds':float('nan')}):
        with pytest.raises(ValueError):run(cached,**kw)
    with pytest.raises(ValueError):run(cached,initial={})
