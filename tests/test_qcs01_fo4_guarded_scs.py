"""Sprint 4.16: guarded execution, independent numerical verification, adversarial provenance."""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from run_qcs01_fo4_guarded_scs import (
    SCHEMA,SCOPE,EXPECTED_A_SHAPE,EXPECTED_A_NNZ,EXPECTED_PSD_BLOCKS,
    SOURCE_FILES,_check_limits,_source_hashes,_watch,run,
)
from verify_qcs01_fo4_guarded_scs import verify
from qclab.qcs01_su2_fo4_objective import control_phase_witness,calibration_components
from qclab.qcs01_su2_fo4_causal import causal_residuals


def synthetic_valid_report(tmp_path):
    """Fabricated *test fixture* for validator only; never claims a solver was run."""
    path=tmp_path/'fixture.json'
    witness=tmp_path/'fixture.witness.npz'
    blocks={2*j:a for j,a in control_phase_witness(4).items()}
    np.savez_compressed(witness,**{f'j2_{j}':v for j,v in blocks.items()})
    H=calibration_components(4)[1]
    objective=float(sum(np.vdot(H[j//2],b).real for j,b in blocks.items()))
    causal=causal_residuals(blocks,n_slots=4,tol=1e-5)
    status='NUMERIC_VALIDATED_OPTIMAL'
    payload={'worker_status':status,'solver_executed':True,'qcs01_status':'UNKNOWN',
      'witness_sha256':hashlib.sha256(witness.read_bytes()).hexdigest(),
      'metrics':{'canonical_A_shape':list(EXPECTED_A_SHAPE),'canonical_A_nonzeros':EXPECTED_A_NNZ,
                 'solver':'SCS','solver_settings':{'use_indirect':True,'max_iters':2000,'eps_abs':1e-5,'eps_rel':1e-5,'normalize':True},'solver_status':'optimal','rigorous_dual_certificate':False,
                 'solver_dual_objective':None},
      'verification':{'valid_numeric':True,'numerical_not_rigorous':True,
           'dual_certificate_present':False,'objective':objective,
           'analytic_upper_bound':16.,'absolute_gap_to_analytic_bound':abs(16.-objective),
           'causal':causal}}
    report={'schema_version':SCHEMA,'scope':SCOPE,'qcs01_status':'UNKNOWN',
         'model':'SU2_INVARIANT_Z_CONTROL_CALIBRATION_ALL_FOUR_SLOTS_IDENTITY',
         'psd_block_dims':list(EXPECTED_PSD_BLOCKS),'analytic_objective_bound':16.,
         'watchdog_not_hard_memory_limit':True,'source_sha256':_source_hashes(),
         'solver_backend':'SCS','solver_settings':{'use_indirect':True,'max_iters':2000,'eps_abs':1e-5,'eps_rel':1e-5,'normalize':True},
         'status':status,'solver_executed':True,'canonicalization_executed':True,
         'worker_spawned':True,'worker_report':payload,'witness_file':witness.name,
         'worker_checkpoint':{'stage':'WORKER_COMPLETED'},
         'monitor':{'peak_sampled_worker_rss_mib':2048.0,'samples':5,
                    'wall_seconds_total':1.,'rss_watchdog_not_hard_limit':True}}
    path.write_text(json.dumps(report))
    return path,report,witness


def test_scientific_scope_is_only_a_four_slot_calibration():
    assert 'NOT_QCS01' in SCOPE
    assert SCHEMA.startswith('QCL-S4-16')
    assert list(EXPECTED_PSD_BLOCKS)==[168,360,300,140,36,4]
    assert EXPECTED_A_SHAPE==(581192,268736)


def test_default_preflight_no_cvxpy_solve_or_worker(tmp_path):
    path=tmp_path/'safe.json'
    r=run(output=path)
    path.write_text(json.dumps(r))
    assert r['status']=='FO4_SOLVE_NOT_AUTHORIZED'
    assert r['worker_spawned'] is False
    assert r['solver_executed'] is False
    assert verify(path)['valid_provenance']


@pytest.mark.parametrize('allow,ack',[(True,False),(False,True),(False,False)])
def test_two_explicit_optin_flags_required(tmp_path,allow,ack):
    r=run(allow=allow,acknowledge_risk=ack,output=tmp_path/'x.json')
    assert r['status']=='FO4_SOLVE_NOT_AUTHORIZED'


@pytest.mark.parametrize('limits',[
    {'rss_limit_mib':0},{'rss_limit_mib':1024},{'rss_limit_mib':True},
    {'rss_limit_mib':20000},{'wall_limit_seconds':10},{'wall_limit_seconds':True},
    {'wall_limit_seconds':7201},{'poll_interval':0},{'poll_interval':2},
    {'poll_interval':True},
])
def test_resource_gate_invalid_limits(limits):
    args={'rss_limit_mib':6144,'wall_limit_seconds':900,'poll_interval':.05}
    args.update(limits)
    with pytest.raises(ValueError):_check_limits(**args)


def test_other_conic_solver_is_not_audited(tmp_path):
    with pytest.raises(ValueError,match='SCS'):
        run(output=tmp_path/'safe.json',solver='CLARABEL')


def test_worker_cannot_be_executed_directly_without_guard():
    script=ROOT/'scripts/run_qcs01_fo4_guarded_scs.py'
    env=os.environ.copy();env.pop('QCL_S416_FO4_SCS_CHILD_OPT_IN',None)
    p=subprocess.run([sys.executable,str(script),'--_worker-checkpoint','/tmp/no-check.json',
                      '--_worker-result','/tmp/no-result.json','--_worker-witness','/tmp/no-witness.npz'],
                     cwd=ROOT,env=env,capture_output=True,text=True)
    assert p.returncode!=0
    assert 'monitored parent' in p.stderr


def test_watchdog_terminates_a_mock_child_on_wall_limit_without_solver():
    child=subprocess.Popen([sys.executable,'-c','import time;time.sleep(10)'],
                           start_new_session=True,cwd=ROOT)
    try:
        r=_watch(child,rss_limit_mib=10000,wall_limit_seconds=.18,poll_interval=.03)
        assert r['termination_reason']=='WALL_WATCHDOG_TERMINATED'
        assert r['worker_exit_code']!=0
        assert r['rss_watchdog_not_hard_limit']
        assert r['samples']>0
    finally:
        if child.poll() is None:child.kill();child.wait()


def test_independent_verifier_accepts_valid_analytic_fixture(tmp_path):
    path,_,_=synthetic_valid_report(tmp_path)
    r=verify(path)
    assert r['valid_numeric_fo4_calibration']
    assert r['verifier_solver_calls']==0
    assert abs(r['objective']-16)<1e-10
    assert r['rigorous_dual_certificate'] is False


def test_witness_checksum_detects_tampering(tmp_path):
    path,r,witness=synthetic_valid_report(tmp_path)
    with witness.open('ab') as f:f.write(b'CORRUPTED')
    with pytest.raises(ValueError,match='SHA256'):
        verify(path)


def test_report_hash_detects_tampering(tmp_path):
    path,r,_=synthetic_valid_report(tmp_path)
    r['source_sha256'][SOURCE_FILES[0]]='0'*64
    path.write_text(json.dumps(r))
    with pytest.raises(ValueError,match='SHA-256'):
        verify(path)


@pytest.mark.parametrize('section,key,value,expected',[
    ('root','qcs01_status','SOLVED','schema/model/status'),
    ('root','status','QCS01_SOLVED','Unknown guarded result status'),
    ('root','solver_executed',False,'without solver/canonicalization'),
    ('root','watchdog_not_hard_memory_limit',False,'Watchdog guarantee'),
    ('metrics','canonical_A_nonzeros',0,'Unexpected canonical'),
    ('metrics','solver_dual_objective',15.,'Unverified dual'),
    ('metrics','rigorous_dual_certificate',True,'Incorrect solver status'),
    ('verification','objective',9.,'Altered numerical objective'),
    ('verification','numerical_not_rigorous',False,'Non-rigorous'),
    ('causal','min_psd_block_eigenvalue',0.5,'Altered causal/PSD'),
])
def test_independent_verifier_rejects_fake_claims(tmp_path,section,key,value,expected):
    path,r,_=synthetic_valid_report(tmp_path)
    if section=='root':r[key]=value
    elif section=='metrics':r['worker_report']['metrics'][key]=value
    elif section=='verification':r['worker_report']['verification'][key]=value
    else:r['worker_report']['verification']['causal'][key]=value
    path.write_text(json.dumps(r))
    with pytest.raises(ValueError,match=expected):verify(path)


def test_missing_npz_is_not_accepted_as_solver_success(tmp_path):
    path,r,witness=synthetic_valid_report(tmp_path)
    witness.unlink()
    with pytest.raises(ValueError,match='Missing or unexpectedly'):
        verify(path)


def test_unresolved_and_watchdog_are_not_qcs01_impossibility(tmp_path):
    path,r,witness=synthetic_valid_report(tmp_path)
    witness.unlink()
    r.pop('witness_file')
    r.pop('worker_report')
    r['status']='WALL_WATCHDOG_TERMINATED'
    r['solver_executed']=False
    r['monitor']['termination_reason']='WALL_WATCHDOG_TERMINATED'
    path.write_text(json.dumps(r))
    checked=verify(path)
    assert checked['status']=='WALL_WATCHDOG_TERMINATED'
    assert checked['qcs01_status']=='UNKNOWN'


def test_cli_safe_roundtrip_without_four_slot_solver(tmp_path):
    report=tmp_path/'guarded.json'
    cli=subprocess.run([sys.executable,str(ROOT/'scripts/run_qcs01_fo4_guarded_scs.py'),
                        '--output',str(report)],cwd=ROOT,capture_output=True,text=True,check=True)
    assert json.loads(cli.stdout)['solver_executed'] is False
    verification=subprocess.run([sys.executable,str(ROOT/'scripts/verify_qcs01_fo4_guarded_scs.py'),
                                 str(report)],cwd=ROOT,capture_output=True,text=True,check=True)
    assert json.loads(verification.stdout)['valid_provenance']


@pytest.mark.parametrize('params',[{'max_iters':0},{'max_iters':50001},{'max_iters':True},
                                  {'eps_abs':0},{'eps_rel':float('nan')},{'eps_abs':float('inf')},
                                  {'eps_rel':True}])
def test_scs_settings_reject_invalid_values(tmp_path,params):
    with pytest.raises(ValueError):
        run(output=tmp_path/'x.json',**params)


def test_verifier_rejects_direct_solver_identity(tmp_path):
    path,report,_=synthetic_valid_report(tmp_path)
    report['solver_settings']['use_indirect']=False
    path.write_text(json.dumps(report))
    with pytest.raises(ValueError,match='settings'):
        verify(path)
