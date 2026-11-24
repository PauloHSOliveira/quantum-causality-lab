#!/usr/bin/env python3
"""Guarded, replayable ball-arithmetic verification of the S4.24-style fixed-order direction.

No optimization. A completed interval proof can exclude only the requested fixed order at the
specified noise point, conditional on the exact SU(2)/causal reduction.
"""
from __future__ import annotations
import argparse,json,os,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from run_qcs01_fo4_augmented import hashes as prior_hashes,digest
from run_qcs01_fo4_dual_search import write_json
from verify_qcs01_fo4_augmented import verify as numerical_verify
from qclab.qcs01_fo4_dual_search import zero_duals
from run_qcs01_fo4_guarded_scs import _watch,_check_limits

from qclab.qcs01_fo4_preflight import ORDER_TYPES

SCHEMA='QCL-S4-29-FO-ORDER-BALL-CERTIFICATE-1'
PAIRS=[[0,0],[0,34],[3,3],[3,21],[11,5],[11,24],[19,14],[59,59]]

def provenance(path, order):
    if order not in ORDER_TYPES:raise ValueError('Unsupported order')
    path=Path(path).resolve()
    r=json.loads(path.read_text())
    c=r.get('config',{})
    if (r.get('schema_version')!='QCL-S4-24-FO4-AUGMENTED-LAGRANGIAN-1' or
        r.get('source_sha256')!=prior_hashes() or r.get('status')!='NUMERIC_SEPARATION_CANDIDATE' or
        r.get('order')!=order or r.get('eta')!=.5 or r.get('lambda')!=.5 or
        r.get('pairs')!=PAIRS or c.get('pair_count')!=8 or c.get('switch_weight')!=1 or
        c.get('causal_weight')!=1 or c.get('balance_stages') is not False or
        r.get('rigorous_certificate') is not False or r.get('qcs01_status')!='UNKNOWN' or
        r.get('fo_feasibility')!='UNKNOWN'):
        raise ValueError('Unsupported or invalid fixed-order candidate')
    name=r.get('witness_file')
    if not isinstance(name,str) or Path(name).name!=name or not name.endswith('.al.npz'):
        raise ValueError('Invalid witness filename')
    witness=path.parent/name
    if not witness.is_file() or witness.stat().st_size>16*1024**2 or digest(witness)!=r.get('witness_sha256'):
        raise ValueError('Missing, oversized or modified witness')
    return r,witness

def load_duals(path, order):
    import numpy as np
    r,witness=provenance(path, order)
    # Exact proof consumes the stored multipliers, not an alleged positive
    # eigenvalue or a primal certificate from the optimization report.
    checked=numerical_verify(path)
    if checked.get('numerical_witness_verified') is not True or checked.get('status')!='NUMERIC_SEPARATION_CANDIDATE':
        raise ValueError('Numeric candidate replay failed')
    template=zero_duals()
    with np.load(witness,allow_pickle=False) as z:
        causal=tuple({j:z[f'dual_causal_{i}_{j}'] for j in stage} for i,stage in enumerate(template))
        switch=z['dual_switch']
    return causal,switch

def worker(a):
    if os.environ.get('QCL_S425_CHILD')!='1':raise PermissionError('Monitored worker required')
    import flint
    from qclab.qcs01_fo4_order_ball_certificate import certify
    checkpoint=Path(a._worker_checkpoint)
    def progress(row):
        write_json(checkpoint,row)
        print(json.dumps(row),flush=True)
    progress({'stage':'NUMERIC_REPLAY_STARTED'})
    before=digest(a.report)
    causal,switch=load_duals(a.report, a.order)
    _,witness=provenance(a.report, a.order)
    witness_hash=digest(witness)
    if before!=digest(a.report):raise ValueError('Input report changed while reading')
    progress({'stage':'BALL_RECONSTRUCTION_STARTED','precision_bits':a.precision_bits})
    result=certify(causal,switch,order=a.order,precision_bits=a.precision_bits,on_progress=progress)
    if before!=digest(a.report) or witness_hash!=digest(witness):raise ValueError('Inputs changed')
    result.update(input_report_sha256=before,input_witness_sha256=witness_hash,
                  python_flint_version=flint.__version__,
                  certificate_source_sha256={
                      p:digest(ROOT/p) for p in ('src/qclab/qcs01_fo4_ball_certificate.py',
                                                   'src/qclab/qcs01_fo4_order_ball_certificate.py',
                                                   'scripts/verify_qcs01_fo4_order_ball_certificate.py')})
    write_json(a._worker_result,result)
    progress({'stage':'CERTIFICATE_CHECK_COMPLETED','status':result['status']})

def worker_command(a, checkpoint, worker_result):
    # The shared parser requires --output even on the private worker path.
    # Use the temporary result path, never the parent's archival output.
    return [sys.executable,'-u',str(Path(__file__).resolve()),str(a.report.resolve()),
            '--order',a.order,'--precision-bits',str(a.precision_bits),
            '--output',str(worker_result),
            '--_worker-checkpoint',str(checkpoint),'--_worker-result',str(worker_result)]


def main():
    p=argparse.ArgumentParser()
    p.add_argument('report',type=Path)
    p.add_argument('--order',required=True,choices=ORDER_TYPES)
    p.add_argument('--run-certification',action='store_true')
    p.add_argument('--acknowledge-high-memory-risk',action='store_true')
    p.add_argument('--precision-bits',type=int,default=96)
    p.add_argument('--rss-limit-mib',type=int,default=4096)
    p.add_argument('--wall-limit-seconds',type=int,default=1800)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--_worker-checkpoint',help=argparse.SUPPRESS)
    p.add_argument('--_worker-result',help=argparse.SUPPRESS)
    a=p.parse_args()
    if a._worker_checkpoint:
        worker(a);return
    _check_limits(a.rss_limit_mib,a.wall_limit_seconds,.1)
    if not 80<=a.precision_bits<=256:p.error('Precision must be 80..256 bits')
    if a.run_certification and not a.acknowledge_high_memory_risk:p.error('Explicit memory risk acknowledgement required')
    r,witness=provenance(a.report, a.order)
    output=a.output.resolve()
    if output.suffix!='.json' or output in (a.report.resolve(),witness.resolve()) or output.exists():
        p.error('Use a new, distinct JSON output')
    output.parent.mkdir(parents=True,exist_ok=True)
    base={'schema_version':SCHEMA,'order':a.order,'eta':.5,'lambda':.5,
          'pairs':PAIRS,'input_report_sha256':digest(a.report),'input_witness_sha256':digest(witness),
          'precision_bits':a.precision_bits,'rss_limit_mib':a.rss_limit_mib,
          'wall_limit_seconds':a.wall_limit_seconds,'rigorous_certificate':False,
          'fo_order_status':'UNKNOWN','fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN',
          'optimizer_calls':0,'worker_spawned':False}
    if not a.run_certification:
        result={**base,'status':'PREFLIGHT_NO_CERTIFICATION'}
    else:
        import psutil,fcntl
        if psutil.virtual_memory().available<(a.rss_limit_mib+1024)*1024**2:
            result={**base,'status':'INSUFFICIENT_AVAILABLE_RAM'}
        else:
            with open('/tmp/qcl_s425_ball_verifier.lock','w') as lock:
                try:fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
                except BlockingIOError:
                    result={**base,'status':'ANOTHER_CERTIFICATION_WORKER_RUNNING'}
                else:
                    with tempfile.TemporaryDirectory(prefix='qcl_s425_') as td:
                        checkpoint=Path(td)/'checkpoint.json';worker_result=Path(td)/'result.json'
                        logfile=output.with_suffix('.worker.log')
                        env=os.environ.copy()
                        env.update(QCL_S425_CHILD='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
                                   MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
                        command=worker_command(a,checkpoint,worker_result)
                        with logfile.open('wb') as log:
                            child=subprocess.Popen(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT,
                                                   stdin=subprocess.DEVNULL,start_new_session=True)
                            monitor=_watch(child,rss_limit_mib=a.rss_limit_mib,
                                           wall_limit_seconds=a.wall_limit_seconds,poll_interval=.1)
                        progress=json.loads(checkpoint.read_text()) if checkpoint.exists() else {'stage':'NOT_STARTED'}
                        if (child.returncode==0 and not monitor['termination_reason'] and worker_result.is_file()
                            and progress.get('stage')=='CERTIFICATE_CHECK_COMPLETED'):
                            verified=json.loads(worker_result.read_text())
                            if (verified['input_report_sha256']!=base['input_report_sha256'] or verified['input_witness_sha256']!=base['input_witness_sha256'] or verified['order']!=a.order or verified['schema_version']!=SCHEMA):
                                raise ValueError('Worker input hash mismatch')
                            result={**base,**verified}
                        else:
                            result={**base,'status':monitor['termination_reason'] or 'CERTIFICATION_WORKER_FAILED'}
                        result.update(worker_spawned=True,monitor=monitor,worker_checkpoint=progress,
                                      worker_log=logfile.name)
    write_json(output,result)
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':main()
