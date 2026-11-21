#!/usr/bin/env python3
"""Sprint 4.16: opt-in, process-isolated SCS indirect FO4 calibration.

Default: no CVXPY solve; capability inventory only. An explicit two-flag
opt-in starts one subprocess and samples its RSS. The watchdog is NOT a hard
cgroup memory guarantee. The quantum-switch QCS-01 remains UNKNOWN.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from qclab.qcs01_su2_fo4_nontrivial_sdp import no_fo4_solver_capacity

SCHEMA = 'QCL-S4-16-FO4-SCS-INDIRECT-1'
SCOPE = 'FO4_SU2_NONTRIVIAL_CONTROL_PHASE_SCS_INDIRECT_NUMERIC_CALIBRATION_ONLY; NOT_QCS01'
SOURCE_FILES = (
    'scripts/run_qcs01_fo4_guarded_scs.py',
    'scripts/verify_qcs01_fo4_guarded_scs.py',
    'src/qclab/qcs01_su2_fo4_nontrivial_sdp.py',
    'src/qclab/qcs01_su2_fo4_causal.py',
    'src/qclab/qcs01_su2_fo4_objective.py',
    'src/qclab/qcs01_su2_fo4_sparse_sdp.py',
    'src/qclab/qcs01_su2_reduced.py',
    'src/qclab/qcs01_su2_covariance.py',
)
EXPECTED_A_SHAPE = (581192, 268736)
EXPECTED_A_NNZ = 864272
EXPECTED_PSD_BLOCKS = (168, 360, 300, 140, 36, 4)
CALIBRATION_BOUND = 16.0


def _source_hashes():
    return {path: hashlib.sha256((ROOT / path).read_bytes()).hexdigest()
            for path in SOURCE_FILES}


def _write_json_atomic(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n')
    os.replace(tmp, path)


def _check_limits(rss_limit_mib, wall_limit_seconds, poll_interval):
    if type(rss_limit_mib) is not int or not 2048 <= rss_limit_mib <= 16384:
        raise ValueError('rss_limit_mib must be integer 2048..16384')
    if type(wall_limit_seconds) is not int or not 60 <= wall_limit_seconds <= 7200:
        raise ValueError('wall_limit_seconds must be integer 60..7200')
    if not isinstance(poll_interval, (int, float)) or isinstance(poll_interval, bool) or not .02 <= poll_interval <= 1.0:
        raise ValueError('poll_interval_seconds must be 0.02..1.0')


def _checkpoint(path, stage, **data):
    _write_json_atomic(path, {'stage': stage, 'wall_clock_utc': __import__('datetime').datetime.now(
        __import__('datetime').timezone.utc).isoformat(), **data})


def _worker(checkpoint_file, result_file, witness_file, solver, max_iters, eps_abs, eps_rel):
    if os.environ.get('QCL_S416_FO4_SCS_CHILD_OPT_IN') != '1':
        raise RuntimeError('Guarded FO4 solver worker cannot run without a monitored parent')
    checkpoint_file, result_file, witness_file = map(Path, (checkpoint_file, result_file, witness_file))
    _checkpoint(checkpoint_file, 'WORKER_STARTED')
    try:
        import numpy as np
        from qclab.qcs01_su2_fo4_nontrivial_sdp import make_model
        from qclab.qcs01_su2_fo4_causal import causal_residuals
        from qclab.qcs01_su2_fo4_objective import calibration_components

        t0 = time.perf_counter()
        problem, variables, _ = make_model(4, solver=solver, allow_fo4_worker=True)
        dims = tuple(x.shape[0] for x in variables.values())
        if dims != EXPECTED_PSD_BLOCKS:
            raise AssertionError('Unexpected PSD sector dimensions')
        _checkpoint(checkpoint_file, 'MODEL_ASSEMBLED', psd_blocks=list(dims))
        canonical = problem.get_problem_data(solver)[0]
        a = canonical['A']
        if a.shape != EXPECTED_A_SHAPE or int(a.nnz) != EXPECTED_A_NNZ:
            raise AssertionError('Canonical A changed: aborting unvalidated FO4 solve')
        compile_seconds = time.perf_counter() - t0
        del canonical
        _checkpoint(checkpoint_file, 'CANONICALIZED', canonical_A_shape=list(a.shape),
                    canonical_A_nonzeros=int(a.nnz), canonicalization_seconds=compile_seconds)
        del a
        start = time.perf_counter()
        _checkpoint(checkpoint_file, 'SOLVER_STARTED')
        # Sparse indirect conjugate-gradient linear system solver. 
        # CVXPY uses the cached canonical form; max_iters bounds iterations,
        # NOT wall time, memory, or a guaranteed accuracy.
        problem.solve(solver=solver, verbose=False, use_indirect=True,
                      max_iters=max_iters, eps_abs=eps_abs, eps_rel=eps_rel,
                      normalize=True, acceleration_lookback=10)
        solve_seconds = time.perf_counter() - start
        status = str(problem.status)
        extra = getattr(problem.solver_stats, 'extra_stats', None) or {}
        info = extra.get('info', {}) if isinstance(extra, dict) else {}
        diagnostics = {key:float(info[key]) for key in ('res_pri','res_dual','gap','pobj','dobj','scale')
                       if isinstance(info.get(key), (float,int)) and
                       __import__('math').isfinite(float(info[key]))}
        metrics = {'solver':'SCS',
                   'solver_settings':{'use_indirect':True,'max_iters':max_iters,
                                      'eps_abs':eps_abs,'eps_rel':eps_rel,'normalize':True},
                   'scs_diagnostics':diagnostics,
                   'canonical_A_shape':list(EXPECTED_A_SHAPE),
                   'canonical_A_nonzeros': EXPECTED_A_NNZ,
                   'canonicalization_seconds':compile_seconds,
                   'solve_seconds':solve_seconds, 'solver_status':status,
                   'solver_num_iters':(int(problem.solver_stats.num_iters) if problem.solver_stats.num_iters is not None else None),
                   'solver_reported_solve_seconds':(float(problem.solver_stats.solve_time) if problem.solver_stats.solve_time is not None else None),
                   'solver_primal_objective':None if problem.value is None else float(problem.value),
                   'solver_dual_objective':None,
                   'rigorous_dual_certificate':False}
        _checkpoint(checkpoint_file, 'SOLVER_RETURNED', solver_status=status, solve_seconds=solve_seconds)
        if status not in ('optimal','optimal_inaccurate'):
            _write_json_atomic(result_file, {'worker_status':'SOLVER_UNRESOLVED',
                                             'metrics':metrics, 'solver_executed':True,
                                             'qcs01_status':'UNKNOWN'})
            return
        if any(x.value is None for x in variables.values()):
            raise RuntimeError('SCS reported a solution without all PSD blocks')
        blocks = {j:np.asarray(x.value, complex) for j,x in variables.items()}
        # A numerical certificate only; negative eigvals to tolerance allowed.
        causal = causal_residuals(blocks, n_slots=4, tol=1e-5)
        H = calibration_components(4)[1]
        objective = float(sum(np.vdot(H[j//2],b).real for j,b in blocks.items()))
        valid = bool(causal['valid_numeric'] and abs(objective-CALIBRATION_BOUND)<=2e-4)
        verification = {'valid_numeric': valid, 'tolerance': 1e-5,
                        'objective': objective,
                        'analytic_upper_bound':CALIBRATION_BOUND,
                        'absolute_gap_to_analytic_bound': abs(objective-CALIBRATION_BOUND),
                        'causal': causal, 'numerical_not_rigorous':True,
                        'dual_certificate_present':False}
        if valid:
            np.savez_compressed(witness_file, **{f'j2_{j}':blocks[j] for j in sorted(blocks)})
            witness_sha256 = hashlib.sha256(witness_file.read_bytes()).hexdigest()
            _checkpoint(checkpoint_file, 'NUMERIC_WITNESS_VALIDATED', witness_sha256=witness_sha256)
            worker_status = 'NUMERIC_VALIDATED_OPTIMAL' if status=='optimal' else 'NUMERIC_VALIDATED_OPTIMAL_INACCURATE'
        else:
            worker_status='NUMERIC_WITNESS_INVALID'
            witness_sha256=None
        _write_json_atomic(result_file, {'worker_status':worker_status,'metrics':metrics,
            'verification':verification,'witness_sha256':witness_sha256,
            'solver_executed':True,'qcs01_status':'UNKNOWN'})
        _checkpoint(checkpoint_file, 'WORKER_COMPLETED', worker_status=worker_status)
    except BaseException as exc:
        _checkpoint(checkpoint_file, 'WORKER_EXCEPTION', error_type=type(exc).__name__,
                    error_text=str(exc)[:600])
        raise


def _watch(child, *, rss_limit_mib, wall_limit_seconds, poll_interval):
    """Return sampled RSS and terminal status; never treat termination as infeasibility."""
    import psutil
    parent = psutil.Process(child.pid)
    start = time.monotonic()
    peak = 0.
    samples = 0
    reason = None
    while True:
        try:
            group = [parent, *parent.children(recursive=True)]
            rss = sum(proc.memory_info().rss for proc in group if proc.is_running()) / (1024**2)
            peak = max(peak,rss)
            samples += 1
        except (psutil.NoSuchProcess, psutil.ZombieProcess, psutil.AccessDenied):
            pass
        if peak > rss_limit_mib:
            reason = 'RSS_WATCHDOG_TERMINATED'
            break
        if child.poll() is not None:
            break
        if time.monotonic()-start > wall_limit_seconds:
            reason = 'WALL_WATCHDOG_TERMINATED'
            break
        time.sleep(poll_interval)
    if reason:
        try:
            if hasattr(os,'killpg'): os.killpg(child.pid,signal.SIGKILL)
            else: child.kill()
        except ProcessLookupError:pass
    try:child.wait(timeout=10)
    except subprocess.TimeoutExpired:
        child.kill()
        child.wait()
    return {'peak_sampled_worker_rss_mib':peak, 'samples':samples,
            'wall_seconds_total':time.monotonic()-start,
            'worker_exit_code':child.returncode,
            'termination_reason':reason,
            'rss_watchdog_not_hard_limit':True}


def run(*, allow=False, acknowledge_risk=False, rss_limit_mib=4096,
        wall_limit_seconds=600, poll_interval=.05, solver='SCS',
        max_iters=2000, eps_abs=1e-5, eps_rel=1e-5, output):
    _check_limits(rss_limit_mib,wall_limit_seconds,poll_interval)
    if solver!='SCS':raise ValueError('Only SCS is audited for this sprint')
    if type(max_iters) is not int or not 10 <= max_iters <= 50000:
        raise ValueError('max_iters must be integer 10..50000')
    if not all(isinstance(x, (float,int)) and not isinstance(x, bool) and
               __import__('math').isfinite(x) and 1e-9 <= x <= 1e-2
               for x in (eps_abs,eps_rel)):
        raise ValueError('eps_abs/eps_rel must be finite 1e-9..1e-2')
    output = Path(output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    base = {'schema_version':SCHEMA,'scope':SCOPE,
        'git_commit_hint':os.environ.get('QCL_GIT_COMMIT',None),
        'solver_backend':'SCS',
        'solver_settings':{'use_indirect':True,'max_iters':max_iters,
                           'eps_abs':eps_abs,'eps_rel':eps_rel,'normalize':True},
        'model':'SU2_INVARIANT_Z_CONTROL_CALIBRATION_ALL_FOUR_SLOTS_IDENTITY',
        'analytic_objective_bound':CALIBRATION_BOUND,
        'psd_block_dims':list(EXPECTED_PSD_BLOCKS),
        'rss_limit_mib':rss_limit_mib,'wall_limit_seconds':wall_limit_seconds,
        'monitor_interval_seconds':poll_interval,
        'watchdog_not_hard_memory_limit':True,
        'solver_executed':False,'qcs01_status':'UNKNOWN',
        'source_sha256':_source_hashes()}
    if not (allow and acknowledge_risk):
        return {**base,'status':'FO4_SOLVE_NOT_AUTHORIZED',
                'worker_spawned':False,'canonicalization_executed':False,
                'safe_capacity':no_fo4_solver_capacity()}
    import psutil
    if psutil.virtual_memory().available/(1024**2) < rss_limit_mib:
        return {**base,'status':'INSUFFICIENT_AVAILABLE_RAM_FOR_CONFIGURED_WATCHDOG',
                'worker_spawned':False,'canonicalization_executed':False,
                'available_ram_mib_at_preflight':psutil.virtual_memory().available/(1024**2)}
    import fcntl
    with open('/tmp/qcl_s416_fo4_scs_solver.lock','w') as lock:
        try: fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            return {**base,'status':'ANOTHER_FO4_SOLVER_RUNNING',
                    'worker_spawned':False,'canonicalization_executed':False}
        with tempfile.TemporaryDirectory(prefix='qcl_s416_fo4_scs_') as td:
            temp = Path(td)
            checkpoint=temp/'checkpoint.json'
            result=temp/'worker.json'
            witness=temp/'witness.npz'
            err=temp/'stderr.log'
            log=temp/'stdout.log'
            env=os.environ.copy()
            for secret in ('GH_TOKEN','GITHUB_TOKEN','QCL_GITHUB_TOKEN'):
                env.pop(secret,None)
            env.update({'QCL_S416_FO4_SCS_CHILD_OPT_IN':'1',
                'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1',
                'NUMEXPR_NUM_THREADS':'1'})
            command=[sys.executable,str(Path(__file__).resolve()),
                     '--_worker-checkpoint',str(checkpoint),
                     '--_worker-result',str(result),
                     '--_worker-witness',str(witness), '--solver',solver,
                     '--max-iters',str(max_iters),'--eps-abs',str(eps_abs),
                     '--eps-rel',str(eps_rel)]
            with err.open('wb') as stderr, log.open('wb') as stdout:
                child=subprocess.Popen(command,cwd=ROOT,env=env,stdout=stdout,
                            stderr=stderr,stdin=subprocess.DEVNULL,start_new_session=True)
                monitor=_watch(child,rss_limit_mib=rss_limit_mib,
                              wall_limit_seconds=wall_limit_seconds,poll_interval=poll_interval)
            monitor['worker_stderr_tail']=err.read_text(errors='replace')[-2000:]
            checkpoint_data=json.loads(checkpoint.read_text()) if checkpoint.exists() else {'stage':'NOT_STARTED'}
            main = {**base,'worker_spawned':True,'monitor':monitor,'worker_checkpoint':checkpoint_data,
                    'canonicalization_executed':checkpoint_data.get('stage') in (
                      'CANONICALIZED','SOLVER_STARTED','SOLVER_RETURNED',
                      'NUMERIC_WITNESS_VALIDATED','WORKER_COMPLETED')}
            if monitor['termination_reason']:
                return {**main,'status':monitor['termination_reason']}
            if child.returncode!=0 or not result.exists():
                return {**main,'status':'FO4_SOLVER_WORKER_FAILED'}
            payload=json.loads(result.read_text())
            if payload.get('qcs01_status')!='UNKNOWN' or payload.get('solver_executed') is not True:
                raise RuntimeError('Worker returned unsupported scientific provenance')
            status=payload['worker_status']
            main.update({'status':status,'solver_executed':True,'worker_report':payload})
            if status.startswith('NUMERIC_VALIDATED_'):
                if not witness.exists():raise RuntimeError('Missing validated FO4 witness')
                target=output.with_suffix('.witness.npz')
                shutil.copyfile(witness,target)
                if hashlib.sha256(target.read_bytes()).hexdigest()!=payload['witness_sha256']:
                    raise RuntimeError('Witness checksum changed during persistence')
                main['witness_file']=target.name
            return main


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--allow-fo4-solve',action='store_true')
    p.add_argument('--acknowledge-high-memory-risk',action='store_true')
    p.add_argument('--rss-limit-mib',type=int,default=4096)
    p.add_argument('--wall-limit-seconds',type=int,default=600)
    p.add_argument('--poll-interval-seconds',type=float,default=.05)
    p.add_argument('--solver',default='SCS')
    p.add_argument('--max-iters',type=int,default=2000)
    p.add_argument('--eps-abs',type=float,default=1e-5)
    p.add_argument('--eps-rel',type=float,default=1e-5)
    p.add_argument('--output',default='evidence/colab-fo4-calibration-guarded.json')
    p.add_argument('--_worker-checkpoint',help=argparse.SUPPRESS)
    p.add_argument('--_worker-result',help=argparse.SUPPRESS)
    p.add_argument('--_worker-witness',help=argparse.SUPPRESS)
    a=p.parse_args()
    internal=(a._worker_checkpoint,a._worker_result,a._worker_witness)
    if any(internal):
        if not all(internal):p.error('Incomplete private worker arguments')
        _worker(*internal,a.solver,a.max_iters,a.eps_abs,a.eps_rel)
        return
    report=run(allow=a.allow_fo4_solve,acknowledge_risk=a.acknowledge_high_memory_risk,
        rss_limit_mib=a.rss_limit_mib,wall_limit_seconds=a.wall_limit_seconds,
        poll_interval=a.poll_interval_seconds,solver=a.solver,
        max_iters=a.max_iters,eps_abs=a.eps_abs,eps_rel=a.eps_rel,output=a.output)
    target=Path(a.output)
    _write_json_atomic(target,report)
    print(json.dumps({'report':str(target),'status':report['status'],
       'solver_executed':report['solver_executed'],
       'solver_backend':'SCS',
       'worker_spawned':report['worker_spawned'],
       'monitor':report.get('monitor'),'worker_checkpoint':report.get('worker_checkpoint'),
       'verification':report.get('worker_report',{}).get('verification'),
       'qcs01_status':'UNKNOWN'},indent=2,allow_nan=False))


if __name__=='__main__':main()
