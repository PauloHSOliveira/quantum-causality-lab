#!/usr/bin/env python3
"""Run *unbundled original* academic linkFAST.m if Octave + QETLAB exist.

Does not ship GPL files; SHA checks prevent silently comparing other versions.
Without dependencies: report NOT_RUN; never mark S0-P0-09 verified.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import numpy as np
from scipy.io import savemat,loadmat
from qclab.channels import choi_from_kraus
from qclab.baseline_compat import UPSTREAM_COMMIT,UPSTREAM_BLOB,documented_matlab_link_formula


def git_blob_sha(data):
    return hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()


def run(octave,baseline,qetlab):
    result={'status':'NOT_RUN','matlab_executed':False,'original_upstream_executed':False,
            'baseline_commit':UPSTREAM_COMMIT,'baseline_blob':UPSTREAM_BLOB,
            'qetlab_dependency':'PermuteSystems.m', 'max_abs_error':None}
    binary=shutil.which(octave)
    if binary is None:
        result['reason']='OCTAVE_EXECUTABLE_MISSING';return result
    baseline=Path(baseline) if baseline else None
    qetlab=Path(qetlab) if qetlab else None
    if baseline is None or not (baseline/'linkFAST.m').is_file():
        result['reason']='UPSTREAM_LINKFAST_SOURCE_MISSING';return result
    if qetlab is None or not (qetlab/'PermuteSystems.m').is_file():
        result['reason']='QETLAB_PERMUTESYSTEMS_MISSING';return result
    observed=git_blob_sha((baseline/'linkFAST.m').read_bytes())
    if observed!=UPSTREAM_BLOB:
        result.update({'status':'BLOCKED_SOURCE_HASH_MISMATCH','reason':'UPSTREAM_BLOB_MISMATCH','observed_blob':observed})
        return result
    # Complex, non-diagonal density matrix forces a meaningful transpose test.
    s=np.array([[.5,.23j],[-.23j,.5]],dtype=complex)
    U=np.array([[1,0],[0,1j]],dtype=complex)
    J=choi_from_kraus([U])
    expected=documented_matlab_link_formula(s,J)
    with tempfile.TemporaryDirectory(prefix='qcl-linkfast-') as temp:
        p=Path(temp)
        savemat(p/'input.mat',{'A':s,'B':J.data,'d':np.array([[2,2]])})
        def q(path): return str(path.resolve()).replace("'","''")
        code=(f"addpath('{q(baseline)}'); addpath('{q(qetlab)}'); "
              f"load('{q(p/'input.mat')}'); C = linkFAST(A,B,d); "
              f"save('-mat','{q(p/'output.mat')}','C');")
        proc=subprocess.run([binary,'--quiet','--no-gui','--eval',code],
                           capture_output=True,text=True,timeout=35,check=False)
        if proc.returncode!=0 or not (p/'output.mat').is_file():
            result.update({'status':'ERROR','reason':'OCTAVE_RETURNED_ERROR',
                           'exit_code':proc.returncode,'stderr_tail':proc.stderr[-900:]})
            return result
        got=loadmat(p/'output.mat')['C']
        err=float(np.max(np.abs(expected-got)))
        origin = subprocess.run(['git','-C',str(qetlab),'rev-parse','HEAD'],capture_output=True,text=True,check=False) if shutil.which('git') else None
        result['qetlab_git_commit']=origin.stdout.strip() if origin and origin.returncode==0 else None
        result.update({'status':'VERIFIED_NUMERIC_AGAINST_EXECUTED_MATLAB' if err<1e-11 else 'FAILED_COMPARISON',
                       'matlab_executed':True,'original_upstream_executed':True,'max_abs_error':err,
                       'dimension':'2->2', 'reference_sha_verified':True})
        return result

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--octave',default='octave')
    ap.add_argument('--baseline-dir',default=None,help='Directory containing upstream SDP/linkFAST.m (not bundled)')
    ap.add_argument('--qetlab-dir',default=None,help='Directory containing QETLAB PermuteSystems.m (not bundled)')
    a=ap.parse_args()
    print(json.dumps(run(a.octave,a.baseline_dir,a.qetlab_dir),indent=2))
