#!/usr/bin/env python3
"""Independent source-hash and physical witness replay; no solver."""
import argparse,hashlib,json,sys,numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
sys.path.insert(0,str(ROOT/'scripts'))
from qclab.qcs01_su2_fo4_objective import SCHEMA,SCOPE,check_calibration
from run_qcs01_su2_fo4_objective import SOURCES


def _compare(a,b):
    if type(a)!=type(b):
        # JSON roundtrip from floats may convert numpy types but simple Python scalars here
        if isinstance(a,(float,int)) and isinstance(b,(float,int)):
            return np.isfinite(a) and np.isfinite(b) and abs(a-b)<=1e-9
        return False
    if isinstance(a,dict):return set(a)==set(b) and all(_compare(a[k],b[k]) for k in a)
    if isinstance(a,list):return len(a)==len(b) and all(_compare(x,y) for x,y in zip(a,b))
    if isinstance(a,(int,float)):return np.isfinite(a) and np.isfinite(b) and abs(a-b)<=1e-9
    return a==b


def verify(path):
    r=json.loads(Path(path).read_text())
    if r.get('schema_version')!=SCHEMA or r.get('scope')!=SCOPE:
        raise ValueError('Invalid scope/schema')
    if r.get('status')!='NONCONSTANT_SU2_FO_PHYSICAL_WITNESSES_CHECKED; NO_SDP':
        raise ValueError('Wrong result status')
    if r.get('solver_executed') is not False or r.get('qcs01_status')!='UNKNOWN':
        raise ValueError('Unsupported solver or QCS-01 assertion')
    if r.get('analytical_upper_bound')!=16 or r.get('six_orders_identical_on_identity_slot_chois') is not True or r.get('all_four_slot_target_links_matrix_free') is not True:
        raise ValueError('Invalid calibration assumptions')
    if set(r.get('source_sha256',{}))!=set(SOURCES):raise ValueError('Missing code digests')
    for source in SOURCES:
        if r['source_sha256'][source]!=hashlib.sha256((ROOT/source).read_bytes()).hexdigest():
            raise ValueError('Source tampering: '+source)
    expected=[check_calibration(n) for n in (1,2,4)]
    if not _compare(r.get('cases'),expected):
        raise ValueError('Physical reference mismatch')
    return {'valid_numeric_nonconstant_fo_witness':True,
            'slots_checked':[1,2,4],
            'phase_objective':expected[-1]['phase_witness_objective'],
            'identity_objective':expected[-1]['identity_witness_objective'],
            'solver_calls':0,'qcs01_status':'UNKNOWN'}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report',nargs='?',default='evidence/qcs01-su2-fo4-nontrivial-objective-local.json');a=p.parse_args()
    print(json.dumps(verify(a.report),indent=2))
