#!/usr/bin/env python3
"""Reproducible Sprint-0 audit; not a quantum-switch SDP solver."""
import hashlib
import json
import os
from datetime import datetime,timezone
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.exact import rotations_icosahedron,two_copy_coordinates,verify_group,pivot_columns_mod,matrix_serial
from qclab.certificates import certify_rank
from qclab.channels import CONVENTIONS_ID


def canonical_json(o):
    return json.dumps(o,ensure_ascii=False,sort_keys=True,separators=(',',':'))


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    rotations=rotations_icosahedron()
    group_checks=verify_group(rotations)
    cols=[two_copy_coordinates(x) for x in rotations]
    piv=pivot_columns_mod(cols,101,45)
    certs=[certify_rank(cols,piv,p,root) for p,root in [(101,45),(11,4)]]
    if len(piv)!=35 or not all(c['nonzero_minor'] for c in certs):
        raise RuntimeError('Rank certificate failed')
    conditions={}
    # Exploratory pivot indices, NOT the final Sprint-2 basis selection.
    for eta in [0,.5,.9,.99]:
        a=np.array([[float(q.a)+float(q.b)*np.sqrt(5)
                     for q in two_copy_coordinates(rotations[i],eta)] for i in piv],dtype=float).T
        s=np.linalg.svd(a,compute_uv=False)
        conditions[str(eta)]={'spectral_condition_number':float(s[0]/s[-1]),
                              'smallest_singular_value':float(s[-1]),
                              'largest_singular_value':float(s[0]),
                              'rank_at_1e-11_relative':int(np.count_nonzero(s > s[0]*1e-11))}
    obj={
        'project':'Quantum Causality Lab',
        'sprint':0,
        'version':'0.0.1',
        'conventions_id':CONVENTIONS_ID,
        'method':'120 binary icosahedral unit quaternions -> 60 distinct SO(3) rotations; finite-field nonzero minors in Q(sqrt5)',
        'algebra':'Q(sqrt(5)) via exact fractions',
        'group':group_checks,
        'rank':{
            'upper_bound':35,
            'upper_bound_reason':'Spin 0/1/2 Peter-Weyl decomposition for two uses of same channel',
            'lower_bound':35,
            'lower_bound_reason':'Explicit nonzero 35x35 minor in finite-field reductions of Q(sqrt5)',
            'verified_rank':35,
            'certificates':certs,
        },
        'candidate_pivot_selection':{
            'status':'EXPLORATORY_NOT_FINAL_SPRINT2',
            'rotation_indices_zero_based':piv,
            'selection_sha256': None,
        },
        'numerical_conditioning':conditions,
        'references':{'spec_version':'v0.2.1','source_code_license':'independent implementation; no GPL code copied'},
        'input_code_sha256':{str(p.relative_to(ROOT)):sha256_file(p) for p in sorted((ROOT/'src/qclab').glob('*.py'))},
        'validation_limits':[
            'No independent exact Q(sqrt5) Gaussian elimination cross-check performed',
            'Modular minor certifies lower bound; representation theory gives upper bound',
            'No full QC-CC proposition-5 model or QCS-01 SDP executed',
            'Upstream MATLAB linkFAST.m not executed; formula checked independently',
        ],
    }
    evidence=ROOT/'evidence'
    evidence.mkdir(exist_ok=True)
    (evidence/'sprint0-audit.json').write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    rotdata={'field':'Q(sqrt(5))','coordinate_frame':'binary icosahedral embedding; rotated relative to conventional icosahedron vertex axes',
             'rotation_matrices':[matrix_serial(m) for m in rotations]}
    (evidence/'rotations-60-exact.json').write_text(json.dumps(rotdata,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    out={'rank':obj['rank']['verified_rank'],'rotations':60,'certificates':len(certs),
         'audit_sha256':sha256_file(evidence/'sprint0-audit.json'),
         'rotations_sha256':sha256_file(evidence/'rotations-60-exact.json'),
         'conditioning':conditions}
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
