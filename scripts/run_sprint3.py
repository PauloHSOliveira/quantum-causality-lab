#!/usr/bin/env python3
"""Produce exact toy SDP certificates and provenance for Sprint 3.

This script does not execute a numerical solver or a QCS-01 SDP.
"""
from __future__ import annotations
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
from qclab.certification import (
    certify_toy_pair,verify_farkas_psd,toy_four_slot_certificate,
    uniform_interpolation_bound,serialize_matrix,
)

ROOT=Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256((ROOT/path).read_bytes()).hexdigest()


def build():
    basis=json.loads((ROOT/'evidence/basis-35-manifest.json').read_text())
    bound=json.loads((ROOT/'evidence/kappa0-rigorous-bound.json').read_text())
    selection=basis['selection_sha256']
    assert bound['selection_sha256']==selection
    assert F(bound['rigorous_kappa0_upper_rational'])<63
    sample,primal,dual=certify_toy_pair(F(1,10000))
    a=[[[1,0],[0,0]],[[0,0],[0,1]],[[0,'1/2'],['1/2',0]]]
    farkas=verify_farkas_psd(a,[0,0,1],[1,1,-2])
    assert farkas['valid']
    uniform=toy_four_slot_certificate(sample['theta'])
    report={
        'schema_version':'QCL-S3-CERT-1',
        'version':'0.3.0a1',
        'conventions_id':'QCL-MATH-001/v0.2.1',
        'scope':'SYNTHETIC_FO_4SLOTS_ONLY; NOT QUANTUM_SWITCH; NOT QCS-01',
        'basis_id':basis['basis_id'],
        'selection_sha256':selection,
        'solver':{'name':None,'status':'NOT_RUN',
                  'reason':'Exact analytic primal and dual witnesses; no CVXPY available in execution environment'},
        'diamond_exact':{
            'theta':str(sample['theta']),
            'delta_choi':serialize_matrix(sample['delta']),
            'primal':{'rho':serialize_matrix(sample['rho']),'x':serialize_matrix(sample['x']),
                      'objective':str(primal['objective'])},
            'dual':{'y':serialize_matrix(sample['y']),'mu':str(sample['mu']),
                    'objective':str(dual['objective'])},
            'result':'EXACT_PRIMAL_DUAL_MATCH',
            'half_diamond_optimum':str(primal['objective']),
            'evidence_level':'VERIFIED_EXACT_TOY_SDP'
        },
        'farkas_infeasible':{
            'a_matrices':a,'b':['0','0','1'],'y':['1','1','-2'],
            'adjoint':serialize_matrix(farkas['adjoint']),
            'margin':str(farkas['margin']),
            'evidence_level':'VERIFIED_EXACT_TOY_FARKAS',
            'scope':'PSD cone S_+^2, not QC-CC'
        },
        'four_slot_toy':{
            'strategy':'fixed order B1 A1 B2 A2; comparator (1-theta)T+theta D',
            'verified_rational_pairs':uniform['checked_pairs'],
            'pairs':uniform['pairs'],
            'symbolic_witness':'For any CPTP A,B, Y=theta J_T; Y-Delta=theta J_D >=0; Tr_out(Y)=theta I',
            'uniform_delta_upper':str(sample['theta']),
            'sampled_pair_coverage':'25 exact rational examples, not the 1225 A5 pairs',
            'evidence_level':'PROVEN_MATH_PLUS_EXACT_TOY_CHECKS'
        },
        'interpolation':{
            'condition':'Same deterministic four-slot process, both repeated-channel basis expansions; eta,lambda<1',
            'kappa_upper_per_box':'63',
            'finite_basis_error_upper':str(sample['theta']),
            'universal_upper':str(uniform_interpolation_bound(sample['theta'])),
            'tighter_direct_toy_bound':str(sample['theta']),
            'status':'CONDITIONAL_ON_VERIFIED_SPRINT2_KAPPA_AND_UNIFORM_FINITE_ERROR',
            'not_a_qcs01_result':True,
        },
        'source_sha256':{p:sha(p) for p in [
            'src/qclab/certification.py','src/qclab/sdp_optional.py',
            'scripts/run_sprint3.py','scripts/verify_sprint3_certificate.py',
            'evidence/basis-35-manifest.json','evidence/kappa0-rigorous-bound.json']}
    }
    return report

if __name__=='__main__':
    out=ROOT/'evidence/sprint3-exact-certificate.json'
    out.write_text(json.dumps(build(),indent=2,ensure_ascii=False,sort_keys=True)+'\n')
    print(json.dumps({'file':str(out.relative_to(ROOT)),
                      'diamond_exact':'3/40000','farkas_margin':'-2',
                      'conditional_universal_upper':'3969/10000',
                      'solver':'NOT_RUN'},indent=2))
