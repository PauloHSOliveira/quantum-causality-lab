#!/usr/bin/env python3
"""Independent verifier of serialized exact witnesses; no solver calls."""
from __future__ import annotations
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
from qclab.certification import (
 matrix,inner,eye,scale,sub,choi_identity,choi_depolarizing,
 verify_diamond_primal,verify_diamond_dual,verify_farkas_psd,
 uniform_interpolation_bound,choi_real_unitary,compose_choi_rational,
)
ROOT=Path(__file__).resolve().parents[1]


def verify(path):
    doc=json.loads(Path(path).read_text())
    if doc['schema_version']!='QCL-S3-CERT-1' or doc['scope']!='SYNTHETIC_FO_4SLOTS_ONLY; NOT QUANTUM_SWITCH; NOT QCS-01':
        raise AssertionError('Incorrect certificate scope/schema')
    bas=json.loads((ROOT/'evidence/basis-35-manifest.json').read_text())
    kap=json.loads((ROOT/'evidence/kappa0-rigorous-bound.json').read_text())
    if not (doc['selection_sha256']==bas['selection_sha256']==kap['selection_sha256']):
        raise AssertionError('Inconsistent A5 selection identity')
    if not (F(kap['rigorous_kappa0_upper_rational'])<63):
        raise AssertionError('Required Sprint 2 bound not supplied')
    for name,digest in doc['source_sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise AssertionError('Source SHA-256 mismatch: '+name)
    witness=doc['diamond_exact']
    theta=F(witness['theta']); delta=matrix(witness['delta_choi'])
    if delta!=scale(theta,sub(choi_identity(),choi_depolarizing())):
        raise AssertionError('Incorrect physical diamond test case')
    p=verify_diamond_primal(delta,matrix(witness['primal']['rho']),matrix(witness['primal']['x']))
    d=verify_diamond_dual(delta,matrix(witness['dual']['y']),F(witness['dual']['mu']))
    if not (p['valid'] and d['valid'] and p['objective']==d['objective']==F(3,4)*theta):
        raise AssertionError('Exact primal/dual SDP witnesses invalid or nonoptimal')
    if (p['objective']!=F(witness['primal']['objective']) or
        d['objective']!=F(witness['dual']['objective'])):
        raise AssertionError('Declared SDP objective differs')
    f=doc['farkas_infeasible']
    tested=verify_farkas_psd(f['a_matrices'],f['b'],f['y'])
    if (not tested['valid'] or tested['margin']!=F(f['margin']) or
        tested['adjoint']!=matrix(f['adjoint'])):
        raise AssertionError('Farkas infeasibility proof invalid')
    t=doc['four_slot_toy']
    if len(t['pairs'])!=25 or t['verified_rational_pairs']!=25:
        raise AssertionError('Rational witness list incomplete')
    names={'I':choi_real_unitary('I'),'X':choi_real_unitary('X'),
           'Z':choi_real_unitary('Z'),'D':choi_depolarizing()}
    names['noisy-X']=scale(F(1,2),matrix([[names['X'][i][j]+names['D'][i][j]
                                         for j in range(4)] for i in range(4)]))
    seen=set()
    for item in t['pairs']:
        a,b=item['a'],item['b']
        if (a,b) in seen or a not in names or b not in names:
            raise AssertionError('Unexpected or duplicate toy fixture')
        seen.add((a,b))
        target=names[b]
        for box in [names[a],names[b],names[a]]:
            target=compose_choi_rational(target,box)
        td=scale(theta,sub(target,names['D']))
        y=scale(theta,target)
        dual=verify_diamond_dual(td,y,theta)
        if not dual['valid'] or F(item['dual_upper'])!=theta:
            raise AssertionError('One four-slot toy witness invalid')
    interp=doc['interpolation']
    if (interp['not_a_qcs01_result'] is not True or
        F(interp['finite_basis_error_upper'])!=theta or
        F(interp['universal_upper'])!=uniform_interpolation_bound(theta,63,63) or
        F(interp['tighter_direct_toy_bound'])!=theta or
        interp['status']!='CONDITIONAL_ON_VERIFIED_SPRINT2_KAPPA_AND_UNIFORM_FINITE_ERROR'):
        raise AssertionError('Interpolation certification incorrect')
    return {'verified':True,'scope':'exact toy SDP and Farkas; no QCS-01 result',
            'diamond_half_distance':str(p['objective']),
            'farkas_margin':str(tested['margin']),
            'four_slot_pairs_exact':len(seen),
            'conditional_universal_bound':str(interp['universal_upper'])}


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('file',nargs='?',default=str(ROOT/'evidence/sprint3-exact-certificate.json'))
    path=cli.parse_args().file
    try:
        print(json.dumps(verify(path),indent=2))
    except (AssertionError,KeyError,TypeError,ValueError) as exc:
        cli.exit(1,f'CERTIFICATE INVALID: {exc}\n')
