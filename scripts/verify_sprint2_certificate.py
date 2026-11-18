#!/usr/bin/env python3
"""Independently verify serialized Sprint 2 proof; no SciPy, CVXPY or solver."""
from __future__ import annotations
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.exact import Q5, ZERO, ONE, rotations_icosahedron, two_copy_coordinates
from qclab.certificates import determinant_mod
from qclab.basis import (
    q5_real_upper, sqrt_upper, selection_sha256, SQRT5_LOWER, SQRT5_UPPER,
)

def read(name):
    return json.loads((ROOT/'evidence'/name).read_text())

def q5(raw):
    return Q5(Fraction(raw[0]),Fraction(raw[1]))

def verify():
    manifest=read('basis-35-manifest.json')
    cert=read('basis-35-exact-certificate.json')
    kappa=read('kappa0-rigorous-bound.json')
    rotations=rotations_icosahedron()
    indices=cert['column_indices_zero_based']
    rows=cert['row_indices_zero_based']
    if manifest['rotation_indices_zero_based_ordered']!=indices:
        raise AssertionError('Manifest indices differ')
    expected_sha=selection_sha256(rotations,indices)
    if not (expected_sha==manifest['selection_sha256']==cert['selection_sha256']==kappa['selection_sha256']):
        raise AssertionError('Selection SHA256 mismatch')
    if not (len(indices)==len(rows)==35 and len(set(indices))==len(set(rows))==35):
        raise AssertionError('Not a 35x35 independent minor selection')
    all_columns=[two_copy_coordinates(g,eta=0) for g in rotations]
    denoms={s.denominator for c in all_columns for q in c for s in (q.a,q.b)}
    from math import gcd
    for minor in cert['minors']:
        p=int(minor['field'][2:]); root=minor['sqrt5_root_mod_p']
        if any(gcd(d,p)!=1 for d in denoms) or not minor['denominators_coprime_to_p']:
            raise AssertionError('Modular denominator validation failed')
        actual=determinant_mod(all_columns,minor['row_indices'],minor['column_indices'],p,root)
        if actual!=minor['minor_determinant_mod_p'] or not actual:
            raise AssertionError('Nonzero minor certificate invalid')
    T=[[q5(z) for z in row] for row in cert['transform_Q_sqrt5_rows']]
    if len(T)!=35 or any(len(row)!=60 for row in T):
        raise AssertionError('Invalid transform dimensions')
    # Crucially, direct exact verification is independent of the inversion algorithm.
    for g in range(60):
        for axis in range(100):
            reconstructed=sum(all_columns[indices[i]][axis]*T[i][g] for i in range(35))
            if reconstructed!=all_columns[g][axis]:
                raise AssertionError(f'Wrong exact reconstruction on {g=} {axis=}')
    if not (SQRT5_LOWER**2<5<SQRT5_UPPER**2):
        raise AssertionError('Bad algebraic-number enclosure')
    squares=[sum(x*x for x in row) for row in T]
    if [x.serial() for x in squares]!=kappa['row_norm_squares_Q5']:
        raise AssertionError('Row norm sums do not match')
    row_upper=[sqrt_upper(q5_real_upper(x)) for x in squares]
    prefix=sqrt_upper(Fraction(35,60))
    bound=prefix*sum(row_upper)
    if bound!=Fraction(kappa['rigorous_kappa0_upper_rational']):
        raise AssertionError('Rigorous bound changed')
    if kappa['rigorous_kappa0_integer_upper']*bound.denominator<bound.numerator:
        raise AssertionError('Unproven integer bound')
    return {'rank':35,'selection_sha256':expected_sha,'verified_modular_minors':2,
            'exact_reconstruction_checks':60*100,
            'rational_kappa0_upper':str(bound),
            'integer_kappa0_upper':kappa['rigorous_kappa0_integer_upper'],
            'status':'INDEPENDENT_ALGORITHM_LOCAL_VERIFICATION; NO_EXTERNAL_PEER_REVIEW'}

if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
