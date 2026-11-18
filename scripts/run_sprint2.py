#!/usr/bin/env python3
"""Sprint 2 exact 35-basis audit + numeric diagnostics. No QCS-01 SDP."""
from __future__ import annotations
import hashlib
import json
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from qclab.basis import (
    BASIS_ID, COORDINATE_ORDER, FROZEN_SELECTION,
    canonical_json, conditioner, exact_basis_data, exact_gaussian_pivots,
    rigorous_kappa_bound, selection_manifest,
)
from qclab.exact import rotations_icosahedron, pivot_columns_mod, two_copy_coordinates


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    evidence = ROOT / 'evidence'
    evidence.mkdir(exist_ok=True)
    rotations = rotations_icosahedron()
    columns = [two_copy_coordinates(r, eta=0) for r in rotations]
    mod_selection = pivot_columns_mod(columns, 101, 45)
    exact_selection = exact_gaussian_pivots(columns)
    if mod_selection != exact_selection or len(exact_selection) != 35:
        raise AssertionError('Exact and modular greedy pivots disagree')
    canonical = exact_basis_data(rotations)
    bound = rigorous_kappa_bound(canonical['transform'])
    manifest = selection_manifest(rotations)
    manifest.update({
        'selection_sha256': canonical['selection_sha256'],
        'index_base': 0,
        'rank': 35,
        'field': 'Q(sqrt5)',
        'frozen_selection_is_modular_greedy': list(FROZEN_SELECTION) == mod_selection,
        'basis_matrix_shape': [100, 35],
        'source': 'deterministic frozen RRQR candidate, exact 35x35 minor and inverse',
        'validation': ['F_11 and F_101 nonzero minors', 'exact 35x60 reconstruction of all 100 coordinates'],
        'scope': 'two repeated copies of an identical noisy qubit unitary; eta<1',
    })
    (evidence/'basis-35-manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')
    exact = {
        'basis_id': BASIS_ID,
        'selection_sha256': canonical['selection_sha256'],
        'row_indices_zero_based': canonical['row_indices'],
        'column_indices_zero_based': canonical['selection'],
        'transform_shape': [35, 60],
        'transform_Q_sqrt5_rows': [[q.serial() for q in row] for row in canonical['transform']],
        'minors': canonical['certificates'],
        'entry_denominators': canonical['entry_denominators'],
        'verification': 'exact T[:,:35] equals identity on basis and V_all = V_basis @ T for all 100 coordinates',
    }
    (evidence/'basis-35-exact-certificate.json').write_text(json.dumps(exact, indent=2, sort_keys=True)+'\n')
    (evidence/'kappa0-rigorous-bound.json').write_text(json.dumps({
        'basis_id': BASIS_ID,
        'selection_sha256': canonical['selection_sha256'],
        **bound,
    },indent=2,sort_keys=True)+'\n')
    comparison={
        name:[conditioner(rotations, index, eta) for eta in (0, .5, .9, .99)]
        for name,index in [('exact_lexicographic',exact_selection), ('modular_greedy',mod_selection),
                           ('frozen_rrqr',FROZEN_SELECTION)]
    }
    try:
        from scipy.linalg import qr
        a=np.array([[float(q.a)+float(q.b)*np.sqrt(5) for q in column] for column in columns]).T
        _,_,p=qr(a,pivoting=True,mode='economic')
        comparison['fresh_rrqr_candidate_indices'] = sorted(map(int,p[:35]))
        comparison['fresh_rrqr_matches_frozen'] = comparison['fresh_rrqr_candidate_indices'] == list(FROZEN_SELECTION)
    except ImportError:
        comparison['fresh_rrqr_candidate_indices'] = None
        comparison['fresh_rrqr_matches_frozen'] = None
    (evidence/'sprint2-conditioning.json').write_text(json.dumps(comparison,indent=2,sort_keys=True)+'\n')
    audit = {
        'project':'Quantum Causality Lab',
        'sprint':2,
        'version':'0.2.0a1',
        'conventions_id':'QCL-MATH-001/v0.2.1',
        'basis_id': BASIS_ID,
        'evidence_level':'PROVEN_MATH for exact rank/reconstruction and rational kappa upper; NUMERICAL_ESTIMATE for conditioning',
        'selection_sha256':canonical['selection_sha256'],
        'rank':{'verified':35,'proof':'Exact Q(sqrt5) inverse/reconstruction and 2 independent nonzero mod-p minors; upper bound spin0/1/2'},
        'exact_lexicographic_pivots_match_modular': exact_selection==mod_selection,
        'canonical_basis_better_conditioned_eta0':comparison['frozen_rrqr'][0]['condition_number'] < comparison['modular_greedy'][0]['condition_number'],
        'kappa0_integer_upper':bound['rigorous_kappa0_integer_upper'],
        'kappa0_rational_upper':bound['rigorous_kappa0_upper_rational'],
        'noise_invariance':'same selection and alpha(U) for eta<1 by invertible L_t tensor square; eta=1 excluded',
        'conditional_approximation':'epsilon_universal <= 63*63*delta if both noise parameters <1 and both use this basis',
        'scope_limits':['Not an optimum kappa0, conservative upper bound only',
                        'No universal lower bound, impossibility, or QCS-01 SDP',
                        'No MATLAB reference equivalence or full QC-CC Proposition 5',
                        'No independent external review of certificate'],
        'artifact_sha256':{f.name:sha256(f) for f in [evidence/'basis-35-manifest.json',
                            evidence/'basis-35-exact-certificate.json',evidence/'kappa0-rigorous-bound.json',
                            evidence/'sprint2-conditioning.json']},
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p) for p in sorted((ROOT/'src/qclab').glob('*.py'))},
    }
    (evidence/'sprint2-audit.json').write_text(json.dumps(audit,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'basis_id':BASIS_ID,
                      'selection_sha256':canonical['selection_sha256'],
                      'exact_rank':35,
                      'kappa0_rigorous_upper':str(bound['rigorous_kappa0_upper_rational']),
                      'kappa0_integer_upper':bound['rigorous_kappa0_integer_upper'],
                      'conditioning_eta0':{k:v[0]['condition_number'] for k,v in comparison.items() if isinstance(v,list) and v and isinstance(v[0],dict)},
                      'certificates':[c['field'] for c in canonical['certificates']],
                      'audit_sha256':sha256(evidence/'sprint2-audit.json')}, indent=2))

if __name__=='__main__':
    main()
