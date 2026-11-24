"""S4.19: exact-equality basis gate for QCS-01, not approximate finite minimax.

The frozen 35 A5 rotation samples span the doubled noisy-channel
representation (35-dimensional for eta<1), as independently certified in
Sprint 2 over Q(sqrt(5)). Therefore a linear four-slot comb agrees with a
bilinear switch for *all* unitary channels iff it agrees on all 35x35
samples, conditional on preserving the exact source certificate.

No numerical singular-value threshold is accepted as an exact certificate.
"""
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
from .qcs01_su2_covariance import switch_choi, noisy_unitary_choi
from .qcs01_switch_fo4 import rotation_to_su2

SCHEMA='QCL-S4-19-EXACT-BASIS-EQUALITY-1'
BASIS_ID='QCL-A5-BASIS-35-v1'
EXPECTED_SELECTION_SHA='87b029c74932768dc4fdaff8a8ceaf6f63e9da42bac8d32691b35572a9d6cd60'


def one_copy_from_two_copies(two_copies):
    """Recover J from J⊗J for any TP qubit Choi (Tr J=2).

    This is a *linear* map on all 16x16 inputs; the property of matching
    J is asserted only on the repeated-channel product J⊗J.
    """
    two=np.asarray(two_copies,complex)
    if two.shape!=(16,16) or not np.isfinite(two).all():
        raise ValueError('Expected finite doubled 16x16 Choi matrix')
    return np.einsum('iaja->ij',two.reshape(4,4,4,4),optimize=True)/2


def switch_bilinear_chois(ja,jb):
    """Kraus-representation-independent switch Choi, bilinear in JA, JB.

    P/F each have control and target dimensions 2x2. Control 0 is B∘A,
    control 1 is A∘B. Choi uses input⊗output ordering.
    """
    a,b=np.asarray(ja,complex),np.asarray(jb,complex)
    if a.shape!=(4,4) or b.shape!=(4,4) or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('Expected two finite 4x4 channel Choi matrices')
    a4,b4=a.reshape(2,2,2,2),b.reshape(2,2,2,2)
    # Result axes: Ptarget row, Ftarget row, Ptarget col, Ftarget col
    aa=np.einsum('itju,toup->iojp',a4,b4,optimize=True)
    bb=np.einsum('itju,toup->iojp',b4,a4,optimize=True)
    ab=np.einsum('itup,toju->iojp',a4,b4,optimize=True)
    ba=np.einsum('toju,itup->iojp',a4,b4,optimize=True)
    tensor=np.zeros((2,2,2,2,2,2,2,2),complex)
    for c,d,block in ((0,0,aa),(1,1,bb),(0,1,ab),(1,0,ba)):
        tensor[c,:,c,:,d,:,d,:]=block
    return tensor.reshape(16,16)


def switch_from_double_copy(two_a,two_b):
    """Target's unique linear extension on the span of JA⊗JA, JB⊗JB."""
    return switch_bilinear_chois(one_copy_from_two_copies(two_a),one_copy_from_two_copies(two_b))


def exact_basis_gate(repo_root, *,recompute_exact=False):
    """Ground frozen basis provenance and optionally recompute exact Q5 proof.

    Recompute the exact 35x35 minor and full 60-element reconstruction
    if recompute_exact=True. Without it, records the existing certificate
    as a dependency, not a new independent proof.
    """
    root=Path(repo_root).resolve()
    from .qcs01_fo4_preflight import validated_basis_manifest
    from .basis import exact_basis_data,selection_sha256
    from .exact import rotations_icosahedron
    manifest=validated_basis_manifest(root/'evidence/basis-35-manifest.json')
    cert=json.loads((root/'evidence/basis-35-exact-certificate.json').read_text())
    if (manifest['basis_id']!=BASIS_ID or manifest['selection_sha256']!=EXPECTED_SELECTION_SHA or
        cert.get('basis_id')!=BASIS_ID or cert.get('selection_sha256')!=EXPECTED_SELECTION_SHA or
        cert.get('column_indices_zero_based')!=manifest['selection_indices']):
        raise ValueError('Frozen exact basis certificate mismatch')
    if not all(isinstance(c,dict) and c.get('nonzero_minor') is True
               and len(c.get('row_indices',[]))==35 for c in cert.get('minors',[])):
        raise ValueError('Missing exact modular minor evidence')
    rotations=rotations_icosahedron()
    if selection_sha256(rotations,manifest['selection_indices'])!=EXPECTED_SELECTION_SHA:
        raise ValueError('Recomputed A5 selection hash differs from frozen source')
    if recompute_exact:
        exact=exact_basis_data(rotations,manifest['selection_indices'])
        if (exact['selection_sha256']!=EXPECTED_SELECTION_SHA or
            len(exact['certificates'])<2 or
            any(not c['nonzero_minor'] for c in exact['certificates'])):
            raise ValueError('Exact Q5 rank proof recomputation failed')
    return {'schema_version':SCHEMA,'basis_id':BASIS_ID,
            'selection_sha256':EXPECTED_SELECTION_SHA,
            'n_rotations':35,'pairs':1225,
            'exact_certificate_recomputed':bool(recompute_exact),
            'exact_certificate_record_present':True,
            'continuous_equality_reduction':
                'APPLIES_TO_EXACT_EQUATIONS_FOR_TP_NOISY_UNITARIES_ETA_LAMBDA_LT_1',
            'approximate_finite_grid_invariance':'NOT_ESTABLISHED',
            'fo_feasibility':'UNKNOWN','qcs01_status':'UNKNOWN'}


def frozen_unitaries(repo_root):
    """Return the existing 35 certified A5 rotations lifted to SU(2)."""
    root=Path(repo_root).resolve()
    from .qcs01_fo4_preflight import validated_basis_manifest
    from .basis import q5_matrix_float,selection_sha256
    from .exact import rotations_icosahedron
    data=validated_basis_manifest(root/'evidence/basis-35-manifest.json')
    rotations=rotations_icosahedron()
    if selection_sha256(rotations,data['selection_indices'])!=EXPECTED_SELECTION_SHA:
        raise ValueError('Frozen A5 rotation order/selection does not match')
    return tuple(rotation_to_su2(q5_matrix_float(rotations[i])) for i in data['selection_indices'])
