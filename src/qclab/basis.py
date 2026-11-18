"""Certified finite icosahedral basis for two repeated qubit-channel queries.

Exactly 35 of 60 rotation samples are selected using frozen zero-based indices.
Proofs use Q(sqrt(5)) arithmetic plus two modular nonzero minors. The
continuous SO(3) reconstruction bound uses the group Peter--Weyl frame;
it is an analytic bound, not a sampling-based estimate of the supremum.

No quantum-switch simulator or SDP is implemented here.
"""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from math import isqrt
import json
import numpy as np

from .exact import (
    ONE, ZERO, Q5, q5_to_mod, rotations_icosahedron,
    two_copy_coordinates, pivot_columns_mod, matrix_serial,
)
from .certificates import certify_rank, pivot_rows_mod

BASIS_ID = 'QCL-A5-BASIS-35-v1'
COORDINATE_ORDER = 'row-major outer([1,R_00,...,R_22],[1,R_00,...,R_22])'
# Frobenius/QR-pivot candidate at eta=0, subsequently checked by exact
# arithmetic. The list is frozen: future library upgrades cannot reselect it.
FROZEN_SELECTION = (
    0, 1, 3, 6, 8, 9, 13, 15, 16, 19, 20, 21,
    23, 26, 27, 28, 29, 30, 31, 32, 33, 38, 40, 41,
    42, 44, 45, 46, 48, 51, 52, 53, 57, 58, 59,
)

# Strict rational enclosures of sqrt(5), independently checked using squares.
SQRT5_LOWER = Fraction(2236067977, 10**9)
SQRT5_UPPER = Fraction(2236067978, 10**9)


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(',', ':'))


def rotation_order_sha256(rotations) -> str:
    return sha256(canonical_json([matrix_serial(m) for m in rotations]).encode('utf-8')).hexdigest()


def selection_manifest(rotations, indices=FROZEN_SELECTION) -> dict:
    indices = list(indices)
    if len(indices) != 35 or len(set(indices)) != 35 or any(not 0 <= i < 60 for i in indices):
        raise ValueError('Selection must have exactly 35 distinct valid zero-based indices')
    return {
        'basis_id': BASIS_ID,
        'selection_algorithm': 'frozen RRQR candidate, independently exact-certified',
        'rotation_order_sha256': rotation_order_sha256(rotations),
        'coordinate_order': COORDINATE_ORDER,
        'rotation_indices_zero_based_ordered': indices,
    }


def selection_sha256(rotations, indices=FROZEN_SELECTION) -> str:
    return sha256(canonical_json(selection_manifest(rotations, indices)).encode('utf-8')).hexdigest()


def exact_gaussian_pivots(columns: list[tuple[Q5, ...]]) -> list[int]:
    """Independent zero-tested Gaussian elimination over Q(sqrt(5))."""
    if not columns:
        return []
    nrows = len(columns[0])
    ncols = len(columns)
    if any(len(c) != nrows for c in columns):
        raise ValueError('Inconsistent coordinate lengths')
    a = [[columns[j][i] for j in range(ncols)] for i in range(nrows)]
    pivot_cols = []
    rank = 0
    for col in range(ncols):
        target = next((r for r in range(rank, nrows) if a[r][col] != ZERO), None)
        if target is None:
            continue
        a[rank], a[target] = a[target], a[rank]
        divisor = a[rank][col]
        for row in range(rank + 1, nrows):
            if a[row][col] == ZERO:
                continue
            factor = a[row][col] / divisor
            for j in range(col + 1, ncols):
                a[row][j] -= factor * a[rank][j]
            a[row][col] = ZERO
        pivot_cols.append(col)
        rank += 1
        if rank == nrows:
            break
    return pivot_cols


def invert_exact(matrix: list[list[Q5]]) -> list[list[Q5]]:
    """Gauss--Jordan inverse; uses only Q5 exact fractions."""
    n = len(matrix)
    if n == 0 or any(len(row) != n for row in matrix):
        raise ValueError('Expected square nonempty Q5 matrix')
    aug = [list(row) + [ONE if i == j else ZERO for j in range(n)]
           for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if aug[r][col] != ZERO), None)
        if pivot is None:
            raise ValueError('Matrix singular in Q(sqrt5)')
        aug[col], aug[pivot] = aug[pivot], aug[col]
        divisor = aug[col][col]
        aug[col] = [entry / divisor for entry in aug[col]]
        for row in range(n):
            if row == col or aug[row][col] == ZERO:
                continue
            factor = aug[row][col]
            aug[row] = [x - factor*y for x, y in zip(aug[row], aug[col])]
    return [row[n:] for row in aug]


def exact_basis_data(rotations=None, indices=FROZEN_SELECTION) -> dict:
    """Return complete exact 35-by-60 reconstruction and minor certificates.

    Verifies every one of the 100 coordinates of all 60 rotations, not merely
    the chosen 35 pivot rows. A nonzero minor over F_p implies nonzero over
    Q(sqrt5) only after denominator-coprimality checks (performed here).
    """
    rotations = rotations if rotations is not None else rotations_icosahedron()
    if len(rotations) != 60:
        raise ValueError('Expected 60 rotations')
    indices = list(selection_manifest(rotations, indices)['rotation_indices_zero_based_ordered'])
    columns = [two_copy_coordinates(g, eta=0) for g in rotations]
    selected_rows = pivot_rows_mod(columns, indices, p=101, root=45)
    if len(selected_rows) != 35:
        raise ValueError('Selected rotations are dependent modulo 101')
    denoms = sorted({component.denominator for col in columns for q in col
                     for component in (q.a, q.b)})
    from math import gcd
    certificates = []
    for p, root in [(11, 4), (101, 45)]:
        if any(gcd(den, p) != 1 for den in denoms):
            raise ValueError('Noninvertible denominator mod prime')
        cert = certify_rank(columns, indices, p=p, root=root)
        if not cert['nonzero_minor'] or len(cert['row_indices']) != 35:
            raise ValueError(f'No nonzero 35-minor in F_{p}')
        cert['denominators_coprime_to_p'] = True
        cert['entry_denominators'] = denoms
        certificates.append(cert)
    chosen = [[columns[j][row] for j in indices] for row in selected_rows]
    inverse = invert_exact(chosen)
    for i in range(35):
        for j in range(35):
            if sum(inverse[i][k]*chosen[k][j] for k in range(35)) != (ONE if i == j else ZERO):
                raise AssertionError('Exact inverse verification failed')
    transform = [[sum(inverse[i][k] * columns[g][selected_rows[k]] for k in range(35))
                  for g in range(60)] for i in range(35)]
    for g in range(60):
        for row in range(100):
            actual = sum(columns[indices[i]][row]*transform[i][g] for i in range(35))
            if actual != columns[g][row]:
                raise AssertionError(f'Exact 35-basis reconstruction failed: g={g}, row={row}')
    return {
        'rotations': rotations,
        'selection': indices,
        'selection_sha256': selection_sha256(rotations, indices),
        'row_indices': selected_rows,
        'certificates': certificates,
        'transform': transform,
        'entry_denominators': denoms,
    }


def q5_real_upper(q: Q5) -> Fraction:
    """Rigorous rational upper bound of a+b*sqrt(5), including b<0."""
    assert SQRT5_LOWER**2 < 5 < SQRT5_UPPER**2
    return q.a + q.b*(SQRT5_UPPER if q.b >= 0 else SQRT5_LOWER)


def sqrt_upper(value: Fraction, *, scale: int = 10**9) -> Fraction:
    """Rigorous ceil of sqrt(value) to 1/scale using integer arithmetic."""
    if value < 0:
        raise ValueError('Negative radicand')
    if value == 0:
        return Fraction(0)
    low = isqrt(value.numerator * scale * scale // value.denominator)
    return Fraction(low + 1, scale)


def rigorous_kappa_bound(transform: list[list[Q5]]) -> dict:
    """Certify kappa_0 <= sqrt(35/60) sum_i sqrt(sum_g T[i,g]^2).

    Proof: group spin-0/1/2 coefficient interpolation has ||c(U)||_2^2
    exactly 35/60 for every U in SO(3).  Coordinates alpha(U)=T c(U)
    and Cauchy--Schwarz bound each row. All radicands are represented in
    Q(sqrt5), then bounded above by rational intervals (no float proof).
    """
    if len(transform) != 35 or any(len(row) != 60 for row in transform):
        raise ValueError('Expected 35x60 exact transform')
    row_squares = [sum(x*x for x in row) for row in transform]
    upper_squares = [q5_real_upper(x) for x in row_squares]
    if any(x < 0 for x in upper_squares):
        raise AssertionError('Row norm upper bound negative')
    row_norm_upper = [sqrt_upper(x) for x in upper_squares]
    frame_norm_upper = sqrt_upper(Fraction(35, 60))
    exact_rational_upper = frame_norm_upper * sum(row_norm_upper)
    integer_ceiling = (exact_rational_upper.numerator + exact_rational_upper.denominator - 1) // exact_rational_upper.denominator
    return {
        'method': 'A5 Schur orthogonality + Cauchy-Schwarz, rational enclosures',
        'group_coefficient_l2_squared': '7/12',  # 35/60
        'sqrt5_lower': str(SQRT5_LOWER),
        'sqrt5_upper': str(SQRT5_UPPER),
        'row_norm_squares_Q5': [x.serial() for x in row_squares],
        'row_norm_upper_rational': [str(x) for x in row_norm_upper],
        'frame_norm_upper_rational': str(frame_norm_upper),
        'rigorous_kappa0_upper_rational': str(exact_rational_upper),
        'rigorous_kappa0_integer_upper': int(integer_ceiling),
        'valid_for_eta': '0<=eta<1 for this frozen selection; at eta=1 rank collapses',
        'evidence_level': 'PROVEN_MATH',
        'limitations': 'upper bound only, not exact optimum; may be loose',
    }


def group_frame_coefficients(rotation: np.ndarray, group: list[np.ndarray]) -> np.ndarray:
    """Full 60-sample interpolation via the spin 0,1,2 character kernel."""
    r = np.asarray(rotation, dtype=float)
    if r.shape != (3, 3) or not np.all(np.isfinite(r)):
        raise ValueError('Rotation must be a finite 3x3 real matrix')
    if not np.allclose(r.T@r, np.eye(3), atol=1e-8) or not np.isclose(np.linalg.det(r), 1, atol=1e-8):
        raise ValueError('Expected proper orthogonal matrix in SO(3)')
    if len(group) != 60:
        raise ValueError('Expected all 60 rotations')
    c = []
    for g in group:
        relative = g.T@r
        chi1 = float(np.trace(relative))
        chi2 = (chi1*chi1 + float(np.trace(relative@relative)))/2 - 1
        c.append((1 + 3*chi1 + 5*chi2)/60)
    return np.array(c, dtype=float)


def q5_matrix_float(matrix) -> np.ndarray:
    return np.array([[float(x.a) + float(x.b)*np.sqrt(5) for x in row] for row in matrix], dtype=float)


def independent_rotation_coefficients(rotation: np.ndarray, rotations, transform) -> np.ndarray:
    mats = [q5_matrix_float(m) for m in rotations]
    c = group_frame_coefficients(rotation, mats)
    return q5_matrix_float(transform) @ c


def conditioner(rotations, indices, eta) -> dict:
    mat = np.array([[float(q.a)+float(q.b)*np.sqrt(5)
                     for q in two_copy_coordinates(rotations[i], eta=Fraction(str(eta)))]
                    for i in indices], dtype=float).T
    singular = np.linalg.svd(mat, compute_uv=False)
    return {
        'eta': float(eta),
        'condition_number': float(singular[0]/singular[-1]),
        'smallest_singular': float(singular[-1]),
        'rank_relative_1e-10': int(np.count_nonzero(singular > singular[0]*1e-10)),
    }
