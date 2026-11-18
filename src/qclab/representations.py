"""Pauli-transfer, Bloch and canonical Hermitian coordinates for M0/Sprint 1.

Pauli-transfer convention: PTM[i,j] = Tr(P_i E(P_j))/2, ordered (I,X,Y,Z).
A qubit density is (I + r.XYZ)/2. This also handles non-unital channels.
"""
from __future__ import annotations
from math import cos, sin
import numpy as np
from .channels import Choi, PAULI, apply_choi, is_cptp


def pauli_transfer_matrix(channel: Choi) -> np.ndarray:
    """Qubit-to-qubit only, ordered (I,X,Y,Z); not a qutrit PTM."""
    if not isinstance(channel, Choi) or channel.d_in != 2 or channel.d_out != 2:
        raise ValueError('Pauli transfer requires a labeled qubit-to-qubit Choi operator')
    result = np.array([[np.trace(Pi @ apply_choi(channel, Pj)) / 2
                        for Pj in PAULI] for Pi in PAULI])
    if np.max(np.abs(result.imag)) > 1e-10:
        raise ValueError('Pauli transfer matrix must be real for Hermiticity-preserving maps')
    return result.real


def density_from_bloch(vector: np.ndarray, *, tol: float = 1e-10) -> np.ndarray:
    r = np.asarray(vector, dtype=float)
    if r.shape != (3,) or not np.all(np.isfinite(r)):
        raise ValueError('Bloch vector must contain three finite real coordinates')
    if np.linalg.norm(r) > 1 + tol:
        raise ValueError('Bloch vector outside physical unit ball')
    return (PAULI[0] + sum(r[i] * PAULI[i+1] for i in range(3))) / 2


def bloch_from_density(rho: np.ndarray, *, tol: float = 1e-9) -> np.ndarray:
    rho = np.asarray(rho, dtype=np.complex128)
    if rho.shape != (2, 2) or not np.all(np.isfinite(rho)):
        raise ValueError('Expected a finite 2x2 density matrix')
    if not np.allclose(rho, rho.conj().T, atol=tol, rtol=0):
        raise ValueError('Density matrix must be Hermitian')
    if not np.isclose(np.trace(rho), 1, atol=tol, rtol=0):
        raise ValueError('Density matrix must have trace 1')
    if np.linalg.eigvalsh(rho).min() < -tol:
        raise ValueError('Density matrix must be positive semidefinite')
    return np.array([np.trace(P @ rho).real for P in PAULI[1:]])


def bloch_action(channel: Choi, vector: np.ndarray) -> np.ndarray:
    if not is_cptp(channel):
        raise ValueError('Bloch action requires a CPTP channel')
    density = density_from_bloch(vector)
    return bloch_from_density(apply_choi(channel, density))


def unitary_from_axis_angle(axis: np.ndarray, angle: float) -> np.ndarray:
    """SU(2) lift U=cos(theta/2) I - i sin(theta/2) n·sigma.

    `angle`/theta is the physical SO(3) Bloch rotation angle in radians,
    NOT the half-angle parameter of SU(2). Global phases do not change PTMs.
    """
    axis = np.asarray(axis, dtype=float)
    if axis.shape != (3,) or not np.all(np.isfinite(axis)) or not np.isfinite(angle):
        raise ValueError('Finite axis and angle required')
    length = np.linalg.norm(axis)
    if length < 1e-14:
        raise ValueError('Rotation axis cannot be zero')
    n = axis / length
    return cos(angle / 2) * PAULI[0] - 1j * sin(angle / 2) * sum(
        n[i] * PAULI[i+1] for i in range(3))


def _hermitian_basis(d: int) -> list[np.ndarray]:
    """Canonical orthonormal Hermitian basis, identity first, deterministic ordering."""
    if not isinstance(d, int) or d < 1:
        raise ValueError('Matrix dimension must be a positive integer')
    basis = [np.eye(d, dtype=np.complex128) / np.sqrt(d)]
    for k in range(1, d):
        diag = np.diag([1.] * k + [-float(k)] + [0.] * (d-k-1))
        basis.append(diag / np.sqrt(k * (k + 1)))
    for i in range(d):
        for j in range(i+1, d):
            sym = np.zeros((d,d), dtype=np.complex128)
            asym = np.zeros((d,d), dtype=np.complex128)
            sym[i,j]=sym[j,i]=1/np.sqrt(2)
            asym[i,j]=-1j/np.sqrt(2)
            asym[j,i]=1j/np.sqrt(2)
            basis.extend([sym, asym])
    assert len(basis)==d*d
    return basis


def matrix_to_hermitian_coordinates(matrix: np.ndarray, *, tol=1e-10) -> np.ndarray:
    matrix = np.asarray(matrix, dtype=np.complex128)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not np.all(np.isfinite(matrix)):
        raise ValueError('Expected a finite square matrix')
    if not np.allclose(matrix, matrix.conj().T, atol=tol, rtol=0):
        raise ValueError('Hermitian coordinates only defined for Hermitian matrices')
    coords = np.array([np.trace(g @ matrix).real for g in _hermitian_basis(matrix.shape[0])])
    return coords


def hermitian_coordinates_to_matrix(coords: np.ndarray) -> np.ndarray:
    coords = np.asarray(coords)
    d = int(round(np.sqrt(coords.size)))
    if coords.ndim != 1 or d*d != coords.size or not np.all(np.isfinite(coords)):
        raise ValueError('Expected a finite vector of perfect-square length')
    if np.max(np.abs(np.imag(coords))) > 1e-12:
        raise ValueError('Hermitian coordinates must be real')
    return sum((float(value.real) * g for value, g in zip(coords, _hermitian_basis(d))),
               np.zeros((d,d), dtype=np.complex128))
