"""QCS-01 four-slot physical fixed-order/switch comparison.

The switch uses ONE call to each noisy channel and preserves control+target.
Every FO process uses two independent physical slots for each channel, linked
only at evaluation. This file does NOT assert FO can realize the switch.
"""
from __future__ import annotations
import numpy as np

from .qcs01_su2_covariance import (
    PAULI, noisy_unitary_choi, su2, switch_choi,
)
from .qcs01_su2_reduced import link_forward, link_kernel
from .qcs01_fo4_preflight import ORDER_TYPES, physical_slots

SCHEMA = 'QCL-S4-17-FO4-SWITCH-LINK-1'
STATUS = 'UNKNOWN'


def rotation_to_su2(rotation):
    """Deterministic SU(2) lift of SO(3); overall sign is irrelevant here.

    Rotation convention: U sigma_j U† = sum_i R[i,j] sigma_i.
    """
    r = np.asarray(rotation, dtype=float)
    if (r.shape != (3, 3) or not np.isfinite(r).all() or
        np.linalg.norm(r.T @ r - np.eye(3), 'fro') > 2e-9 or
        abs(np.linalg.det(r) - 1) > 2e-9):
        raise ValueError('Expected proper orthogonal 3x3 SO(3) matrix')
    t = float(np.trace(r))
    if t > 0:
        s = 2 * np.sqrt(1 + t)
        w, x, y, z = s / 4, (r[2,1] - r[1,2]) / s, (r[0,2] - r[2,0]) / s, (r[1,0] - r[0,1]) / s
    else:
        i = int(np.argmax(np.diag(r)))
        if i == 0:
            s = 2 * np.sqrt(max(0, 1 + r[0,0] - r[1,1] - r[2,2]))
            w, x, y, z = (r[2,1]-r[1,2])/s, s/4, (r[0,1]+r[1,0])/s, (r[0,2]+r[2,0])/s
        elif i == 1:
            s = 2 * np.sqrt(max(0, 1 - r[0,0] + r[1,1] - r[2,2]))
            # Y-dominant quaternion branch: the scalar uses R[0,2]-R[2,0],
            # with y=s/4. Preserve U=wI-i(x X+y Y+z Z) convention.
            w, x, y, z = (r[0,2]-r[2,0])/s, (r[0,1]+r[1,0])/s, s/4, (r[1,2]+r[2,1])/s
        else:
            s = 2 * np.sqrt(max(0, 1 - r[0,0] - r[1,1] + r[2,2]))
            w, x, y, z = (r[1,0]-r[0,1])/s, (r[0,2]+r[2,0])/s, (r[1,2]+r[2,1])/s, s/4
    u = su2([w, x, y, z])
    reconstructed = np.array([
        [np.trace(PAULI[i] @ u @ PAULI[j] @ u.conj().T).real / 2
         for j in range(1,4)] for i in range(1,4)
    ])
    if np.linalg.norm(reconstructed-r,'fro') > 1e-8:
        raise ValueError('SU(2) lift fails SO(3) adjoint convention')
    return u


def ordered_slots(order, a_choi, b_choi):
    """Bind A1=A2 and B1=B2 only after the four physical slots are ordered."""
    if order not in ORDER_TYPES:
        raise ValueError('Invalid FO order')
    a, b = (np.asarray(z, complex) for z in (a_choi, b_choi))
    if any(z.shape != (4,4) or not np.isfinite(z).all() for z in (a,b)):
        raise ValueError('Finite 4x4 channel Chois required')
    return tuple(a if s['type']=='A' else b for s in physical_slots(order))


def physical_pair(a, b, eta, lam):
    """Return two independently specified noisy unitary channel Chois."""
    return noisy_unitary_choi(a, eta), noisy_unitary_choi(b, lam)


def fo4_output(blocks, order, a, b, eta, lam):
    """Link a reduced covariant FO4 comb to four slots, returning 16x16 CT Choi."""
    ja, jb = physical_pair(a,b,eta,lam)
    return link_forward(blocks, link_kernel(ordered_slots(order,ja,jb),n_slots=4),n_slots=4)


def target_switch(a, b, eta, lam):
    return switch_choi(a,b,eta,lam)


def comparison(blocks, order, a, b, eta, lam):
    got = fo4_output(blocks,order,a,b,eta,lam)
    want = target_switch(a,b,eta,lam)
    return {
        'schema_version':SCHEMA,'order':order,'eta':float(eta),'lambda':float(lam),
        'frobenius_residual':float(np.linalg.norm(got-want,'fro')),
        'max_entry_residual':float(np.max(np.abs(got-want))),
        'external_choi_shape':[16,16],
        'solver_executed':False,'qcs01_status':STATUS,
    }
