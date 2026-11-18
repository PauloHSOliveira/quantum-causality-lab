"""Known-processing deterministic superchannels; no QC-CC general solver here.

The Stinespring simulation uses a *known* unitary dilation of the second
channel, controlled before/after one black-box use of the first channel.
This construction must never be applied to two independently unknown boxes.
"""
from __future__ import annotations
import numpy as np
from .channels import (
    Choi, choi_from_kraus, kraus_from_choi, link_product, is_cptp,
)


def superchannel_apply(pre: Choi, unknown: Choi, post: Choi) -> Choi:
    """One-slot, memoryless serial superchannel post ∘ unknown ∘ pre."""
    if not (is_cptp(pre) and is_cptp(unknown) and is_cptp(post)):
        raise ValueError('Only deterministic CPTP processing supported')
    if pre.d_out != unknown.d_in or unknown.d_out != post.d_in:
        raise ValueError('Incompatible superchannel processing dimensions')
    first = link_product(pre.relabel('external.in', 'pre.out'),
                         unknown.relabel('pre.out', 'slot.out'), output_label='slot.out')
    return link_product(first, post.relabel('slot.out', 'external.out'), output_label='external.out')


def _stinespring_unitary(kraus: list[np.ndarray]) -> tuple[np.ndarray, int]:
    """Complete the known channel's Stinespring isometry to a finite unitary."""
    if not kraus:
        raise ValueError('Known channel must have Kraus operators')
    d = kraus[0].shape[0]
    if any(k.shape != (d, d) for k in kraus):
        raise ValueError('Known channel must map d to d')
    r = len(kraus)
    v = np.zeros((d*r, d), dtype=np.complex128)
    for j, k in enumerate(kraus):
        for out in range(d):
            v[out*r+j, :] = k[out, :]
    if not np.allclose(v.conj().T @ v, np.eye(d), atol=1e-9):
        raise ValueError('Known channel Kraus operators must be trace preserving')
    full_u, _, _ = np.linalg.svd(v, full_matrices=True)
    comp = full_u[:, d:]
    u = np.zeros((d*r, d*r), dtype=np.complex128)
    input_zero_env = [s*r for s in range(d)]
    other_cols = [j for j in range(d*r) if j not in input_zero_env]
    u[:,input_zero_env] = v
    u[:,other_cols] = comp
    if not np.allclose(u.conj().T @ u, np.eye(d*r), atol=1e-9):
        raise AssertionError('Stinespring unitary completion failed')
    return u, r


def simulate_switch_with_known_channel(unknown: Choi, known: Choi) -> Choi:
    """Exactly switch an unknown CPTP qubit channel with one known CPTP channel.

    Access assumption: coherent control of an implementation of the *known*
    Stinespring dilation, not coherent control of an unknown black box.
    Black-box query budget: unknown=1, known=0 (known is a supplied
    channel description with a coherently controllable unitary dilation).
    There are TWO controlled dilation gates: one placed before unknown on
    branch |1>, and the other after unknown on branch |0>; each path
    activates the dilation once. These known operations are NOT free gates.
    Returns a Choi channel on control⊗target (both input and output dimension 4).
    """
    if not (is_cptp(unknown) and is_cptp(known)):
        raise ValueError('Both channels must be CPTP')
    if not (unknown.d_in == unknown.d_out == known.d_in == known.d_out):
        raise ValueError('Both channels must act on the same finite-dimensional system')
    d = known.d_in
    unknown_k = kraus_from_choi(unknown)
    stine, r = _stinespring_unitary(kraus_from_choi(known))
    p0, p1 = np.diag([1,0]), np.diag([0,1])
    target_env_identity = np.eye(d*r, dtype=np.complex128)
    pre = np.kron(p0, target_env_identity) + np.kron(p1, stine)
    post = np.kron(p0, stine) + np.kron(p1, target_env_identity)
    init_env = np.kron(np.eye(2*d), np.eye(r)[:, [0]])
    out_kraus = []
    for a in unknown_k:
        extended = np.kron(np.eye(2), np.kron(a, np.eye(r)))
        full = post @ extended @ pre @ init_env
        # Contract output environment only at the end to preserve coherence.
        for j in range(r):
            proj = np.kron(np.eye(2*d), np.eye(r)[[j], :])
            out_kraus.append(proj @ full)
    return choi_from_kraus(out_kraus, 'CT.in', 'CT.out')
