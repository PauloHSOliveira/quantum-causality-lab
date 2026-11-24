"""S4.27 regression fixtures for the analytic channel-exchange theorem.

These finite numerical tests check conventions, not universal feasibility.
"""
import numpy as np
import pytest

from qclab.qcs01_fo4_preflight import ORDER_TYPES, bind_repeated_chois
from qclab.qcs01_su2_covariance import su2, noisy_unitary_choi, switch_choi
from qclab.qcs01_su2_reduced import link_kernel, link_forward
from qclab.qcs01_su2_fo4_causal import paths, causal_map

SWAP = str.maketrans("AB", "BA")
# C.in,T.in,C.out,T.out: flip the two control bits, not target bits.
P16 = np.arange(16) ^ 10


@pytest.mark.parametrize("order", ORDER_TYPES)
def test_channel_relabel_preserves_physical_slots(order):
    a = noisy_unitary_choi(su2([1, 2, 3, 4]), .2)
    b = noisy_unitary_choi(su2([4, -1, 2, 3]), .7)
    exchanged = order.translate(SWAP)
    assert exchanged in ORDER_TYPES
    assert exchanged.translate(SWAP) == order
    for x, y in zip(bind_repeated_chois(order, a, b),
                    bind_repeated_chois(exchanged, b, a)):
        assert np.array_equal(x, y)


@pytest.mark.parametrize("eta,lam", [(0, 0), (.5, .5), (.2, .7), (0, 1), (1, 1)])
def test_switch_control_conjugation(eta, lam):
    rng = np.random.default_rng(427)
    for _ in range(5):
        a, b = su2(rng.normal(size=4)), su2(rng.normal(size=4))
        j = switch_choi(a, b, eta, lam)
        exchanged = switch_choi(b, a, lam, eta)
        np.testing.assert_allclose(exchanged, j[np.ix_(P16, P16)],
                                   atol=2e-12, rtol=0)


def _control_flip(blocks, n, controls):
    """Flip every retained external control in control-major reduced layout."""
    out = {}
    for j, x in blocks.items():
        m = len(paths(n)[j])
        p = np.arange(len(x)).reshape(2**controls, m)[::-1].ravel()
        out[j] = x[np.ix_(p, p)]
    return out


@pytest.mark.parametrize("nslots", [1, 2, 4])
def test_reduced_causal_map_control_equivariance(nslots):
    rng = np.random.default_rng(427+nslots)
    n = 2*nslots+2
    blocks = {}
    for j, p in paths(n).items():
        d = 4*len(p)
        x = rng.normal(size=(d,d)) + 1j*rng.normal(size=(d,d))
        # Generic Hermitian matrices test the whole linear map.
        blocks[j] = (x+x.conj().T)/2
    transformed = causal_map(_control_flip(blocks,n,2), n_slots=nslots)
    original = causal_map(blocks, n_slots=nslots)
    for k, (a,b) in enumerate(zip(transformed, original)):
        expected = _control_flip(b, 2*k+1, 1)
        for j in a:
            np.testing.assert_allclose(a[j], expected[j], rtol=0, atol=2e-11)


def test_reduced_link_control_equivariance():
    # A small two-slot regression; no allocation of a dense CT4 comb.
    rng = np.random.default_rng(428)
    slots = (noisy_unitary_choi(su2([1,2,3,4]), .5),
             noisy_unitary_choi(su2([4,3,2,1]), .5))
    blocks = {}
    for j, p in paths(6).items():
        d = 4*len(p)
        x = rng.normal(size=(d,d)) + 1j*rng.normal(size=(d,d))
        blocks[j//2] = (x+x.conj().T)/2
    flipped = {j//2:x for j,x in _control_flip(
        {2*j:x for j,x in blocks.items()},6,2).items()}
    kernels = link_kernel(slots,n_slots=2)
    y = link_forward(blocks,kernels,n_slots=2)
    z = link_forward(flipped,kernels,n_slots=2)
    np.testing.assert_allclose(z, y[np.ix_(P16,P16)], rtol=0, atol=2e-11)
