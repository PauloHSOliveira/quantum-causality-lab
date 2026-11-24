import numpy as np
import pytest
from qclab.qcs01_su2_covariance import su2,choi_of_kraus,noisy_unitary_choi,switch_choi
from qclab.qcs01_universal_switch_basis import (one_copy_from_two_copies,
    switch_bilinear_chois,switch_from_double_copy)

@pytest.mark.parametrize('eta,lam',[(0.,0.),(.15,.27),(1.,.5),(.7,1.)])
def test_choi_bilinear_matches_independent_kraus_switch(eta,lam):
    a=su2([.1,.2,.3,.4]);b=su2([.7,-.2,.8,.3])
    ja,jb=noisy_unitary_choi(a,eta),noisy_unitary_choi(b,lam)
    via_ch= switch_bilinear_chois(ja,jb)
    via_kraus=switch_choi(a,b,eta,lam)
    assert np.linalg.norm(via_ch-via_kraus,'fro') < 1e-10
    assert np.linalg.norm(via_ch-via_ch.conj().T,'fro')<1e-10
    assert abs(np.trace(via_ch)-4)<1e-10
    assert np.linalg.eigvalsh(via_ch).min()>-1e-10
    via_duplicate=switch_from_double_copy(np.kron(ja,ja),np.kron(jb,jb))
    assert np.linalg.norm(via_duplicate-via_ch,'fro')<1e-10


def test_linear_recovery_from_doubled_channel():
    a=noisy_unitary_choi(su2([.1,.3,.2,.5]),.3)
    assert np.linalg.norm(one_copy_from_two_copies(np.kron(a,a))-a)<1e-12
    z=np.random.default_rng(41).normal(size=(16,16))
    assert np.allclose(one_copy_from_two_copies(2*z),2*one_copy_from_two_copies(z))


def test_bilinearity_on_arbitrary_channel_choi_inputs():
    rng=np.random.default_rng(4)
    a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    b=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    c=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    lhs=switch_bilinear_chois(a+b,c)
    rhs=switch_bilinear_chois(a,c)+switch_bilinear_chois(b,c)
    assert np.allclose(lhs,rhs)
    lhs=switch_bilinear_chois(a,b+c)
    rhs=switch_bilinear_chois(a,b)+switch_bilinear_chois(a,c)
    assert np.allclose(lhs,rhs)


def test_no_unvalidated_input_shapes():
    with pytest.raises(ValueError):one_copy_from_two_copies(np.eye(4))
    with pytest.raises(ValueError):switch_bilinear_chois(np.eye(16),np.eye(4))


def test_existing_frozen_cert_and_rotation_lifts_when_full_repo_available():
    import importlib.util
    from pathlib import Path
    if importlib.util.find_spec('qclab.basis') is None:
        pytest.skip('Source-only local test bundle lacks exact basis files; run in full GitHub checkout')
    from qclab.qcs01_universal_switch_basis import exact_basis_gate,frozen_unitaries
    root=Path(__file__).resolve().parents[1]
    cert=exact_basis_gate(root,recompute_exact=False)
    assert cert['pairs']==1225
    assert cert['exact_certificate_recomputed'] is False
    samples=frozen_unitaries(root)
    assert len(samples)==35
    assert all(np.allclose(u.conj().T@u,np.eye(2),atol=1e-10) for u in samples)

    # The full-checkout lift must reproduce every FROZEN SO(3) rotation,
    # not merely return some unitary for each one.
    from qclab.basis import q5_matrix_float
    from qclab.exact import rotations_icosahedron
    from qclab.qcs01_fo4_preflight import validated_basis_manifest
    from qclab.qcs01_su2_covariance import PAULI

    frozen = validated_basis_manifest(root/'evidence/basis-35-manifest.json')
    rotations = rotations_icosahedron()
    for index, u in zip(frozen['selection_indices'], samples):
        original = q5_matrix_float(rotations[index])
        recovered = np.array([
            [np.trace(PAULI[i] @ u @ PAULI[j] @ u.conj().T).real / 2
             for j in range(1,4)]
            for i in range(1,4)
        ])
        assert np.linalg.norm(recovered-original, 'fro') < 1e-10
