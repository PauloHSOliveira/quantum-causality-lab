import numpy as np
import pytest
from qclab.qcs01_su2_covariance import su2,PAULI
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks, independent_control_bypass_unitary_choi
from qclab.qcs01_switch_fo4 import rotation_to_su2,ordered_slots,physical_pair,comparison,fo4_output,target_switch


def rotation_from_u(u):
    return np.array([[np.trace(PAULI[i]@u@PAULI[j]@u.conj().T).real/2 for j in range(1,4)] for i in range(1,4)])

@pytest.mark.parametrize('q',[[1,0,0,0],[0,1,0,0],[.1,.3,.4,.2],[0,-.2,.4,.6],[-.5,-.2,.1,.3]])
def test_so3_su2_lift(q):
    u=su2(q)
    v=rotation_to_su2(rotation_from_u(u))
    assert np.linalg.norm(rotation_from_u(v)-rotation_from_u(u))<1e-10



@pytest.mark.parametrize('q', [
    [0, 0, 1, 0],             # Half-turn about Y (exact prior failure).
    [0, 1, 0, 0],             # Half-turn about X.
    [0, 0, 0, 1],             # Half-turn about Z.
    [0, 1, 1, 1],             # Equal diagonals, tie-breaking.
    [0.001, 0.1, 0.98, 0.1],  # Nearly 180 degrees, Y dominant.
])
def test_so3_su2_lift_half_turns_and_y_dominance(q):
    original = rotation_from_u(su2(q))
    lifted = rotation_to_su2(original)
    assert np.linalg.norm(rotation_from_u(lifted)-original, 'fro') < 1e-10


def test_so3_su2_lift_deterministic_random_rotations():
    rng = np.random.default_rng(417)
    for q in rng.normal(size=(128, 4)):
        original = rotation_from_u(su2(q))
        lifted = rotation_to_su2(original)
        assert np.linalg.norm(rotation_from_u(lifted)-original, 'fro') < 1e-10


def test_invalid_rotations_and_orders():
    for r in [np.zeros((3,3)),np.diag([1,1,-1]),np.ones((3,3))]:
        with pytest.raises(ValueError):rotation_to_su2(r)
    with pytest.raises(ValueError):ordered_slots('AAAA',np.eye(4),np.eye(4))


def test_repeated_slots_keep_four_physical_positions():
    a,b=physical_pair(su2([1,0,0,0]),su2([.5,.5,0,0]),.1,.2)
    for order in ('AABB','ABAB','ABBA','BAAB','BABA','BBAA'):
        slots=ordered_slots(order,a,b)
        assert len(slots)==4
        assert all(np.allclose(slots[i],a if t=='A' else b) for i,t in enumerate(order))


def test_ideal_identity_pair_switch_and_fo_agree():
    identity=su2([1,0,0,0]);blocks=coherent_control_bypass_blocks(4)
    got=fo4_output(blocks,'ABAB',identity,identity,0.,0.)
    target=target_switch(identity,identity,0.,0.)
    expected=independent_control_bypass_unitary_choi([identity]*4)
    assert np.linalg.norm(got-target,'fro')<1e-10
    assert np.linalg.norm(got-expected,'fro')<1e-10


def test_noncommuting_pair_fo_witness_does_not_claim_switch():
    a=su2([.5,.5,0,0]);b=su2([.5,0,.5,0]);blocks=coherent_control_bypass_blocks(4)
    metric=comparison(blocks,'AABB',a,b,0.1,0.2)
    assert metric['frobenius_residual']>1e-3
    assert metric['qcs01_status']=='UNKNOWN'
