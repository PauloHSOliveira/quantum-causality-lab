import numpy as np
import pytest
from qclab.qcs01_su2_covariance import su2
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks,reduced_pairing
from qclab.qcs01_fo4_pair_operator import make_pair_operator,equality_inventory


def pair():
    return (su2([.4,.3,.2,.1]),su2([.2,-.4,.1,.3]))


def test_fo4_pair_oracle_linearity_and_hs_adjoint():
    a,b=pair();op=make_pair_operator('ABAB',a,b,.17,.27)
    blocks=coherent_control_bypass_blocks(4)
    rng=np.random.default_rng(1718)
    y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    assert op.pairing_error(blocks,y)<1e-9
    assert np.linalg.norm(op.residual(blocks)-(op.forward(blocks)-op.target))<1e-12
    adj=op.adjoint(y)
    assert set(adj)==set(blocks)
    assert all(adj[j].shape==blocks[j].shape for j in blocks)


def test_pair_oracle_ideal_channels_and_nontrivial_pair():
    blocks=coherent_control_bypass_blocks(4)
    eye=su2([1,0,0,0])
    ref=make_pair_operator('BAAB',eye,eye,0.,0.)
    assert ref.residual_metrics(blocks)['frobenius_residual']<1e-10
    a,b=pair()
    distinct=make_pair_operator('BAAB',a,b,0.13,.07)
    assert distinct.residual_metrics(blocks)['frobenius_residual']>1e-5


def test_inventory_fails_closed():
    inv=equality_inventory()
    assert inv['raw_complex_scalar_equalities']==313600
    assert inv['full_pair_matrix_materialized'] is False
    assert inv['qcs01_status']=='UNKNOWN'
    for n in [0,1226,1.1,True]:
        with pytest.raises(ValueError):equality_inventory(n)
