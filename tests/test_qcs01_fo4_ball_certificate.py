"""S4.25: interval source reconstruction and proof acceptance regressions."""
import numpy as np
import pytest
pytest.importorskip('flint')
from flint import acb_mat,arb,ctx
from qclab.qcs01_fo4_ball_certificate import (
    exact_quaternion_lifts,choi,switch_target,sector_matrices,gram_adjoint,
    contract_external,matrix,causal_adjoint_ball,positive_congruence,
    endpoint,herm,_mid_numpy,kron,
)
from qclab.qcs01_su2_reduced import link_kernel,link_adjoint,spin_bundles
from qclab.qcs01_su2_fo4_causal import causal_adjoint,causal_rhs
from qclab.qcs01_su2_covariance import noisy_unitary_choi,switch_choi
from qclab.qcs01_switch_fo4 import rotation_to_su2
from qclab.exact import rotations_icosahedron
from qclab.basis import q5_matrix_float

@pytest.fixture(autouse=True)
def precision():
    old=ctx.prec;ctx.prec=96
    yield
    ctx.prec=old

def test_exact_channel_and_switch_axes():
    q=exact_quaternion_lifts()
    rotations=rotations_icosahedron()
    for i,j in [(0,34),(3,21),(11,24),(19,14),(59,59)]:
        a,b=choi(q[i]),choi(q[j])
        ua=rotation_to_su2(q5_matrix_float(rotations[i]))
        ub=rotation_to_su2(q5_matrix_float(rotations[j]))
        assert np.max(np.abs(_mid_numpy(a)-noisy_unitary_choi(ua,.5)))<1e-12
        assert np.max(np.abs(_mid_numpy(switch_target(a,b))-switch_choi(ua,ub,.5,.5)))<1e-12

@pytest.mark.parametrize('n',[4,6])
def test_interval_cg_basis(n):
    for j,b in spin_bundles(n).items():
        m,d=b.shape[1:]
        for mz,f in enumerate(sector_matrices(n,2*j)):
            expected=b[:,: ,mz].reshape(2,2**(n-2),2,m).transpose(1,0,2,3).reshape(2**(n-2),4*m)
            assert np.max(np.abs(_mid_numpy(f)-expected))<1e-12

@pytest.mark.parametrize('n_slots',[1,2])
def test_interval_link_adjoint_matches_existing_small_operator(n_slots):
    q=exact_quaternion_lifts()
    a,b=choi(q[11]),choi(q[24])
    seq=[a,b][:n_slots]
    k=seq[0]
    for item in seq[1:]:k=kron(k,item)
    rng=np.random.default_rng(425)
    y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    y=(y+y.conj().T)/2
    ref=link_adjoint(y,link_kernel(tuple(_mid_numpy(a) for a in seq),n_slots=n_slots),n_slots=n_slots)
    n=2*n_slots+2
    for j,v in ref.items():
        fs=sector_matrices(n,2*j);m=v.shape[0]//4
        got=contract_external(gram_adjoint(fs,k.conjugate()),matrix(y),m)
        assert np.max(np.abs(_mid_numpy(got)-v))<1e-10

@pytest.mark.parametrize('n_slots',[1,2,4])
def test_interval_causal_adjoint_matches_reference(n_slots):
    rng=np.random.default_rng(426)
    y=[]
    for stage in causal_rhs(n_slots=n_slots):
        z={}
        for j,v in stage.items():
            a=(rng.normal(size=v.shape)+1j*rng.normal(size=v.shape))/10
            z[j]=(a+a.conj().T)/2
        y.append(z)
    ref=causal_adjoint(y,n_slots=n_slots)
    got=causal_adjoint_ball(tuple({j:matrix(a) for j,a in z.items()} for z in y),n_slots=n_slots)
    for j,a in got.items():
        assert np.max(np.abs(_mid_numpy(a)-ref[j]))<1e-10

def test_positive_and_indefinite_congruence():
    a=acb_mat([[2,1],[1,2]])
    ok,lower=positive_congruence(a,arb('1/2'))
    assert ok and lower>0
    ok,_=positive_congruence(a,arb('3/2'))
    assert not ok
    ok,_=positive_congruence(acb_mat([[1,0],[0,0]]),arb(0))
    assert not ok

def test_interval_uncertainty_not_accepted():
    a=acb_mat([[arb('0.01 +/- 0.02'),0],[0,1]])
    ok,_=positive_congruence(a,arb(0))
    assert not ok

def test_exact_endpoint_serialization():
    assert endpoint(arb(3)/8)=={'mantissa':'3','exponent2':-3}
