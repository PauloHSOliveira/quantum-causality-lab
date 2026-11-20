"""Ten-spin CG embedding, fully reduced 4-slot link+HS adjoint, small conic calibration."""
from itertools import product
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
import pytest
from qclab.qcs01_su2_covariance import choi_of_kraus, su2
from qclab.qcs01_su2_reduced import (
    SCHEMA,SCOPE,ORDER_TYPES,MAX_DENSE_HILBERT_DIM,inventory,
    spin_bundles,basis_validation,spin_covariance_sample,_blocks,
    uniform_fo_blocks,coherent_control_bypass_blocks,
    lift_small,extract_small,causal_small,causal_adjoint_small,
    link_kernel,link_forward,link_adjoint,reduced_pairing,
    link_small,link_adjoint_small,independent_control_bypass_unitary_choi)
from qclab.qcs01_su2_reduced_sdp import synthetic_invariant_objective,verify_serialized

I=np.eye(2,dtype=complex)
H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
S=np.diag([1,1j]).astype(complex)
Z=np.diag([1,-1]).astype(complex)


def test_scientific_scope():
    assert 'NOT_QCS01' in SCOPE
    assert 'TEN_SPIN' not in SCHEMA or SCHEMA.startswith('QCL-')
    assert ORDER_TYPES==('AABB','ABAB','ABBA','BAAB','BABA','BBAA')


@pytest.mark.parametrize('n,blocks,parameters,big',[(1,[8,12,4],224,12),
    (2,[20,36,20,4],2112,36),
    (4,[168,360,300,140,36,4],268736,360)])
def test_spin_irreps_and_full_hilbert_dimensions(n,blocks,parameters,big):
    r=inventory(n)
    assert [x['psd_block_dim'] for x in r['sectors']]==blocks
    assert r['real_parameters']==parameters
    assert r['max_psd_dim']==big
    assert r['complete_representation_dim']==r['physical_terminal_dim']
    assert r['full_dense_terminal_allocated'] is False


@pytest.mark.parametrize('n',(1,2,4))
def test_full_cg_gram_and_no_unrestricted_matrix(n):
    out=basis_validation(n)
    assert out['valid_numeric'] and out['gram_frobenius_error']<3e-10
    assert out['spin_basis_dim']==2**(2*n+2)
    assert out['full_4096_by_4096_allocated'] is False


def test_physical_spin_su2_representation_no_irrep_mixing_ten_spins():
    out=spin_covariance_sample(4)
    assert out['valid_numeric'] and out['max_residual']<1e-10
    assert set(out['per_sector_residual'])==set(str(j) for j in range(6))


@pytest.mark.parametrize('n',(1,2,4))
def test_identity_covariant_fo_blocks_are_all_psd_and_traces_correct(n):
    bs=uniform_fo_blocks(n)
    for x in bs.values():assert np.linalg.eigvalsh(x)[0]>0
    target_trace=4*2**n
    got=sum((2*j+1)*np.trace(x).real for j,x in bs.items())
    assert got==pytest.approx(target_trace)


@pytest.mark.parametrize('n',(1,2,4))
def test_coherent_control_bypass_confined_to_spin_zero(n):
    bs=coherent_control_bypass_blocks(n)
    assert np.linalg.eigvalsh(bs[0]).min()>-1e-9
    assert np.linalg.matrix_rank(bs[0],tol=1e-10)==1
    assert all(np.max(abs(v))==0 for j,v in bs.items() if j!=0)
    assert np.trace(bs[0]).real==pytest.approx(4*2**n)


@pytest.mark.parametrize('n',(1,2))
def test_dense_small_expansion_is_uniform_identity_and_causal(n):
    bs=uniform_fo_blocks(n)
    W=lift_small(n,bs)
    np.testing.assert_allclose(W,np.eye(len(W))/(2**n*4),atol=1e-12)
    for k,x in enumerate(causal_small(n,bs)):
        np.testing.assert_allclose(x,np.eye(4) if k==0 else np.zeros_like(x),atol=1e-12)
    result=extract_small(n,W)
    for j in bs:np.testing.assert_allclose(result[j],bs[j],atol=1e-12)


@pytest.mark.parametrize('n',(1,2))
def test_small_rank_one_control_bypass_is_valid_fo_full_cone(n):
    from qclab.qcs01_fo4_terminal_elimination import equality_residuals,FOLayout
    b=coherent_control_bypass_blocks(n)
    W=lift_small(n,b)
    valid=equality_residuals(W,FOLayout(n_slots=n,d_p=4,d_f=4))
    assert valid['valid_numeric']
    assert valid['max_causal_frobenius_residual']<1e-11


@pytest.mark.parametrize('n',(1,2))
def test_small_random_complex_blocks_forward_vs_unrestricted_dense_reference(n):
    rng=np.random.default_rng(175+n)
    bs={j:rng.normal(size=x.shape)+1j*rng.normal(size=x.shape) for j,x in uniform_fo_blocks(n).items()}
    js=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(n)]
    K=link_kernel(js,n_slots=n)
    np.testing.assert_allclose(link_forward(bs,K,n_slots=n),link_small(n,bs,js),atol=3e-12)
    y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    ad=link_adjoint(y,K,n_slots=n)
    ref=link_adjoint_small(n,js,y)
    for j in ad:np.testing.assert_allclose(ad[j],ref[j],atol=3e-12)
    assert abs(np.vdot(link_forward(bs,K,n_slots=n),y)-reduced_pairing(bs,ad))<1e-10


@pytest.mark.parametrize('n',(1,2))
def test_small_causal_map_and_adjoint_complex_hs(n):
    rng=np.random.default_rng(199+n)
    bs={j:rng.normal(size=x.shape)+1j*rng.normal(size=x.shape) for j,x in uniform_fo_blocks(n).items()}
    out=causal_small(n,bs)
    y=tuple(rng.normal(size=x.shape)+1j*rng.normal(size=x.shape) for x in out)
    ad=causal_adjoint_small(n,y)
    assert abs(sum(np.vdot(a,b) for a,b in zip(out,y))-reduced_pairing(bs,ad))<1e-10


@pytest.mark.parametrize('order',ORDER_TYPES)
def test_full_ten_spin_link_matches_independent_coherent_ct_reference(order):
    bs=coherent_control_bypass_blocks(4)
    js=[choi_of_kraus([H if typ=='A' else S]) for typ in order]
    K=link_kernel(js,n_slots=4)
    L=link_forward(bs,K)
    independent=independent_control_bypass_unitary_choi([H if typ=='A' else S for typ in order])
    np.testing.assert_allclose(L,independent,atol=1e-10)
    y=np.random.default_rng(412).normal(size=(16,16))+1j*np.random.default_rng(413).normal(size=(16,16))
    assert abs(np.vdot(L,y)-reduced_pairing(bs,link_adjoint(y,K)))<1e-10


def test_full_ten_spin_uniform_fo_always_depolarizes_external_ct():
    js=[choi_of_kraus([u]) for u in (I,H,S,Z)]
    K=link_kernel(js)
    np.testing.assert_allclose(link_forward(uniform_fo_blocks(4),K),np.eye(16)/4,atol=1e-10)


def test_full_ten_spin_hs_adjoint_arbitrary_complex_blocks_not_only_psd():
    rng=np.random.default_rng(172)
    bs={j:rng.normal(size=x.shape)+1j*rng.normal(size=x.shape) for j,x in uniform_fo_blocks(4).items()}
    js=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(4)]
    K=link_kernel(js)
    Y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    assert abs(np.vdot(link_forward(bs,K),Y)-reduced_pairing(bs,link_adjoint(Y,K)))<2e-8


def test_reject_full_four_slot_matrix_materialization_and_causal_sdp_claims():
    with pytest.raises(MemoryError):lift_small(4,uniform_fo_blocks(4))
    with pytest.raises(MemoryError):causal_small(4,uniform_fo_blocks(4))
    with pytest.raises(MemoryError):causal_adjoint_small(4,())


def test_reject_invalid_sector_shapes_and_missing_sectors():
    b=uniform_fo_blocks(4)
    with pytest.raises(ValueError):link_forward({0:b[0]},link_kernel([choi_of_kraus([I])]*4))
    b[2]=np.eye(10)
    with pytest.raises(ValueError):link_forward(b,link_kernel([choi_of_kraus([I])]*4))


def test_reject_invalid_chos_and_dual_shapes():
    with pytest.raises(ValueError):link_kernel([np.eye(2)]*4)
    with pytest.raises(ValueError):link_kernel([np.eye(4)]*3)
    K=link_kernel([np.eye(4)]*4)
    with pytest.raises(ValueError):link_adjoint(np.eye(4),K)
    with pytest.raises(ValueError):link_adjoint(np.full((16,16),np.inf),K)


def test_invariant_synthetic_sdp_objective_is_hermitian():
    h=synthetic_invariant_objective()
    assert h.shape==(64,64)
    np.testing.assert_allclose(h,h.conj().T,atol=1e-13)
    assert np.max(abs(np.linalg.eigvalsh(h)))==pytest.approx(1.)


def test_conic_solver_is_optional_not_faked():
    import importlib.util,os
    from qclab.qcs01_su2_reduced_sdp import run
    if importlib.util.find_spec('cvxpy') is None:
        with pytest.raises(RuntimeError,match='CVXPY missing'):run()
    else:
        import cvxpy as cp
        if os.environ.get('QCL_RUN_CONIC_IN_TESTS')!='1':
            pytest.skip('Enable optional one-slot SDP conic solve only with QCL_RUN_CONIC_IN_TESTS=1')
        if 'CLARABEL' not in cp.installed_solvers():pytest.skip('Clarabel not installed')
        report=run(solver='CLARABEL')
        assert verify_serialized(report)['valid_numeric']


def test_conic_verifier_rejects_forged_qcs01_and_non_solver_report():
    from qclab.qcs01_su2_reduced_sdp import SCHEMA as S2,SCOPE as P2
    doc={'schema_version':S2,'scope':P2,'synthetic_objective_seed':412,
         'full_4slot_solver_executed':False,'qcs01_status':'UNKNOWN',
         'status':'CANONICALIZED_ONLY_NO_SOLVE','solver_executed':False}
    assert verify_serialized(doc)['capacity_only']
    doc['qcs01_status']='PROVEN'
    with pytest.raises(ValueError):verify_serialized(doc)
    doc['qcs01_status']='UNKNOWN';doc['solver_executed']=True
    with pytest.raises(ValueError):verify_serialized(doc)


def test_runner_and_offline_verifier_roundtrip(tmp_path):
    root=Path(__file__).resolve().parents[1]
    path=tmp_path/'reduced-link.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_reduced.py'),
                    '--output',str(path)],cwd=root,capture_output=True,text=True,check=True)
    doc=json.loads(path.read_text())
    assert doc['conic_solver_executed'] is False
    assert doc['finite_basis_pairs_solved']==0
    r=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_reduced.py'),str(path)],
                     cwd=root,capture_output=True,text=True,check=True)
    assert json.loads(r.stdout)['valid_numeric_su2_reduced_link']


def test_verifier_rejects_fake_qcs01_status_and_perturbed_numeric_probe(tmp_path):
    root=Path(__file__).resolve().parents[1]
    path=tmp_path/'reduced-link.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_su2_reduced.py'),
                    '--output',str(path)],cwd=root,capture_output=True,check=True)
    data=json.loads(path.read_text())
    data['qcs01_status']='SOLVED';path.write_text(json.dumps(data))
    r=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_reduced.py'),str(path)],
                     cwd=root,capture_output=True,text=True)
    assert r.returncode!=0
    data['qcs01_status']='UNKNOWN'
    data['six_order_physical_probes'][0]['complex_hs_adjoint_absolute_error']+=0.0001
    path.write_text(json.dumps(data))
    r=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_su2_reduced.py'),str(path)],
                     cwd=root,capture_output=True,text=True)
    assert r.returncode!=0


def test_ten_spin_rank_one_memory_comb_with_noisy_cptp_channels_independent_kraus():
    gamma=.23
    damp=(np.diag([1,np.sqrt(1-gamma)]).astype(complex),
          np.array([[0,np.sqrt(gamma)],[0,0]],complex))
    phase=(np.sqrt(.7)*I,np.sqrt(.3)*Z)
    kraus=(damp,phase,(H,),(S,))
    slots=[choi_of_kraus(group) for group in kraus]
    K=link_kernel(slots,n_slots=4)
    actual=link_forward(coherent_control_bypass_blocks(4),K)
    reference=np.zeros((16,16),complex)
    for k1,k2,k3,k4 in product(*kraus):
        local=np.kron(I,k4@k3@k2@k1)
        vec=local.T.reshape(-1)
        reference+=np.outer(vec,vec.conj())
    np.testing.assert_allclose(actual,reference,atol=1e-10)
    np.testing.assert_allclose(np.einsum('iojo->ij',actual.reshape(4,4,4,4)),np.eye(4),atol=1e-10)


def test_four_slot_reduced_link_hermiticity_for_physical_channels_and_psd_blocks():
    js=[choi_of_kraus([u]) for u in (H,S,H,S)]
    k=link_kernel(js)
    b=coherent_control_bypass_blocks(4)
    out=link_forward(b,k)
    np.testing.assert_allclose(out,out.conj().T,atol=1e-10)
    assert np.linalg.eigvalsh(out).min()>-1e-10


def test_synthetic_sdp_full_commutant_hilbert_schmidt_projection_exact():
    rng=np.random.default_rng(202)
    w=rng.normal(size=(64,64))+1j*rng.normal(size=(64,64))
    w=(w+w.conj().T)/2
    reduced=extract_small(1,w)
    projected=lift_small(1,reduced)
    assert np.linalg.norm(projected-w)>1e-3
    twice=lift_small(1,extract_small(1,projected))
    np.testing.assert_allclose(projected,twice,atol=1e-11)
    objective=synthetic_invariant_objective()
    assert abs(np.vdot(w,objective)-np.vdot(projected,objective))<1e-10
