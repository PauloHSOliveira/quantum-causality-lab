"""S4.21 regression: exact orbits, covariance, streamed adjoint and cut semantics."""
from pathlib import Path
import numpy as np
import pytest
from qclab.exact import rotations_icosahedron, matmul3, transpose3
from qclab.qcs01_fo4_orbit_system import (
    orbit_partition, capacity, make_system, make_cuts, cut_coefficients, build_cut_sdp,
)
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks, reduced_pairing
from qclab.qcs01_su2_covariance import external_action
from qclab.qcs01_fo4_pair_operator import make_pair_operator
from qclab.qcs01_su2_fo4_causal import causal_map, causal_rhs, hs

ROOT=Path(__file__).resolve().parents[1]

@pytest.fixture(scope='module')
def system():
    return make_system(ROOT,order='ABAB',eta=.5,lam=.5)

def test_exact_partition_and_conjugators():
    reps,owners,conjugators=orbit_partition()
    assert len(reps)==77
    assert len({p for row in owners for p in row})==77
    rotations=rotations_icosahedron()
    for i,j in [(0,0),(34,59),(52,13),(27,41),(5,7),(59,59)]:
        a,b=owners[i][j]
        g=rotations[conjugators[i][j]]
        assert matmul3(matmul3(g,rotations[a]),transpose3(g))==rotations[i]
        assert matmul3(matmul3(g,rotations[b]),transpose3(g))==rotations[j]

def test_capacity_and_full_basis_coverage(system):
    report=capacity()
    assert report['raw_real_output_equalities_after_orbits']==77*256
    assert report['dense_real_equality_matrix_bytes']==42378592256
    assert report['shared_complex_kernel_bytes_per_pair']==268736*16
    assert report['full_explicit_matrix_allowed'] is False
    assert system.frozen_pairs_covered==1225

def test_covariance_of_one_conjugated_pair(system):
    reps,owners,conjugators=orbit_partition()
    i,j=next((i,j) for i in range(60) for j in range(60)
             if owners[i][j]!=(i,j))
    rep=owners[i][j]
    v=system.unitaries[conjugators[i][j]]
    r=external_action(v)
    op=system.pair_operator(rep)
    transformed=make_pair_operator('ABAB',system.unitaries[i],system.unitaries[j],.5,.5)
    # General Hermitian commutant sample, not just a single physical circuit.
    rng=np.random.default_rng(421)
    blocks={}
    for spin,x in coherent_control_bypass_blocks(4).items():
        z=rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)
        blocks[spin]=(z+z.conj().T)/(2*x.shape[0])
    assert np.linalg.norm(transformed.forward(blocks)-r@op.forward(blocks)@r.conj().T,'fro')<1e-9
    assert np.linalg.norm(transformed.target-r@op.target@r.conj().T,'fro')<1e-10

def test_streamed_joint_forward_and_adjoint(system):
    pairs=system.representatives[:2]
    x=coherent_control_bypass_blocks(4)
    rng=np.random.default_rng(421)
    z={j:(rng.normal(size=b.shape)+1j*rng.normal(size=b.shape))/b.shape[0] for j,b in x.items()}
    rhs=causal_rhs(n_slots=4)
    duals=tuple({j:rng.normal(size=b.shape)+1j*rng.normal(size=b.shape) for j,b in stage.items()} for stage in rhs)
    y=rng.normal(size=(2,16,16))+1j*rng.normal(size=(2,16,16))
    lhs=sum(hs(d,a) for d,a in zip(duals,causal_map({2*j:b for j,b in z.items()},n_slots=4)))
    lhs+=np.vdot(y,system.forward(z,pairs=pairs))
    rhs_value=reduced_pairing(system.joint_adjoint(duals,y,pairs=pairs),z)
    assert abs(lhs-rhs_value)<1e-8*max(1,abs(lhs),abs(rhs_value))
    residual_c,residual_s=system.joint_residual(x,pairs=pairs)
    assert max(np.linalg.norm(b,'fro') for stage in residual_c for b in stage.values())<1e-10
    assert np.allclose(residual_s,system.forward(x,pairs=pairs)-system.target(pairs=pairs))

def test_cut_coefficients_match_forward(system):
    pair,y=make_cuts(system,1)[0]
    blocks=coherent_control_bypass_blocks(4)
    h,b=cut_coefficients(system,pair,y)
    lhs=reduced_pairing(h,blocks).real-b
    rhs=np.vdot(y,system.pair_operator(pair).residual(blocks)).real
    assert abs(lhs-rhs)<1e-10

def test_gate_rejects_bad_inputs(system):
    for eta,lam in [(1,.5),(.5,1),(-.1,.2),(float('nan'),.5),(True,.5)]:
        with pytest.raises(ValueError):make_system(ROOT,eta=eta,lam=lam)
    with pytest.raises(ValueError):make_cuts(system,0)
    with pytest.raises(ValueError):make_cuts(system,9)
    with pytest.raises(PermissionError):build_cut_sdp(system,())
    with pytest.raises(ValueError):system.forward({},pairs=[])
    with pytest.raises(ValueError):system.adjoint(np.zeros((1,16,16)),pairs=system.representatives[:2])

def test_partial_candidate_cannot_be_promoted(system):
    info=system.audit_candidate(coherent_control_bypass_blocks(4),pairs=system.representatives[:1])
    assert info['causal']['valid_numeric']
    assert info['pairs_checked']==1
    assert info['all_orbits_checked'] is False
    assert info['numeric_candidate_matches_all_orbits'] is False
    assert info['qcs01_status']=='UNKNOWN'

def test_cut_model_is_dcp_and_has_six_psd_variables(system):
    cp=pytest.importorskip('cvxpy')
    cuts=make_cuts(system,1)
    model,variables=build_cut_sdp(system,cuts,allow=True)
    assert model.is_dcp()
    assert len(variables)==6
    assert [x.shape[0] for x in variables.values()]==[168,360,300,140,36,4]
    assert len([c for c in model.constraints if isinstance(c,cp.constraints.PSD)])==6
    assert model.status is None  # No solve or canonicalization in tests.
