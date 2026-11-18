from fractions import Fraction as F
import pytest
from qclab.certification import (
 eye,scale,sub,add,kron,psd_exact,det,trace_output,choi_identity,
 choi_depolarizing,toy_exact_optimal_pair,certify_toy_pair,
 verify_diamond_primal,verify_diamond_dual,verify_farkas_psd,
 uniform_interpolation_bound,compose_choi_rational,choi_real_unitary,
 toy_four_slot_certificate,scalar,
)


def test_psd_exact_detects_indefinite_and_zero_eigenvalue():
    assert psd_exact([[1,-1],[-1,1]])
    assert not psd_exact([[0,1],[1,0]])
    assert not psd_exact([[1,2],[2,1]])
    assert not psd_exact([[0,1],[-1,0]])
    assert det([[1,2],[3,4]])==-2


def test_strict_input_no_floats_for_proof():
    with pytest.raises(TypeError): scalar(0.1)
    with pytest.raises(TypeError): scalar(True)


def test_toy_diamond_exact_primal_dual_agree():
    data,primal,dual=certify_toy_pair(F(1,10000))
    assert primal['valid'] and dual['valid']
    assert primal['objective']==dual['objective']==F(3,40000)
    assert all(primal['constraints'].values())
    assert all(dual['constraints'].values())


def test_known_diamond_unitary_depolarizing_scaled():
    _,p,d=certify_toy_pair(F(1,2))
    assert p['objective']==d['objective']==F(3,8)


def test_tampered_diamond_certificates_rejected():
    w=toy_exact_optimal_pair()
    assert not verify_diamond_dual(w['delta'],scale(0,w['y']),w['mu'])['valid']
    assert not verify_diamond_dual(w['delta'],w['y'],0)['valid']
    assert not verify_diamond_primal(w['delta'],w['rho'],scale(3,w['x']))['valid']
    with pytest.raises(TypeError): verify_diamond_dual(w['delta'],w['y'],0.0001)


def test_farkas_infeasible_nontrivial_psd():
    a=[[[1,0],[0,0]],[[0,0],[0,1]],[[0,'1/2'],['1/2',0]]]
    proof=verify_farkas_psd(a,[0,0,1],[1,1,-2])
    assert proof['valid'] and proof['margin']==-2
    assert proof['adjoint']==((F(1),F(-1)),(F(-1),F(1)))
    assert not verify_farkas_psd(a,[0,0,1],[0,0,-2])['valid']
    assert not verify_farkas_psd(a,[0,0,0],[1,1,-2])['valid']


def test_sdp_dual_traceout_axes_and_tp():
    delta=sub(choi_identity(),choi_depolarizing())
    assert trace_output(delta,2,2)==scale(0,eye(2))
    assert trace_output(choi_identity(),2,2)==eye(2)


def test_4slot_rational_link_product_matches_identity():
    assert compose_choi_rational(choi_identity(),choi_identity())==choi_identity()
    assert compose_choi_rational(choi_real_unitary('X'),choi_real_unitary('X'))==choi_identity()
    assert compose_choi_rational(choi_real_unitary('X'),choi_depolarizing())==choi_depolarizing()
    assert compose_choi_rational(choi_depolarizing(),choi_real_unitary('Z'))==choi_depolarizing()


def test_synthetic_4slot_exact_dual_every_fixture():
    r=toy_four_slot_certificate()
    assert r['checked_pairs']==25
    assert r['uniform_dual_bound']==F(1,10000)
    assert r['conditional_icosahedral_bound']==F(3969,10000)


def test_cauchy_bound_pipeline_clamps_one():
    assert uniform_interpolation_bound(F(1,10000))==F(3969,10000)
    assert uniform_interpolation_bound(F(1,100))==1
    with pytest.raises(ValueError): uniform_interpolation_bound(F(-1,100))


def test_sprint2_selection_coordinates_preserve_affine_constant():
    """Every column's first PTM^2 coordinate is 1, so sum_i alpha_i=1."""
    import json
    from pathlib import Path
    from qclab.exact import Q5,ONE
    root=Path(__file__).resolve().parents[1]
    data=json.loads((root/'evidence/basis-35-exact-certificate.json').read_text())
    T=data['transform_Q_sqrt5_rows']
    assert len(T)==35 and all(len(row)==60 for row in T)
    for g in range(60):
        total=sum((Q5(F(v[0]),F(v[1])) for row in T for v in [row[g]]),Q5(0))
        assert total==ONE


def test_sprint3_verifier_rejects_corrupt_primal_and_dual(tmp_path):
    """A certificate file is checked, never trusted from its own claims."""
    import json,subprocess,sys,os
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    baseline=json.loads((root/'evidence/sprint3-exact-certificate.json').read_text())
    for value in ['1/10','0']:
        corrupted=json.loads(json.dumps(baseline))
        corrupted['diamond_exact']['dual']['mu']=value
        cert=tmp_path/f'corrupt-{value.replace("/","-")}.json'
        cert.write_text(json.dumps(corrupted))
        env={**os.environ,'PYTHONPATH':str(root/'src')}
        proc=subprocess.run([sys.executable,str(root/'scripts/verify_sprint3_certificate.py'),str(cert)],
                            capture_output=True,text=True,env=env,check=False)
        assert proc.returncode!=0
        assert 'CERTIFICATE INVALID' in proc.stderr
