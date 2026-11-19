"""Four-slot CT coherent-control network, HS adjoint and fail-closed size tests."""
from itertools import product
import numpy as np
import pytest
from qclab.qcs01_fo4_structured_link import (
    SCHEMA,SCOPE,CONVENTIONS_ID,ORDERS,ALL_FACTORS,TERMINAL_HILBERT_DIM,
    FourSlotMemoryCircuit,control_bypass_circuit,slot_chois_for_order,
    forward,forward_repeated,forward_linear_combination,
    adjoint,adjoint_linear_combination_overlap,channeled_choi_unitary,
    independent_control_target_serial_unitary,
)

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1,-1]).astype(complex)
H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
S=np.diag([1,1j]).astype(complex)


def ch(u):return channeled_choi_unitary(u)


def test_scientific_contract():
    assert 'NOT_GENERAL_FO_SDP' in SCOPE
    assert 'NOT_QCS01' in SCOPE
    assert CONVENTIONS_ID=='QCL-MATH-001/v0.2.1'
    assert ORDERS==('AABB','ABAB','ABBA','BAAB','BABA','BBAA')
    assert np.prod(ALL_FACTORS)==4096


def test_cptp_bypass_memory_factors():
    c=control_bypass_circuit()
    for a in (c.pre,*c.bridges,c.post):
        assert a.shape==(16,16)
        assert np.linalg.eigvalsh(a).min()>-1e-12
        np.testing.assert_allclose(np.einsum('iojo->ij',a.reshape(4,4,4,4)),np.eye(4))


def test_identity_on_full_control_target_coherent_output():
    c=control_bypass_circuit()
    out,m=forward(c,[ch(I)]*4)
    np.testing.assert_allclose(out,independent_control_target_serial_unitary([I]*4),atol=1e-14)
    assert m['full_terminal_matrix_materialized'] is False
    assert m['largest_intermediate_elements'] <= 256
    assert m['full_terminal_dense_complex128_bytes']==268435456
    # A superposition of control paths must remain coherent.
    plus=np.array([1,0,1,0],complex)/np.sqrt(2)
    rho=np.outer(plus,plus.conj())
    result=np.einsum('ab,aobp->op',rho,out.reshape(4,4,4,4))
    np.testing.assert_allclose(result,rho,atol=1e-14)
    assert abs(result[0,2])==pytest.approx(.5)


@pytest.mark.parametrize('us',[(I,I,I,I),(H,Z,H,S),(S,H,Z,X),(X,Z,H,S)])
def test_noncommuting_unitary_chain_against_independent_ct_kraus_reference(us):
    c=control_bypass_circuit()
    got,_=forward(c,[ch(u) for u in us])
    expected=independent_control_target_serial_unitary(us)
    np.testing.assert_allclose(got,expected,atol=1e-12)
    np.testing.assert_allclose(np.einsum('iojo->ij',got.reshape(4,4,4,4)),np.eye(4),atol=1e-12)


@pytest.mark.parametrize('order',ORDERS)
def test_all_six_orders_repeated_box_binding_matches_independent_circuit(order):
    c=control_bypass_circuit();a,b=H,S
    result,m=forward_repeated(c,order,ch(a),ch(b))
    np.testing.assert_allclose(result,independent_control_target_serial_unitary([a if v=='A' else b for v in order]),atol=1e-12)
    assert m['largest_intermediate_elements'] <= 256


def test_different_orders_are_actually_distinguished():
    c=control_bypass_circuit()
    a,_=forward_repeated(c,'AABB',ch(H),ch(S))
    b,_=forward_repeated(c,'ABAB',ch(H),ch(S))
    assert np.linalg.norm(a-b)>1e-3


def test_single_slot_complex_linearity_before_repeated_binding():
    c=control_bypass_circuit()
    rng=np.random.default_rng(81)
    a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    b=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    base=[ch(H),ch(S),ch(Z),ch(X)]
    alpha=.31+.47j;beta=-.27+.19j
    for k in range(4):
        terms=list(base);terms[k]=alpha*a+beta*b
        ta=list(base);ta[k]=a
        tb=list(base);tb[k]=b
        left,_=forward(c,terms)
        x,_=forward(c,ta);y,_=forward(c,tb)
        np.testing.assert_allclose(left,alpha*x+beta*y,atol=1e-11)


def test_after_binding_A_repeated_is_quadratic_not_linear():
    c=control_bypass_circuit();a=ch(I);b=ch(S)
    x,_=forward_repeated(c,'ABAB',a+b,ch(H))
    y,_=forward_repeated(c,'ABAB',a,ch(H))
    z,_=forward_repeated(c,'ABAB',b,ch(H))
    assert np.linalg.norm(x-y-z)>1e-4


def test_hs_adjoint_complex_nonhermitian_Y_and_slot_matrices():
    rng=np.random.default_rng(101)
    c=control_bypass_circuit()
    slots=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(4)]
    Y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    out,_=forward(c,slots)
    kernel=adjoint(slots,Y)
    rhs,_=kernel.overlap_with_circuit(c)
    assert rhs==pytest.approx(np.vdot(out,Y),abs=2e-10)


def test_hs_adjoint_for_all_six_orders_and_complex_Y():
    rng=np.random.default_rng(109)
    Y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    c=control_bypass_circuit()
    for order in ORDERS:
        slots=slot_chois_for_order(order,ch(H),ch(S))
        out,_=forward(c,slots)
        val,_=adjoint(slots,Y).overlap_with_circuit(c)
        assert abs(val-np.vdot(out,Y))<1e-10


def test_adjoint_lazy_entry_basis_element_identity_32_samples():
    rng=np.random.default_rng(112)
    slots=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(4)]
    Y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    ker=adjoint(slots,Y)
    for _ in range(32):
        row=int(rng.integers(0,4096));col=int(rng.integers(0,4096))
        r=np.unravel_index(row,ALL_FACTORS);c=np.unravel_index(col,ALL_FACTORS)
        product=1+0j
        for k,slot in enumerate(slots):
            i=1+2*k
            product*=slot[2*r[i]+r[i+1],2*c[i]+c[i+1]]
        lhs=np.conj(product)*Y[r[0]*4+r[-1],c[0]*4+c[-1]]
        assert ker.entry(row,col)==pytest.approx(lhs,abs=1e-10)


def test_linearity_in_W_as_sum_of_factored_processes_and_conjugated_adjoint_coefficients():
    c=control_bypass_circuit()
    d=FourSlotMemoryCircuit(c.pre,(c.bridges[0],c.bridges[1],c.bridges[2]),c.post)
    j=[ch(H),ch(S),ch(X),ch(Z)]
    rng=np.random.default_rng(118)
    y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    terms=[(.3+.7j,c),(-.1+.2j,d)]
    value,_=forward_linear_combination(terms,j)
    assert adjoint_linear_combination_overlap(adjoint(j,y),terms)==pytest.approx(np.vdot(value,y),abs=1e-10)


def test_fail_closed_intermediate_memory_limit():
    c=control_bypass_circuit();slots=[ch(I)]*4
    with pytest.raises(MemoryError,match='planned intermediate'):
        forward(c,slots,max_intermediate_elements=128)
    with pytest.raises(ValueError):forward(c,slots,max_intermediate_elements=0)
    with pytest.raises(ValueError):forward(c,slots,max_intermediate_elements=True)


def test_fail_closed_full_adjoint_dense_and_invalid_entries():
    ker=adjoint([ch(I)]*4,np.eye(16))
    with pytest.raises(MemoryError):ker.dense()
    with pytest.raises(IndexError):ker.entry(4096,0)
    with pytest.raises(IndexError):ker.entry(-1,0)
    with pytest.raises(IndexError):ker.entry(0,1.0)


def test_reject_invalid_non_cptp_process_and_slot_shapes():
    c=control_bypass_circuit()
    with pytest.raises(ValueError,match='trace preserving'):
        FourSlotMemoryCircuit(c.pre*2,c.bridges,c.post)
    with pytest.raises(ValueError,match='PSD'):
        FourSlotMemoryCircuit(-c.pre,c.bridges,c.post)
    with pytest.raises(ValueError):forward(c,[ch(I)]*3)
    with pytest.raises(ValueError):forward(c,[np.eye(2)]*4)
    with pytest.raises(ValueError):forward_repeated(c,'ABBB',ch(I),ch(H))


def test_reject_bad_coefficients_and_empty_comb_sum():
    c=control_bypass_circuit(); j=[ch(I)]*4
    with pytest.raises(ValueError):forward_linear_combination([],j)
    with pytest.raises(ValueError):forward_linear_combination([(complex('nan'),c)],j)
    with pytest.raises(ValueError):adjoint_linear_combination_overlap(adjoint(j,np.eye(16)),[])


def test_nonunitary_noise_and_coherent_control_against_independent_kraus_sum():
    gamma=.23
    damp=[np.diag([1,np.sqrt(1-gamma)]).astype(complex),
          np.array([[0,np.sqrt(gamma)],[0,0]],complex)]
    dephase=[np.sqrt(.7)*I,np.sqrt(.3)*Z]
    channels=[damp,dephase,[H],[S]]
    def from_kraus(items):
        out=np.zeros((4,4),complex)
        for k in items:
            v=np.asarray(k,complex).T.reshape(-1)
            out+=np.outer(v,v.conj())
        return out
    slots=[from_kraus(k) for k in channels]
    forward_out,_=forward(control_bypass_circuit(),slots)
    choi_out=np.zeros((16,16),complex)
    for k1,k2,k3,k4 in product(*channels):
        combined=np.kron(I,k4@k3@k2@k1)
        vec=combined.T.reshape(-1)
        choi_out+=np.outer(vec,vec.conj())
    np.testing.assert_allclose(forward_out,choi_out,atol=2e-12)
    np.testing.assert_allclose(np.einsum('iojo->ij',forward_out.reshape(4,4,4,4)),np.eye(4),atol=2e-12)


def test_adjoint_complex_non_cptp_slots_matches_independent_hs_basis_identity():
    rng=np.random.default_rng(188)
    slots=[rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)) for _ in range(4)]
    y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    k=adjoint(slots,y)
    # Full W basis E_(row,col): no matrix allocation; row/col selected only.
    row,col=384,2845
    r=np.unravel_index(row,ALL_FACTORS);s=np.unravel_index(col,ALL_FACTORS)
    l=np.prod([slots[i][2*r[1+2*i]+r[2+2*i],2*s[1+2*i]+s[2+2*i]] for i in range(4)])
    result=np.zeros((16,16),complex)
    result[r[0]*4+r[-1],s[0]*4+s[-1]]=l
    np.testing.assert_allclose(np.vdot(result,y),k.entry(row,col),atol=1e-12)


def test_runner_and_solver_free_verifier_roundtrip(tmp_path):
    import subprocess,sys,json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    output=tmp_path/'four-slot.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_fo4_structured_link.py'),
                    '--output',str(output)],cwd=root,check=True,capture_output=True,text=True)
    stored=json.loads(output.read_text())
    assert stored['solver_executed'] is False
    assert stored['qcs01_status']=='UNKNOWN'
    assert stored['basis_samples_evaluated']==0
    completed=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_structured_link.py'),str(output)],
                             cwd=root,check=True,capture_output=True,text=True)
    result=json.loads(completed.stdout)
    assert result['valid_numeric_structured_link'] and result['orders_checked']==6
    assert result['verifier_solver_calls']==0


def test_solver_free_verifier_rejects_forged_scientific_conclusion(tmp_path):
    import subprocess,sys,json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    path=tmp_path/'four-slot.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_fo4_structured_link.py'),
                    '--output',str(path)],cwd=root,check=True,capture_output=True)
    report=json.loads(path.read_text())
    report['qcs01_status']='SOLVED'
    path.write_text(json.dumps(report))
    process=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_structured_link.py'),str(path)],
                           cwd=root,capture_output=True,text=True)
    assert process.returncode != 0
    assert 'Unsupported QCS-01 feasibility conclusion' in process.stderr


def test_solver_free_verifier_rejects_source_and_numeric_result_tampering(tmp_path):
    import subprocess,sys,json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    path=tmp_path/'four-slot.json'
    subprocess.run([sys.executable,str(root/'scripts/run_qcs01_fo4_structured_link.py'),
                    '--output',str(path)],cwd=root,check=True,capture_output=True)
    original=json.loads(path.read_text())
    first=json.loads(json.dumps(original))
    first['source_sha256']['src/qclab/qcs01_fo4_structured_link.py']='0'*64
    path.write_text(json.dumps(first))
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_structured_link.py'),str(path)],
                        cwd=root,capture_output=True,text=True)
    assert proc.returncode!=0 and 'SHA-256 source mismatch' in proc.stderr
    second=json.loads(json.dumps(original))
    second['probe_results'][0]['complex_hs_adjoint_absolute_error']+=1e-3
    path.write_text(json.dumps(second))
    proc=subprocess.run([sys.executable,str(root/'scripts/verify_qcs01_fo4_structured_link.py'),str(path)],
                        cwd=root,capture_output=True,text=True)
    assert proc.returncode!=0 and 'Invalid / tampered reported test result' in proc.stderr


def test_reject_nonhermitian_process_component_even_if_hermitian_part_is_psd():
    c=control_bypass_circuit()
    # Anti-Hermitian perturbation with vanishing output partial trace.
    bad=c.pre.copy()
    bad[0,5]+=.01j
    with pytest.raises(ValueError,match='Hermitian'):
        FourSlotMemoryCircuit(bad,c.bridges,c.post)
