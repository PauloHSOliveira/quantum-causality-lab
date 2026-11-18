import numpy as np
import pytest
from qclab.channels import (
    Choi,CONVENTIONS_ID,I2,X,Y,Z,H,
    choi_from_kraus,kraus_from_choi,trace_output,is_cptp,apply_choi,apply_kraus,
    compose_kraus,link_product,link_product_partial_transpose,unitary,
    depolarizing,noisy_unitary,switch_choi,switch_kraus,switch_apply,
    sequential_four_slot,
)


def test_choi_identity_convention():
    j=unitary(I2)
    vec=np.array([1,0,0,1],dtype=complex)
    np.testing.assert_allclose(j.data,np.outer(vec,vec.conj()))
    assert j.conventions_id==CONVENTIONS_ID
    assert np.trace(j.data)==pytest.approx(2)
    np.testing.assert_allclose(trace_output(j),I2)


@pytest.mark.parametrize('u', [I2,X,Y,Z,H])
def test_unitary_cptp_and_application(u):
    j=unitary(u)
    assert is_cptp(j)
    state=np.array([[.7,.2j],[-.2j,.3]],dtype=complex)
    np.testing.assert_allclose(apply_choi(j,state),u@state@u.conj().T,atol=1e-12)


def test_depolarizing_chosen_convention():
    j=depolarizing()
    np.testing.assert_allclose(j.data,np.eye(4)/2)
    assert is_cptp(j)
    rho=np.array([[1,0],[0,0]],dtype=complex)
    np.testing.assert_allclose(apply_choi(j,rho),I2/2)


@pytest.mark.parametrize('eta',[0,.1,.5,.9,1])
def test_noisy_unitary_cptp(eta):
    j=noisy_unitary(H,eta)
    assert is_cptp(j)
    rho=np.array([[1,0],[0,0]],dtype=complex)
    target=(1-eta)*H@rho@H.conj().T+eta*I2/2
    np.testing.assert_allclose(apply_choi(j,rho),target)


def test_non_cptp_choi_is_rejected():
    j=Choi(np.diag([1.,1.,1.,-1.]),'X','Y',2,2)
    assert not is_cptp(j)


def test_physical_labels_are_enforced():
    a=unitary(X,name='A'); b=unitary(H,name='B')
    with pytest.raises(ValueError,match='same physical port'):
        link_product(a,b)
    with pytest.raises(ValueError,match='Distinct'):
        Choi(np.eye(4),'same','same',2,2)


@pytest.mark.parametrize('first,second', [(X,H),(H,Z),(Y,X),(I2,H)])
def test_link_matches_kraus_and_partial_transpose(first,second):
    e=unitary(first).relabel('X.in','Y.link')
    f=unitary(second).relabel('Y.link','Z.out')
    linked=link_product(e,f,output_label='Z.out')
    other=link_product_partial_transpose(e,f,output_label='Z.out')
    direct=choi_from_kraus([second@first],'X.in','Z.out')
    np.testing.assert_allclose(linked.data, direct.data,atol=1e-12)
    np.testing.assert_allclose(other.data,direct.data,atol=1e-12)


def test_link_depolarizing_and_kraus_dilation():
    # Amplitude damping, gamma=.3
    gamma=.3
    k=[np.array([[1,0],[0,np.sqrt(1-gamma)]],dtype=complex),
       np.array([[0,np.sqrt(gamma)],[0,0]],dtype=complex)]
    d=depolarizing().relabel('X.in','Y')
    a=choi_from_kraus(k,'Y','Z.out')
    linked=link_product(d,a)
    direct=choi_from_kraus(compose_kraus(kraus_from_choi(d),k),'X.in','Z.out')
    np.testing.assert_allclose(linked.data,direct.data,atol=1e-11)


def test_choi_kraus_conversion_is_invariant():
    a=noisy_unitary(H,.5)
    copy=choi_from_kraus(kraus_from_choi(a),a.input_label,a.output_label)
    np.testing.assert_allclose(a.data,copy.data,atol=1e-12)


def test_switch_cptp_and_direct_kraus():
    a=unitary(X,name='A'); b=unitary(Z,name='B')
    switched=switch_choi(a,b)
    direct=choi_from_kraus(switch_kraus([X],[Z]),'CT.in','CT.out')
    assert is_cptp(switched)
    np.testing.assert_allclose(switched.data,direct.data,atol=1e-12)


def test_switch_coherence_xz():
    # |+> control, |0> target: XZ and ZX differ by a minus sign -> |- > control
    plus=np.array([1,1],dtype=complex)/np.sqrt(2)
    zero=np.array([1,0],dtype=complex)
    state=np.kron(plus,zero)
    rho=np.outer(state,state.conj())
    actual=switch_apply(unitary(X),unitary(Z),rho)
    minus=np.array([1,-1],dtype=complex)/np.sqrt(2)
    expected=np.kron(minus, X@Z@zero)
    np.testing.assert_allclose(actual,np.outer(expected,expected.conj()),atol=1e-12)
    # A classical mixture with dephased control cannot reproduce this result.
    assert np.abs(np.trace(actual@np.kron(X,I2)))==pytest.approx(1,abs=1e-12)


def test_switch_choi_preserves_reference_entanglement():
    a=noisy_unitary(H,.25)
    b=depolarizing()
    sw=switch_choi(a,b)
    reference=choi_from_kraus(switch_kraus(kraus_from_choi(a),kraus_from_choi(b)),'CT.in','CT.out')
    np.testing.assert_allclose(sw.data,reference.data,atol=1e-11)


def test_swap_branches_with_control_x():
    # Switch(B,A) = X_control Switch(A,B) X_control on both input and output.
    a=noisy_unitary(H,.2);b=noisy_unitary(X,.4)
    c=np.kron(X,I2)
    swapped=switch_choi(b,a).data
    original=switch_choi(a,b).data
    conjugated=choi_from_kraus([c@k@c for k in switch_kraus(kraus_from_choi(a),kraus_from_choi(b))], 'CT.in','CT.out').data
    np.testing.assert_allclose(swapped,conjugated,atol=1e-11)


def test_sequential_multilinear_independent_slots():
    j0=unitary(I2);j1=unitary(X); jh=unitary(H);jz=unitary(Z)
    w=.3
    mixed=Choi((1-w)*j0.data+w*j1.data,'A1.in','A1.out',2,2)
    f=lambda a: sequential_four_slot([a,jh,jz,j0]).data
    np.testing.assert_allclose(f(mixed),(1-w)*f(j0)+w*f(j1),atol=1e-12)


def test_repeated_slots_diagonal_is_nonlinear():
    j0=unitary(I2);j1=unitary(X);t=.25
    mixture=Choi((1-t)*j0.data+t*j1.data,'A.in','A.out',2,2)
    f=lambda a,b: sequential_four_slot([a,unitary(I2),b,unitary(I2)]).data
    diag=f(mixture,mixture)
    affine=(1-t)*f(j0,j0)+t*f(j1,j1)
    assert np.linalg.norm(diag-affine)>1e-3
    target=((1-t)**2)*f(j0,j0) + t*(1-t)*(f(j0,j1)+f(j1,j0)) + (t**2)*f(j1,j1)
    np.testing.assert_allclose(diag,target,atol=1e-12)


def test_global_phase_does_not_change_choi():
    np.testing.assert_allclose(unitary(np.exp(.61j)*H).data,unitary(H).data,atol=1e-12)
