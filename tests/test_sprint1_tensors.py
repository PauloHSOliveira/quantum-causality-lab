import numpy as np
import pytest
from qclab.tensors import LabeledOperator, partial_trace, permute_labeled_axes


def test_named_partial_trace_bell_state():
    bell=np.array([1,0,0,1])/np.sqrt(2)
    op=LabeledOperator(np.outer(bell,bell),('R','T'),(2,2))
    np.testing.assert_allclose(partial_trace(op,('R',)).data,np.eye(2)/2)
    np.testing.assert_allclose(partial_trace(op,('T',)).data,np.eye(2)/2)
    assert partial_trace(op,('R','T'))==pytest.approx(1)


def test_permute_named_axes_preserves_operational_operator():
    a=np.array([[.7,.2j],[-.2j,.3]])
    b=np.diag([.2,.3,.5])
    original=LabeledOperator(np.kron(a,b),('qubit','qutrit'),(2,3))
    permuted=permute_labeled_axes(original,('qutrit','qubit'))
    np.testing.assert_allclose(permuted.data,np.kron(b,a))
    assert permuted.dimensions==(3,2)
    np.testing.assert_allclose(partial_trace(permuted,('qubit',)).data,b)
    np.testing.assert_allclose(permute_labeled_axes(permuted,('qubit','qutrit')).data,original.data)


def test_trace_of_a_subsystem_in_three_way_tensor():
    a=np.diag([.6,.4])
    b=np.diag([.1,.9])
    c=np.diag([.2,.3,.5])
    op=LabeledOperator(np.kron(np.kron(a,b),c),('A','B','C'),(2,2,3))
    kept=partial_trace(op,('B',))
    np.testing.assert_allclose(kept.data,np.kron(a,c),atol=1e-12)
    assert kept.labels==('A','C')


def test_named_operator_rejects_ambiguous_dimensions_and_invalid_labels():
    with pytest.raises(ValueError,match='distinct'):
        LabeledOperator(np.eye(4),('A','A'),(2,2))
    with pytest.raises(ValueError,match='Expected'):
        LabeledOperator(np.eye(2),('A','B'),(2,2))
    good=LabeledOperator(np.eye(4),('A','B'),(2,2))
    with pytest.raises(ValueError,match='exactly'):
        permute_labeled_axes(good,('A','C'))
    with pytest.raises(ValueError,match='must be unique'):
        partial_trace(good,('A','A'))
    with pytest.raises(TypeError,match='LabeledOperator'):
        partial_trace(np.eye(4),('A',))
