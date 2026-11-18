"""Explicitly labelled finite-dimensional operators, QCL-MATH-001/v0.2.1.

The metadata order is the same for row and column indices. Neither a
permutation nor a partial trace can silently infer a physical tensor axis.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class LabeledOperator:
    data: np.ndarray
    labels: tuple[str, ...]
    dimensions: tuple[int, ...]

    def __post_init__(self):
        labels = tuple(self.labels)
        dimensions = tuple(self.dimensions)
        if not labels or len(labels) != len(dimensions):
            raise ValueError('One dimension per physical subsystem is required')
        if len(set(labels)) != len(labels) or any(not isinstance(s, str) or not s for s in labels):
            raise ValueError('Subsystem labels must be distinct nonempty strings')
        if any(not isinstance(d, int) or isinstance(d, bool) or d < 1 for d in dimensions):
            raise ValueError('Subsystem dimensions must be positive integers')
        data = np.asarray(self.data, dtype=np.complex128)
        d = int(np.prod(dimensions))
        if data.shape != (d, d):
            raise ValueError(f'Expected a ({d},{d}) operator, got {data.shape}')
        if not np.all(np.isfinite(data)):
            raise ValueError('Operator entries must be finite')
        object.__setattr__(self, 'data', data.copy())
        object.__setattr__(self, 'labels', labels)
        object.__setattr__(self, 'dimensions', dimensions)


def permute_labeled_axes(op: LabeledOperator, order: tuple[str, ...]) -> LabeledOperator:
    """Reorder ket and bra tensor axes together, preserving the represented map."""
    if not isinstance(op, LabeledOperator):
        raise TypeError('A LabeledOperator is required to preserve physical axis metadata')
    order = tuple(order)
    if len(order) != len(op.labels) or set(order) != set(op.labels):
        raise ValueError('Permutation must contain exactly the original subsystem labels')
    n = len(order)
    indices = tuple(op.labels.index(label) for label in order)
    shape = op.dimensions + op.dimensions
    tensor = op.data.reshape(shape).transpose(indices + tuple(n + k for k in indices))
    new_dims = tuple(op.dimensions[k] for k in indices)
    d = int(np.prod(new_dims))
    return LabeledOperator(tensor.reshape(d, d), order, new_dims)


def partial_trace(op: LabeledOperator, trace_labels: tuple[str, ...]) -> LabeledOperator | complex:
    """Trace only named subsystems; return complex scalar when all are traced."""
    if not isinstance(op, LabeledOperator):
        raise TypeError('A LabeledOperator is required to trace named systems')
    trace_labels = tuple(trace_labels)
    if len(set(trace_labels)) != len(trace_labels) or not set(trace_labels).issubset(op.labels):
        raise ValueError('Trace labels must be unique and belong to the operator')
    if not trace_labels:
        return op
    tensor = op.data.reshape(op.dimensions + op.dimensions)
    labels = list(op.labels)
    dims = list(op.dimensions)
    for label in trace_labels:
        k = labels.index(label)
        tensor = np.trace(tensor, axis1=k, axis2=k + len(labels))
        labels.pop(k)
        dims.pop(k)
    if not labels:
        return complex(tensor)
    d = int(np.prod(dims))
    return LabeledOperator(tensor.reshape(d, d), tuple(labels), tuple(dims))
