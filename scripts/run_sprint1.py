#!/usr/bin/env python3
"""Deterministic Sprint 1 reference fixtures (no SDP, no scientific claim of novelty)."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from qclab.channels import (
    I2, X, H, Z, unitary, noisy_unitary, depolarizing, switch_choi,
    is_cptp,
)
from qclab.representations import (
    unitary_from_axis_angle, bloch_action, pauli_transfer_matrix,
)
from qclab.superchannels import simulate_switch_with_known_channel
from qclab.distances import half_diamond_unitary_vs_depolarizing

CORE = sorted((ROOT / 'src/qclab').glob('*.py'))


def source_hashes():
    return {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest() for f in CORE}


def main():
    fixtures=[]
    axis=[0.0,0.0,1.0]
    angle=np.pi / 2
    state=[1.0,0.0,0.0]
    u=unitary_from_axis_angle(axis,angle)
    su2_matrix_pairs=[[[round(float(z.real),15), round(float(z.imag),15)] for z in row] for row in u]
    for eta in (0.0,0.5,1.0):
        channel=noisy_unitary(u,eta, name='A')
        output=bloch_action(channel,state)
        expected=np.array([0.,1.-eta,0.])
        np.testing.assert_allclose(output,expected,atol=2e-15)
        fixtures.append({'eta':eta, 'input_bloch':state,
                         'output_bloch':np.round(output,15).tolist(),
                         'ptm':np.round(pauli_transfer_matrix(channel),15).tolist(),
                         'channel_is_cptp':bool(is_cptp(channel)),
                         'evidence_level':'MODEL_EXACT',
                         'explanation':'Analytic Bloch model, numerically validated fixture'})
    a=noisy_unitary(H,.5,name='A')
    b=noisy_unitary(Z,.45,name='B')
    constructed=simulate_switch_with_known_channel(a,b)
    target=switch_choi(a,b)
    gap=float(np.linalg.norm(constructed.data-target.data,ord='fro'))
    if gap > 1e-10:
        raise AssertionError(f'Known-channel switch Stinespring mismatch {gap}')
    result={'project':'Quantum Causality Lab', 'sprint':1,
            'version':'0.1.0a1','conventions_id':'QCL-MATH-001/v0.2.1',
            'stage':'SCIENCE_CORE_TESTED; NO_QC_CC_RESULT',
            'source_sha256':source_hashes(),
            'bloch_scene':{'axis':axis,'angle_radians':float(angle),
                           'angle_convention':'physical Bloch SO(3) rotation angle; SU(2) U=exp(-i theta n.sigma/2)',
                           'su2_matrix_complex_pairs':su2_matrix_pairs,
                           'input':state,'snapshots':fixtures},
            'switch_known_channel_oracle':{
                'a_eta':.5,'b_eta':.45,'same_choi_dimension':16,
                'frobenius_distance':gap,'method':'known Stinespring dilation with one unknown use',
                'black_box_query_budget':{'unknown':1,'known':0},
                'controlled_known_dilation_gates':2,
                'scope':'known B only; does not simulate two unknown boxes'},
            'analytic_reference':{'half_diamond_unitary_vs_depolarizing_qubit':
                                  half_diamond_unitary_vs_depolarizing(2)},
            'evidence_classification':{
                'analytic_reference':'PROVEN_MATH',
                'bloch_fixture':'MODEL_EXACT',
                'unit_test_outputs':'NUMERICAL_ESTIMATE',
                'general_qc_cc_impossibility':'UNKNOWN'},
            'pending':['S0-P0-05 full QC-CC proposition-5 transcription',
                       'S0-P0-09 independent MATLAB baseline reproduction',
                       'S0-P0-06 capacity gate model',
                       'S2 final 35-basis selection hash',
                       'SDP-independent dual certification']}
    dst=ROOT/'evidence/sprint1-audit.json'
    dst.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    scene=ROOT/'evidence/bloch-scene-fixture.json'
    scene.write_text(json.dumps({'model':'Bloch',
                                 'conventions_id':result['conventions_id'],
                                 'evidence_level':'MODEL_EXACT',
                                 **result['bloch_scene']},indent=2,sort_keys=True)+'\n')
    print(json.dumps({'audit':str(dst.relative_to(ROOT)),
                      'scene':str(scene.relative_to(ROOT)),
                      'known_B_choi_gap_fro':gap,'n_bloch_snapshots':len(fixtures)},indent=2))


if __name__=='__main__':main()
