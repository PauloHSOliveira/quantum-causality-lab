#!/usr/bin/env python3
"""Sprint 4.18: lazy FO4 pointwise affine equality and adjoint audit."""
import argparse,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_covariance import su2
from qclab.qcs01_su2_reduced import coherent_control_bypass_blocks
from qclab.qcs01_fo4_pair_operator import make_pair_operator,equality_inventory

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',default='evidence/s418-fo4-affine-oracle.json')
    a=p.parse_args();op=make_pair_operator('ABAB',su2([.4,.3,.2,.1]),su2([.5,-.1,.2,.4]),.125,.25)
    rng=np.random.default_rng(418)
    y=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    blocks=coherent_control_bypass_blocks(4)
    info=equality_inventory()
    info.update({'pair_evaluated':True,'order':'ABAB','example_noise_eta':.125,
                 'example_noise_lam':.25,'noise_values_not_frozen':True,
                 'candidate':op.residual_metrics(blocks),
                 'adjoint_pairing_absolute_error':float(op.pairing_error(blocks,y)),
                 'solver_executed':False})
    path=Path(a.output);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(info,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(info,indent=2,allow_nan=False))
