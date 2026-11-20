#!/usr/bin/env python3
"""Recheck actual exported FO1/FO2 conic witness without any solver call."""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from qclab.qcs01_su2_fo4_nontrivial_sdp import verify_report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('report',nargs='?',default='evidence/qcs01-su2-fo2-nontrivial-conic-local.json');a=p.parse_args()
    print(json.dumps(verify_report(json.loads(Path(a.report).read_text())),indent=2))
