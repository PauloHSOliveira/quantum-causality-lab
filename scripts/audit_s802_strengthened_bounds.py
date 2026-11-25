#!/usr/bin/env python3
"""Exact arithmetic corollaries; does not reconstruct interval matrices."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
from audit_s704_qccc_error_bound import audit as audit_s704, git_blob, require

ROOT=Path(__file__).resolve().parents[1]
B=F(412646679761716699228119109375,1368983420083973489278845917855744)
SQUARE=F(1,20000)
SUMMARY_BLOB="23da92e0ef5a0be59ffb2870e0bc6362ce3f47cc"
AUDIT_BLOB="7564c5a9bcc2e0995006b43ea7897031d7ea2b57"


def probability(x):
    x=F(x)
    require(0<=x<=1,"Noise parameter outside [0,1]")
    return x


def lower_bound(eta,lam,center=B):
    a,b=abs(probability(eta)-F(1,2)),abs(probability(lam)-F(1,2))
    require(0<center<=1,"Invalid center bound")
    return max(F(0),center-F(9,4)*(a+b))


def dephased_upper(eta,lam):
    return (1-F(3,4)*probability(eta)*probability(lam))/2


def derived(center):
    require(center==B,"Unexpected center lower bound")
    r=2*center/9
    l1=4*center/9
    local=center-F(9,2)*SQUARE
    upper=dephased_upper(F(1,2),F(1,2))
    require(local>F(764,10**7) and SQUARE<r and center<upper==F(13,32),
            "Refined arithmetic gate failed")
    return {
        "center_lower":str(center),"center_lower_display":float(center),
        "per_channel_half_diamond_noise_slope":"3/4",
        "adaptive_query_counts":[2,2],"noise_l1_coefficient":"9/4",
        "noise_linf_coefficient":"9/2",
        "open_l1_radius":str(l1),"open_l1_radius_display":float(l1),
        "open_linf_radius":str(r),"open_linf_radius_display":float(r),
        "closed_linf_radius":str(SQUARE),
        "closed_square_endpoints":[str(F(1,2)-SQUARE),str(F(1,2)+SQUARE)],
        "closed_square_lower":str(local),"closed_square_lower_display":float(local),
        "strict_positive_region":"abs(eta-1/2)+abs(lambda-1/2)<4*B/9",
        "center_dephased_strategy_worst_case_error":str(upper),
        "center_optimal_error_upper":str(upper),
        "optimal_error_determined":False,
    }


def audit(root=ROOT):
    root=Path(root)
    raw=(root/"evidence/s704-qccc-error-bound.json").read_bytes()
    require(git_blob(raw)==AUDIT_BLOB,"Archived bound blob mismatch")
    archived=json.loads(raw)
    fresh=audit_s704(root)
    require(fresh==archived,"Historical rational audit differs")
    raw=(root/"evidence/s801-reproduction-mac-recovered/summary.json").read_bytes()
    require(git_blob(raw)==SUMMARY_BLOB,"Reproduction summary blob mismatch")
    summary=json.loads(raw)
    result=summary["results"]
    require(summary["status"]=="S801_REPRODUCTION_PASS"
            and result["fresh_bound_at_least_archived"] is True
            and result["positive_sector_checks"]==108
            and result["optimizer_calls"]==0
            and result["fresh_half_diamond_lower"]==archived["half_diamond_worst_case_lower"],
            "Reproduction gate failed")
    return {
        "schema_version":"QCL-S8-02-STRENGTHENED-BOUNDS-1",
        "status":"S802_STRENGTHENED_BOUND_AUDIT_PASS",
        "archived_bound_git_blob":AUDIT_BLOB,
        "reproduction_summary_git_blob":SUMMARY_BLOB,
        **derived(F(archived["half_diamond_worst_case_lower"])),
        "conditional_on_archived_certificate_and_analytic_lemmas":True,
        "interval_reconstruction_replayed":False,"optimizer_calls":0,
        "independent_external_review":False,"novelty_established":False,
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(a.output.suffix==".json" and not a.output.exists(),"Use a new JSON output")
    result=audit()
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
