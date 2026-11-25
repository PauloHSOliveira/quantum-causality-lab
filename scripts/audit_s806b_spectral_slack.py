"""Replay integer PSD gate on pinned S8.4b enclosures; bound spectral slack.

No coefficient reconstruction or optimizer. Bounds are conditional on the
archived enclosures and the analytic reduction. Fresh numerical proposals
are untrusted and accepted only through exact integer inequalities.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256,sha1
import json
from pathlib import Path
import zipfile
import numpy as np
from s804_integer_psd import (A_BITS,U_BITS,certify,validate_enclosure,
    propose,integer_array,dagger,norm_inf,require)

ROOT=Path(__file__).resolve().parents[1]
ARCHIVE=ROOT/"evidence/s804b-full-certificate"
REPORT_BLOB="243cca39dfdc603899946fb0f823259163460fbe"
SHIFT=F(-294628837633219,2**55)
MARGIN=F(1208925819614404382455,2**80)
ORDERS=("AABB","ABAB","ABBA","BAAB","BABA","BBAA")
DIMS=(168,360,300,140,36,4)
SCOPE="QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"


def digest(p):return sha256(p.read_bytes()).hexdigest()


def spectral_bound(total,proposal):
    """lambda_min(A) >= (1-total)/||Q||_2^2, with exact norm upper."""
    total=F(total)
    require(0<=total<1,"Congruence not strictly positive")
    require(len(proposal)==2,"Invalid proposal")
    p=tuple(integer_array(x) for x in proposal)
    require(p[0].ndim==2 and p[0].shape==p[1].shape and
            p[0].shape[0]==p[0].shape[1] and p[0].shape[0]>0,"Bad proposal shape")
    q2=F(norm_inf(p)*norm_inf(dagger(p)),2**(2*U_BITS))
    require(q2>0,"Zero proposal norm")
    return (1-total)/q2,q2


def certify_slack(arrays,proposal=None):
    a,_=validate_enclosure(*arrays)
    p=propose(a) if proposal is None else proposal
    require(p is not None,"No numerical proposal")
    result=certify(*arrays,proposal=p)
    require(result["positive_verified"] is True,"Exact PSD gate inconclusive")
    u=F(result["total_upper"])
    require(F(result["residual_upper"])+F(result["perturbation_upper"])==u
            and F(result["congruence_gap_lower"])==1-u,"Invalid exact gate")
    lower,q2=spectral_bound(u,p)
    return {**result,"proposal_operator_norm_squared_upper":str(q2),
            "shifted_matrix_lambda_min_lower":str(lower)}


def budget(mu,margin,alpha,beta):
    """Bounds on weighted H perturbations and scalar RHS increase.

    A downward shift by max(0,alpha-mu) maintains PSD. The margin
    bound then loses at most 64 times that shift plus beta.
    """
    mu,margin,alpha,beta=map(F,(mu,margin,alpha,beta))
    require(mu>0 and margin>0 and alpha>=0 and beta>=0,"Invalid budget")
    loss=max(F(0),alpha-mu)
    return margin-64*loss-beta


def load_report():
    p=ARCHIVE/"result.json";raw=p.read_bytes()
    require(sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==REPORT_BLOB,
            "Pinned archive report changed")
    r=json.loads(raw)
    require(r["proof_scope"]==SCOPE and r["status"]=="S804B_INDEPENDENT_ARITHMETIC_CERTIFIED"
            and r["rigorous_certificate"] is True and r["positive_sectors"]==36
            and r["trace"]==64 and r["eta"]==r["lambda"]==.5
            and F(r["shift"])==SHIFT and F(r["margin_lower"])==MARGIN
            and 64*SHIFT-F(r["rhs_upper"])==MARGIN,"Invalid archive scope")
    require(r["coefficient_reconstruction_uses_flint"] is False
            and r["psd_gate_uses_flint"] is False and r["optimizer_calls"]==0,
            "Unexpected archive arithmetic")
    for path,h in r["source_sha256"].items():
        require(digest(ROOT/path)==h,"Archived source changed: "+path)
    expected=[(o,2*j,d) for o in ORDERS for j,d in enumerate(DIMS)]
    require([(x["order"],x["twice_spin"],x["dimension"]) for x in r["sector_checks"]]==expected,
            "Wrong sector inventory")
    return r,digest(p)


def load_sector(row):
    name=f"sector-{row['order']}-{row['twice_spin']}.npz"
    require(row["file"]==name,"Wrong archive filename")
    p=ARCHIVE/name
    require(p.stat().st_size==row["bytes"] and digest(p)==row["sha256"],"Archive sector changed")
    with zipfile.ZipFile(p) as z:
        require(sorted(z.namelist())==["imag.npy","radius.npy","real.npy"]
                and sum(x.file_size for x in z.infolist())<=4*1024**2,"Invalid archive members")
    with np.load(p,allow_pickle=False) as a:
        arrays=tuple(a[k] for k in ("real","imag","radius"))
    require(all(x.shape==(row["dimension"],)*2 for x in arrays),"Wrong sector dimensions")
    return arrays


def audit():
    r,report_hash=load_report();rows=[]
    for row in r["sector_checks"]:
        arrays=load_sector(row)
        result=certify_slack(arrays)
        lower=F(result["shifted_matrix_lambda_min_lower"])
        weight=row["twice_spin"]+1
        out={"order":row["order"],"twice_spin":row["twice_spin"],
             "enclosure_sha256":row["sha256"],"weight":weight,
             "weighted_lambda_min_lower":str(lower/weight),**result}
        rows.append(out);print(json.dumps(out),flush=True)
    worst=min(rows,key=lambda x:F(x["weighted_lambda_min_lower"]))
    mu=F(worst["weighted_lambda_min_lower"])
    alpha=mu/2;beta=MARGIN/2
    guaranteed=budget(mu,MARGIN,alpha,beta)
    require(guaranteed==MARGIN/2>0,"Budget failed")
    _,after=load_report()
    require(after==report_hash,"Report changed")
    for row in r["sector_checks"]:
        require(digest(ARCHIVE/row["file"])==row["sha256"],"Sector changed during replay")
    return {"schema":"QCL-S806B-SPECTRAL-SLACK-1","status":"S806B_CONDITIONAL_SPECTRAL_SLACK_PASS",
            "proof_scope":SCOPE,"source_report_sha256":report_hash,
            "source_sha256":{p:digest(ROOT/p) for p in (
                "scripts/audit_s806b_spectral_slack.py","scripts/s804_integer_psd.py")},
            "sectors_checked":36,"sector_checks":rows,"margin_lower":str(MARGIN),
            "global_weighted_spectral_lower":str(mu),
            "worst_order":worst["order"],"worst_twice_spin":worst["twice_spin"],
            "example_weighted_H_perturbation_budget":str(alpha),
            "example_rhs_increase_budget":str(beta),
            "example_retained_margin_lower":str(guaranteed),
            "fixed_shift_joint_budget_rule":"alpha<=mu and beta<margin",
            "adjusted_shift_joint_budget_rule":"64*max(0,alpha-mu)+beta<margin",
            "coefficient_reconstruction_replayed":False,"psd_gate_replayed":True,
            "conditional_on_archived_enclosures":True,"floating_acceptance_gate":False,
            "optimizer_calls":0,"independent_external_review":False,"novelty_established":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    require(not a.output.exists(),"Use a fresh output")
    result=audit()
    with a.output.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    print(json.dumps({k:v for k,v in result.items() if k!="sector_checks"},indent=2))
