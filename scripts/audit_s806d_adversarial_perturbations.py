"""Perturb assembled dual blocks, never the archived files.

Conditional on S8.4b enclosures and S8.6b spectral bounds.
No physical-channel perturbation or coefficient reconstruction.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha1
import json
from pathlib import Path
import numpy as np
from audit_s806b_spectral_slack import (ROOT,ARCHIVE,MARGIN,SHIFT,SCOPE,
    load_report,load_sector,digest)
from s804_integer_psd import (A_BITS,U_BITS,integer_array,hermitian,norm_inf,
    certify,require)

SLACK=ROOT/"evidence/s806b-spectral-slack.json"
SLACK_BLOB="a14fe9d6cb5af929cb2912888193e2c8ad38cd82"
G=2**A_BITS


def ceil_grid(x):
    x=F(x)*G
    return -(-x.numerator//x.denominator)


def plans(mu,margin):
    mu,margin=F(mu),F(margin)
    require(mu>0 and margin>0,"Invalid premises")
    alpha=mu+margin/128
    shift=ceil_grid(alpha-mu+mu/4)
    out=[("fixed",mu/2,0,margin/2),
         ("adjusted",alpha,shift,margin/4)]
    for name,a,s,b in out:
        require(mu-a+F(s,G)>0 and margin-64*F(s,G)-b>0,
                "Insufficient joint budget")
    return out


def checked_i64(a):
    require(all(-(2**63)<=int(x)<2**63 for x in a.flat),"Grid overflow")
    return np.asarray(a,dtype=np.int64)


def perturb(arrays,weight,alpha,shift_grid):
    """Exact Hermitian negative diagonal plus disjoint complex off-diagonal pairs."""
    require(type(weight) is int and weight>0 and F(alpha)>=0
            and type(shift_grid) is int and shift_grid>=0,"Invalid perturbation")
    real,imag,rad=arrays
    n=len(real)
    cap=int(F(alpha)*weight*G)
    require(cap>=4,"Perturbation too small on grid")
    d=np.zeros((n,n),dtype=object);e=np.zeros_like(d)
    diag=cap//2;off=(cap-diag)//2
    for i in range(n):d[i,i]=-diag
    for i in range(0,n-1,2):
        d[i,i+1]=d[i+1,i]=off
        e[i,i+1]=off;e[i+1,i]=-off
    require(hermitian((d,e)),"Non-Hermitian perturbation")
    actual=F(norm_inf((d,e)),G*weight)
    require(0<actual<=alpha,"Perturbation exceeds budget")
    rr=integer_array(real)+d;ii=integer_array(imag)+e
    for i in range(n):rr[i,i]+=shift_grid*weight
    return (checked_i64(rr),checked_i64(ii),rad.copy()),actual


def negative_controls(arrays):
    n=len(arrays[0])
    p=np.eye(n,dtype=np.int64)*2**U_BITS
    z=np.zeros_like(p)
    singular=p.copy();singular[-1,-1]=0
    s=certify(*arrays,proposal=(singular,z))
    require(s["positive_verified"] is False,"Singular proposal accepted")
    real,imag,rad=(a.copy() for a in arrays)
    # A strictly negative diagonal for every enclosed Hermitian matrix.
    real[0,0]=checked_i64(np.array([-int(rad[0,0])-G],dtype=object))[0]
    require(int(real[0,0])+int(rad[0,0])==-G,"Negative diagonal not established")
    bad=certify(real,imag,rad,proposal=(p,z))
    require(bad["positive_verified"] is False,"Nonpositive matrix accepted")
    malformed=imag.copy();malformed[0,0]=1
    rejected=False
    try:certify(real,malformed,rad,proposal=(p,z))
    except ValueError:rejected=True
    require(rejected,"Non-Hermitian enclosure accepted")
    return {"singular_proposal_rejected":True,"negative_diagonal_rejected":True,
            "negative_diagonal_upper":"-1","nonhermitian_enclosure_rejected":True,
            "singular_gate_reason":s["reason"],"negative_gate_reason":bad["reason"]}


def load_slack(old,report_hash):
    raw=SLACK.read_bytes()
    require(sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==SLACK_BLOB,
            "Pinned slack report changed")
    b=json.loads(raw)
    require(b["status"]=="S806B_CONDITIONAL_SPECTRAL_SLACK_PASS"
            and b["proof_scope"]==SCOPE and b["source_report_sha256"]==report_hash
            and F(b["margin_lower"])==MARGIN and b["sectors_checked"]==36,
            "Invalid slack scope")
    for p,h in b["source_sha256"].items():require(digest(ROOT/p)==h,"Slack source changed")
    require(len(b["sector_checks"])==36,"Wrong slack inventory")
    for x,y in zip(b["sector_checks"],old["sector_checks"]):
        require((x["order"],x["twice_spin"],x["dimension"],x["enclosure_sha256"])==
                (y["order"],y["twice_spin"],y["dimension"],y["sha256"]),"Wrong slack sector")
        u=F(x["total_upper"]);gap=F(x["congruence_gap_lower"])
        q=F(x["proposal_operator_norm_squared_upper"])
        lower=F(x["shifted_matrix_lambda_min_lower"])
        require(x["positive_verified"] is True and 0<=u<1 and q>0
                and F(x["residual_upper"])+F(x["perturbation_upper"])==u
                and gap==1-u and lower*q==gap
                and F(x["weighted_lambda_min_lower"])*(x["twice_spin"]+1)==lower,
                "Invalid spectral arithmetic")
    mu=min(F(x["weighted_lambda_min_lower"]) for x in b["sector_checks"])
    require(mu==F(b["global_weighted_spectral_lower"])>0,"Wrong global slack")
    return mu,digest(SLACK)


def audit():
    old,h=load_report();mu,sh=load_slack(old,h)
    configs=plans(mu,MARGIN);rows=[];controls=None
    for x in old["sector_checks"]:
        arrays=load_sector(x);w=x["twice_spin"]+1
        for name,alpha,shift,beta in configs:
            changed,actual=perturb(arrays,w,alpha,shift)
            gate=certify(*changed)
            require(gate["positive_verified"] is True,"Perturbed PSD gate inconclusive")
            u=F(gate["total_upper"])
            require(0<=u<1 and F(gate["residual_upper"])+F(gate["perturbation_upper"])==u
                    and F(gate["congruence_gap_lower"])==1-u,"Invalid perturbed gate")
            row={"case":name,"order":x["order"],"twice_spin":x["twice_spin"],
                 "enclosure_sha256":x["sha256"],"weight":w,
                 "actual_weighted_row_norm_upper":str(actual),**gate}
            rows.append(row);print(json.dumps(row),flush=True)
        if controls is None and x["dimension"]==4:
            controls=negative_controls(arrays)
    require(len(rows)==72 and controls is not None,"Incomplete coverage")
    _,h2=load_report();mu2,sh2=load_slack(old,h2)
    require((h2,mu2,sh2)==(h,mu,sh),"Input report changed")
    for x in old["sector_checks"]:
        require(digest(ARCHIVE/x["file"])==x["sha256"],"Archive changed during experiment")
    cases=[]
    for name,alpha,shift,beta in configs:
        cases.append({"case":name,"weighted_H_budget":str(alpha),
                      "downward_shift":str(F(shift,G)),"new_shift":str(SHIFT-F(shift,G)),
                      "synthetic_rhs_increase":str(beta),
                      "retained_margin_lower":str(MARGIN-64*F(shift,G)-beta),
                      "analytic_weighted_slack_lower":str(mu-alpha+F(shift,G)),
                      "positive_sectors":36})
    return {"schema":"QCL-S806D-ADVERSARIAL-PERTURBATIONS-1",
            "status":"S806D_CONDITIONAL_PERTURBATION_AUDIT_PASS","proof_scope":SCOPE,
            "source_report_sha256":h,"slack_report_sha256":sh,
            "source_sha256":{p:digest(ROOT/p) for p in (
                "scripts/audit_s806d_adversarial_perturbations.py",
                "scripts/audit_s806b_spectral_slack.py","scripts/s804_integer_psd.py")},
            "global_weighted_spectral_lower":str(mu),"original_margin_lower":str(MARGIN),
            "positive_checks":72,"cases":cases,"negative_controls":controls,
            "sector_checks":rows,"conditional_on_archived_enclosures":True,
            "assembled_dual_blocks_perturbed":True,"raw_channel_coefficients_perturbed":False,
            "synthetic_rhs_not_reconstructed":True,"coefficient_reconstruction_replayed":False,
            "floating_acceptance_gate":False,"optimizer_calls":0,
            "independent_external_review":False,"novelty_established":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();require(not a.output.exists(),"Use fresh output")
    result=audit()
    with a.output.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    print(json.dumps({k:v for k,v in result.items() if k!="sector_checks"},indent=2))
