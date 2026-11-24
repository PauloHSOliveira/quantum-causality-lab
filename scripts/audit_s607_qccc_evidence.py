#!/usr/bin/env python3
"""Audit archived S6 evidence; not a new interval reconstruction."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from audit_s506_mix_evidence import scope,endpoints,check_sources
from audit_s431_all_fo_evidence import dyadic,require

ROOT=Path(__file__).resolve().parents[1]
STEMS=("s605-qccc-intensive","s652-qccc-continuation","s653-qccc-dual-polish")
WITNESSES=tuple(s+e for s,e in zip(STEMS,(".qccc.npz",".qccc.npz",".dual.npz")))
SCHEMAS=("QCL-S6-05-QCCC-AUGMENTED-1","QCL-S6-05-2-QCCC-CONTINUATION-1","QCL-S6-05-3-QCCC-DUAL-POLISH-1")
REPORT_HASH="4caaec3175fc70206899827710bfef72d3e1a4c9cc2b7dba606fabfb1a9a5c03"
WITNESS_HASH="058d654f89d17edd34024451ef1094ce8b919f505eab759204d0d0a3ead1026f"
CERT_SOURCE={
    "scripts/verify_qcs01_qccc_ball_certificate.py":"4762123b92bec871594d399b714e501753d3a4e6c54212f8c2f60f0f7e393af5",
    "src/qclab/qcs01_fo4_ball_certificate.py":"8d07897d65582d0519324d681a7659dd4240cfb3100afd0fa460ba075f6b91cc",
    "src/qclab/qcs01_fo4_order_ball_certificate.py":"82cfc628b6adc850dc418f7e45c3330c80efbcb028ec7237e62dd0f503c4e7b3",
    "src/qclab/qcs01_mix_ball_certificate.py":"3ea6682274c071caee51e6c81ffdc627a6e843c7672199f1792eb789f88a1936",
    "src/qclab/qcs01_qccc_ball_certificate.py":"b67b30d1ec9835a01cba5899605423076a3f33077f451a1a2c80d1ff834ba78f",
}
SHIFT=Fraction(-294628837633219,2**55)
MARGINS={96:Fraction(79228162514249606251798871,2**96),
         160:Fraction(1461501637330631172912651775455501224600629417,2**160)}
TEST_COUNTS={"tree":22,"causal":20,"reductions":12,"operator":14,
             "augmented":9,"continuation":6,"dual_polish":8,"ball_certificate":14}


def check_certificate(c,bits):
    scope(c)
    require(c["schema_version"]=="QCL-S6-06-QCCC-BALL-CERTIFICATE-1"
            and c["precision_bits"]==bits
            and c["proof_scope"]=="QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION",
            "Certificate scope mismatch")
    require(c["status"]=="QCCC_EXCLUSION_CERTIFIED"
            and c["rigorous_certificate"] is True and c["margin_strictly_positive"] is True
            and c["qc_cc_feasibility"]==c["qcs01_status"]=="EXCLUDED"
            and c["optimizer_calls"]==0 and c["worker_spawned"] is True
            and c["monitor"]["worker_exit_code"]==0 and c["monitor"]["termination_reason"] is None
            and c["worker_checkpoint"]["stage"]=="CERTIFICATE_CHECK_COMPLETED"
            and c["worker_checkpoint"]["status"]==c["status"],"Incomplete certificate")
    require(c["input_report_sha256"]==REPORT_HASH and c["input_witness_sha256"]==WITNESS_HASH
            and c["certificate_source_sha256"]==CERT_SOURCE,"Certificate provenance mismatch")
    lower,sector,equals=endpoints(c)
    require(dyadic(c["shift_exact_dyadic"])==SHIFT and lower==MARGINS[bits] and equals,
            "Published exact shift or margin mismatch")
    return {"precision_bits":bits,"exact_conservative_lower":str(lower),
            "minimum_reported_sector_endpoint":str(sector),"positive_sector_checks":36,
            "computed_equals_recorded":equals}


def check_full_tests(raw):
    root=ET.fromstring(raw)
    suites=[root] if root.tag=="testsuite" else root.findall("testsuite")
    require(len(suites)==1,"Unexpected JUnit suite inventory")
    s=suites[0];cases=s.findall("testcase")
    require(len(cases)==int(s.attrib["tests"]) and
            int(s.attrib["errors"])==int(s.attrib["failures"])==0,
            "Consolidated test suite failed")
    require(len(cases)>=855,"Incomplete consolidated suite")
    require(not any(c.find("error") is not None or c.find("failure") is not None for c in cases),
            "Consolidated testcase failure")
    skipped=sum(c.find("skipped") is not None for c in cases)
    require(skipped==int(s.attrib["skipped"]),"JUnit skipped count mismatch")
    checked={}
    for name,count in TEST_COUNTS.items():
        module="test_qcs01_qccc_"+name
        matches=[c for c in cases if c.attrib.get("classname","").split(".")[-1]==module]
        require(len(matches)==count and len({c.attrib["name"] for c in matches})==count
                and all(c.find("skipped") is None for c in matches),
                "Incomplete or skipped QC-CC tests: "+name)
        checked[name]=count
    return {"tests":len(cases),"passed":len(cases)-skipped,"skipped":skipped,
            "qc_cc_tests_passed":sum(checked.values()),"qc_cc_modules":checked}


def audit(root=ROOT):
    root=Path(root)
    hashes={}
    def read(name):
        data=(root/"evidence"/name).read_bytes()
        hashes[name]=sha256(data).hexdigest()
        return data
    check_sources(root,CERT_SOURCE)
    reports=[]
    for i,(stem,witness) in enumerate(zip(STEMS,WITNESSES)):
        name=stem+".json"
        r=json.loads(read(name))
        read(witness)
        scope(r)
        require(r["schema_version"]==SCHEMAS[i] and r["config"]["pair_count"]==8
                and r["pairing_convention"]=="UNSCALED_REAL_FROBENIUS_TWICE_SPIN_KEYS_ADAPTIVE_ROOT_RHS"
                and r["rigorous_certificate"] is False
                and r["qc_cc_feasibility"]==r["qcs01_status"]=="UNKNOWN",
                "Numeric scope mismatch")
        require(r["witness_file"]==witness and r["witness_sha256"]==hashes[witness],
                "Witness hash mismatch")
        check_sources(root,r["source_sha256"])
        if i:
            o=r["origin"];p=STEMS[i-1]+".json";w=WITNESSES[i-1]
            require(o["report_file"]==p and o["report_sha256"]==hashes[p]
                    and o["witness_file"]==w and o["witness_sha256"]==hashes[w],"Broken origin chain")
        reports.append(r)
    r=reports[-1]
    require(hashes[STEMS[-1]+".json"]==REPORT_HASH and hashes[WITNESSES[-1]]==WITNESS_HASH,
            "Not the certified polished witness")
    require(r["status"]=="NUMERIC_SEPARATION_CANDIDATE" and r["fixed_switch_multiplier"] is True
            and r["best_dual"]["raw_dual_margin"]>0,"Missing positive candidate")
    replay=json.loads(read(STEMS[-1]+"-replay.json"))
    require(replay["status"]==r["status"] and replay["valid_provenance"] is True
            and replay["numerical_witness_verified"] is True
            and replay["fixed_switch_multiplier_verified"] is True
            and replay["origin_numerically_replayed"] is True
            and replay["verifier_search_calls"]==0 and replay["rigorous_certificate"] is False
            and replay["qc_cc_feasibility"]==replay["qcs01_status"]=="UNKNOWN","Invalid numeric replay")
    certs=[check_certificate(json.loads(read(f"s606-qccc-certificate-{b}bit.json")),b)
           for b in (96,160)]
    tests=check_full_tests(read("s607-consolidated-tests.xml"))
    return {"schema_version":"QCL-S6-07-QCCC-ARCHIVE-AUDIT-1","status":"QCCC_ARCHIVE_AUDIT_PASS",
            "artifact_sha256":hashes,"certificates":certs,"certificate_count":2,
            "positive_sector_endpoint_checks":72,"common_shift":str(SHIFT),
            "consolidated_tests":tests,"qc_cc_feasibility":"EXCLUDED_CONDITIONAL_ON_ESTABLISHED_REDUCTION_AND_CERTIFICATES",
            "qcs01_status":"EXCLUDED_CONDITIONAL_ON_ESTABLISHED_REDUCTION_AND_CERTIFICATES",
            "interval_reconstruction_replayed":False,"optimization_history_verified":False,
            "independent_reduction_audit_completed":False,"novelty_established":False}


if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
