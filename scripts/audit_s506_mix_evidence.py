#!/usr/bin/env python3
"""S5.6 immutable MIX archive audit, not a new interval reconstruction."""
from fractions import Fraction
from hashlib import sha1, sha256
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from audit_s431_all_fo_evidence import dyadic, require, PAIRS, DIMS

ROOT=Path(__file__).resolve().parents[1]
BASE_COMMIT="3b24faf849db1c4a59b440c10cf586214ccf7959"
ORDERS=("AABB","ABAB","ABBA","BAAB","BABA","BBAA")
THRESHOLD=Fraction(999,1000000)
STEMS=("s504-mix-intensive","s542-mix-continuation","s543-mix-dual-polish")
WITNESSES=tuple(s+e for s,e in zip(STEMS,(".mix.npz",".mix.npz",".dual.npz")))
CERTIFICATES={b:f"s505-mix-certificate-{b}bit.json" for b in (96,160)}
BLOBS={
    "s504-mix-intensive.json":"b038945b00b030b6fd2c31881b2a6a375d7ebed9",
    "s504-mix-intensive.mix.npz":"af6404efd4e335f23aa1a23f41639a93774effa0",
    "s542-mix-continuation.json":"e739ef3fff737a83b8bf66bf197afb819e571e82",
    "s542-mix-continuation.mix.npz":"19a3c0927ce16ae3217edbba56c574eab3afa39c",
    "s543-mix-dual-polish.json":"174e0715c23d2e16ed4dcd3f80c69a05db54b3a6",
    "s543-mix-dual-polish.dual.npz":"772f45ce472107b83157edfb0d3f55f61054ba98",
    "s543-mix-dual-polish-replay.json":"0b596a163c3f3db3cc7b58b337c5927af6a5ef53",
    "s505-mix-certificate-96bit.json":"b1458c8f42a3c42bfcd3d0a7b0532906f8b162f3",
    "s505-mix-certificate-160bit.json":"7e7f6b879256a83448928f0dbd6299fe2f77f122",
    "s505-mix-certification-tests.xml":"ba98f3c22f5575e4169a31f9ee3e8d055ea9810a",
    "s506-consolidated-tests-retry.xml":"a7e27889010f26531854b8a3f93e95205fc38299",
}
CERT_SOURCE={
    "scripts/verify_qcs01_mix_ball_certificate.py":"7ffcb4e584973b51148c652b50dc2829a742bad9bcc378973e18984f5b5b04e2",
    "src/qclab/qcs01_fo4_ball_certificate.py":"8d07897d65582d0519324d681a7659dd4240cfb3100afd0fa460ba075f6b91cc",
    "src/qclab/qcs01_fo4_order_ball_certificate.py":"82cfc628b6adc850dc418f7e45c3330c80efbcb028ec7237e62dd0f503c4e7b3",
    "src/qclab/qcs01_mix_ball_certificate.py":"3ea6682274c071caee51e6c81ffdc627a6e843c7672199f1792eb789f88a1936",
}


def scope(c):
    require(c["eta"]==c["lambda"]==.5 and c["pairs"]==PAIRS
            and c["order_types"]==list(ORDERS), "Problem scope mismatch")


def endpoints(c):
    require(c["trace"]==64, "Trace mismatch")
    recorded=dyadic(c["margin_lower_endpoint"])
    computed=64*dyadic(c["shift_exact_dyadic"])-dyadic(c["rhs_upper_endpoint"])
    conservative=min(recorded,computed)
    require(conservative>THRESHOLD, "Insufficient exact common margin")
    rows=c["sector_checks"]
    expected=[(o,j,d) for o in ORDERS for j,d in enumerate(DIMS)]
    require([(x["order"],x["spin"],x["dimension"]) for x in rows]==expected,
            "Missing, duplicated or reordered sector")
    bounds=[dyadic(x["congruence_row_margin_endpoint"]) for x in rows]
    require(all(x["positive_congruence_verified"] is True for x in rows)
            and min(bounds)>0,"Nonpositive congruence sector")
    return conservative,min(bounds),computed==recorded


def check_certificate(c,bits,report_hash,witness_hash):
    scope(c)
    require(c["schema_version"]=="QCL-S5-05-MIX-BALL-CERTIFICATE-1"
            and c["precision_bits"]==bits
            and c["proof_scope"]=="MIX_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_SU2_CAUSAL_REDUCTION",
            "Certificate scope mismatch")
    require(c["status"]=="MIX_EXCLUSION_CERTIFIED"
            and c["rigorous_certificate"] is True and c["margin_strictly_positive"] is True
            and c["mix_feasibility"]=="EXCLUDED"
            and c["qc_cc_feasibility"]==c["qcs01_status"]=="UNKNOWN"
            and c["optimizer_calls"]==0 and c["worker_spawned"] is True
            and c["monitor"]["worker_exit_code"]==0
            and c["monitor"]["termination_reason"] is None
            and c["worker_checkpoint"]=={"stage":"CERTIFICATE_CHECK_COMPLETED","status":c["status"]},
            "Incomplete or overstated certificate")
    require(c["input_report_sha256"]==report_hash
            and c["input_witness_sha256"]==witness_hash
            and c["certificate_source_sha256"]==CERT_SOURCE,
            "Certificate provenance mismatch")
    lower,sector,equals=endpoints(c)
    return {"precision_bits":bits,"exact_conservative_lower":str(lower),
            "strict_threshold":str(THRESHOLD),"minimum_reported_sector_endpoint":str(sector),
            "computed_equals_recorded":equals,"positive_sector_checks":36}


def check_sources(root,mapping):
    require(bool(mapping),"Empty source map")
    for path,h in mapping.items():
        require(not Path(path).is_absolute() and ".." not in Path(path).parts,"Invalid source path")
        require(sha256((root/path).read_bytes()).hexdigest()==h,"Source changed: "+path)


def test_inventory(raw,tests,skipped):
    suites=ET.fromstring(raw).findall("testsuite")
    require(len(suites)==1,"Unexpected JUnit inventory")
    x=suites[0]
    require(int(x.attrib["tests"])==tests and int(x.attrib["skipped"])==skipped
            and int(x.attrib["failures"])==int(x.attrib["errors"])==0
            and len(x.findall("testcase"))==tests,"Test archive mismatch")
    return {"tests":tests,"passed":tests-skipped,"skipped":skipped,"failures":0,"errors":0}


def audit(root=ROOT):
    hashes={};raw={}
    for name,blob in BLOBS.items():
        b=(root/"evidence"/name).read_bytes()
        require(sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==blob,"Git blob mismatch: "+name)
        hashes[name]=sha256(b).hexdigest()
        if not name.endswith(".npz"):raw[name]=b
    check_sources(root,CERT_SOURCE)
    reports=[]
    for stem,witness in zip(STEMS,WITNESSES):
        report=json.loads(raw[stem+".json"])
        scope(report)
        require(report["config"]["pair_count"]==8 and report["rigorous_certificate"] is False
                and report["mix_feasibility"]==report["qcs01_status"]=="UNKNOWN"
                and report["pairing_convention"]=="UNSCALED_REAL_FROBENIUS_TWICE_SPIN_KEYS",
                "Numeric scope mismatch")
        require(report["witness_file"]==witness and report["witness_sha256"]==hashes[witness],"Witness provenance")
        check_sources(root,report["source_sha256"])
        if reports:
            origin=report["origin"]
            previous=STEMS[len(reports)-1]+".json"
            prior_witness=WITNESSES[len(reports)-1]
            require(origin["report_file"]==previous and origin["report_sha256"]==hashes[previous]
                    and origin["witness_file"]==prior_witness and origin["witness_sha256"]==hashes[prior_witness],
                    "Origin chain mismatch")
        reports.append(report)
    r=reports[-1]
    require(r["schema_version"]=="QCL-S5-04-3-MIX-DUAL-POLISH-1"
            and r["status"]=="NUMERIC_SEPARATION_CANDIDATE" and r["fixed_switch_multiplier"] is True
            and r["best_dual"]["raw_dual_margin"]>0,"Missing common dual candidate")
    replay=json.loads(raw["s543-mix-dual-polish-replay.json"])
    require(replay["status"]==r["status"] and replay["valid_provenance"] is True
            and replay["numerical_witness_verified"] is True
            and replay["fixed_switch_multiplier_verified"] is True
            and replay["origin_numerically_replayed"] is True
            and replay["verifier_search_calls"]==0 and replay["rigorous_certificate"] is False
            and replay["mix_feasibility"]==replay["qcs01_status"]=="UNKNOWN","Numeric replay mismatch")
    results=[];shift=None
    for bits,name in CERTIFICATES.items():
        c=json.loads(raw[name])
        results.append(check_certificate(c,bits,hashes[STEMS[-1]+".json"],hashes[WITNESSES[-1]]))
        t=dyadic(c["shift_exact_dyadic"])
        require(shift is None or shift==t,"Common shift differs between replays")
        shift=t
    return {"schema_version":"QCL-S5-06-MIX-ARCHIVE-AUDIT-1","status":"MIX_ARCHIVE_AUDIT_PASS",
            "base_commit":BASE_COMMIT,"artifact_sha256":hashes,
            "certificates":results,"certificate_count":2,"positive_sector_endpoint_checks":72,
            "common_shift":str(shift),
            "certification_tests":test_inventory(raw["s505-mix-certification-tests.xml"],10,0),
            "consolidated_tests":test_inventory(raw["s506-consolidated-tests-retry.xml"],739,3),
            "mix_feasibility":"EXCLUDED_CONDITIONAL_ON_ESTABLISHED_REDUCTION_AND_CERTIFICATES",
            "interval_reconstruction_replayed":False,"independent_reduction_audit_completed":False,
            "optimization_history_verified":False,"qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN"}


if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
