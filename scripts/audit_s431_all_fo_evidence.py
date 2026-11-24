#!/usr/bin/env python3
"""Audit the published FO evidence; not an independent interval proof replay."""
from fractions import Fraction
from hashlib import sha1, sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE_COMMIT = "9bf9a8ea4070edecdee8545b575dff8c7849b3eb"
PAIRS = [[0,0],[0,34],[3,3],[3,21],[11,5],[11,24],[19,14],[59,59]]
DIMS = [168,360,300,140,36,4]
# The evidence snapshots are immutable; a new replay needs a new manifest.
BLOBS = {
    "s424-abab-al-intensive.al.npz":"b9ace4b82d0c5844df994f9d29d73c82cec114ec",
    "s424-abab-al-intensive.json":"b72e8e5c993632aa62bd31515329240ff2b4911b",
    "s425-abab-certificate.json":"da643e0dc346b47856aba75b92ff5ad3bce452dc",
    "s426-abab-certificate-160bit.json":"1b7ad20a91586a0228ddab5925b892d40858f79b",
    "s428-aabb-al-intensive.al.npz":"a75606de7f2ace8a9cdc17e846aa993837501172",
    "s428-aabb-al-intensive.json":"615ace22cf65aa88ed496129fa11545e883f6ae9",
    "s429-aabb-certificate-96bit-retry.json":"ac65ace7fd1054a56e9651adc83780258006672a",
    "s429-aabb-certificate-160bit.json":"181858a1a06824c4ce62447e2ac7e489dd7bd689",
    "s430-abba-al-intensive.al.npz":"5ed8a2f82646ccddd447256f572dae718594efb9",
    "s430-abba-al-intensive.json":"04044c7b35d531c0a7bddb2866deb7b65c5ebcd5",
    "s430-abba-certificate-96bit-replay.json":"102ab3c09b81ff425ef75e3593b4ed1c6b652480",
    "s430-abba-certificate-160bit.json":"3414aa6d6536ab54de6bbbb22aaaa3d59268605d",
}
ORIGINAL_SOURCE = {
    "scripts/verify_qcs01_fo4_ball_certificate.py":"b728af9d44ca63932209f243b941fa6a03287b5192eb808727d424247bfa4759",
    "src/qclab/qcs01_fo4_ball_certificate.py":"8d07897d65582d0519324d681a7659dd4240cfb3100afd0fa460ba075f6b91cc",
}
GENERAL_SOURCE = {
    "scripts/verify_qcs01_fo4_order_ball_certificate.py":"df9bf54cc73c9efd232abb7a9097c81b28c6bd9f5ea2b881831fdaff7a6ec4b6",
    "src/qclab/qcs01_fo4_ball_certificate.py":ORIGINAL_SOURCE["src/qclab/qcs01_fo4_ball_certificate.py"],
    "src/qclab/qcs01_fo4_order_ball_certificate.py":"82cfc628b6adc850dc418f7e45c3330c80efbcb028ec7237e62dd0f503c4e7b3",
}
GROUPS = {
    "ABAB": ("s424-abab-al-intensive", "s425-abab-certificate.json",
             "s426-abab-certificate-160bit.json", Fraction(27,2000)),
    "AABB": ("s428-aabb-al-intensive", "s429-aabb-certificate-96bit-retry.json",
             "s429-aabb-certificate-160bit.json", Fraction(7,250)),
    "ABBA": ("s430-abba-al-intensive", "s430-abba-certificate-96bit-replay.json",
             "s430-abba-certificate-160bit.json", Fraction(7,500)),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dyadic(d):
    m, e = int(d["mantissa"]), d["exponent2"]
    require(type(e) is int and -4096 <= e <= 4096, "Invalid dyadic exponent")
    return Fraction(m) * Fraction(2)**e


def endpoints(c, threshold):
    require(c["trace"] == 64, "Trace mismatch")
    recorded = dyadic(c["margin_lower_endpoint"])
    computed = 64*dyadic(c["shift_exact_dyadic"])-dyadic(c["rhs_upper_endpoint"])
    # Both independently rounded endpoint bounds are checked.
    conservative = min(recorded, computed)
    require(conservative > threshold, "Insufficient exact margin")
    sectors = c["sector_checks"]
    require([x["spin"] for x in sectors] == list(range(6))
            and [x["dimension"] for x in sectors] == DIMS, "Sector mismatch")
    require(all(x["positive_congruence_verified"] is True
                and dyadic(x["congruence_row_margin_endpoint"]) > 0
                for x in sectors), "Nonpositive sector")
    return conservative


def audit(root=ROOT):
    raw, hashes = {}, {}
    for name, blob in BLOBS.items():
        b = (root/"evidence"/name).read_bytes()
        require(sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==blob,
                "Git blob mismatch: "+name)
        raw[name], hashes[name] = b, sha256(b).hexdigest()
    for path, expected in (ORIGINAL_SOURCE | GENERAL_SOURCE).items():
        require(sha256((root/path).read_bytes()).hexdigest()==expected,
                "Verifier source changed: "+path)
    theorem = (root/"docs/SPRINT-4.27-FO-EXCHANGE-THEOREM.md").read_bytes()
    require(sha1(b"blob "+str(len(theorem)).encode()+b"\0"+theorem).hexdigest()
            =="9f1ddb9398ccdcab19c632db260f99da5c62f81d", "Symmetry theorem changed")
    results = {}
    for order,(stem,c96,c160,threshold) in GROUPS.items():
        report = json.loads(raw[stem+".json"])
        require(report["order"]==order and report["status"]=="NUMERIC_SEPARATION_CANDIDATE"
                and report["eta"]==report["lambda"]==.5 and report["pairs"]==PAIRS,
                "Numerical report mismatch")
        config = report["config"]
        require(config["pair_count"]==8 and config["switch_weight"]==config["causal_weight"]==1
                and config["balance_stages"] is False, "Numeric problem configuration")
        require(report["witness_file"]==stem+".al.npz"
                and report["witness_sha256"]==hashes[stem+".al.npz"], "Witness provenance")
        for path,h in report["source_sha256"].items():
            require(sha256((root/path).read_bytes()).hexdigest()==h, "Numeric source changed: "+path)
        source = ORIGINAL_SOURCE if order=="ABAB" else GENERAL_SOURCE
        schema = ("QCL-S4-25-ABAB-BALL-CERTIFICATE-1" if order=="ABAB"
                  else "QCL-S4-29-FO-ORDER-BALL-CERTIFICATE-1")
        checks = []
        shift = None
        for bits,name in ((96,c96),(160,c160)):
            c = json.loads(raw[name])
            require(c["schema_version"]==schema and c["order"]==order
                    and c["eta"]==c["lambda"]==.5 and c["pairs"]==PAIRS
                    and c["precision_bits"]==bits
                    and c["proof_scope"]==f"FIXED_{order}_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_SU2_CAUSAL_REDUCTION",
                    "Certificate scope mismatch")
            require(c["status"]==f"{order}_EXCLUSION_CERTIFIED"
                    and c["rigorous_certificate"] is True and c["margin_strictly_positive"] is True
                    and c["fo_order_status"]=="EXCLUDED" and c["optimizer_calls"]==0
                    and c["fo_feasibility"]==c["qcs01_status"]=="UNKNOWN"
                    and c["worker_spawned"] is True
                    and c["monitor"]["worker_exit_code"]==0
                    and c["monitor"]["termination_reason"] is None
                    and c["worker_checkpoint"]["stage"]=="CERTIFICATE_CHECK_COMPLETED"
                    and c["worker_checkpoint"]["status"]==c["status"], "Certificate not successful")
            require(c["input_report_sha256"]==hashes[stem+".json"]
                    and c["input_witness_sha256"]==hashes[stem+".al.npz"]
                    and c["certificate_source_sha256"]==source, "Certificate provenance mismatch")
            t = dyadic(c["shift_exact_dyadic"])
            require(shift is None or shift==t, "Replay shift mismatch")
            shift = t
            lower = endpoints(c, threshold)
            checks.append({"precision_bits":bits,"exact_conservative_lower":str(lower),
                           "strict_threshold":str(threshold),"sector_checks":6})
        results[order] = checks
    return {
        "schema_version":"QCL-S4-31-ALL-FO-ARCHIVE-AUDIT-1",
        "status":"ALL_FO_ARCHIVE_AUDIT_PASS",
        "base_commit":BASE_COMMIT,
        "artifact_sha256":hashes,
        "representative_certificates":results,
        "certificate_count":6,
        "positive_sector_endpoint_checks":36,
        "fo_order_status":{"ABAB":"EXCLUDED_REPORTED","BABA":"EXCLUDED_BY_SYMMETRY",
                           "AABB":"EXCLUDED_REPORTED","BBAA":"EXCLUDED_BY_SYMMETRY",
                           "ABBA":"EXCLUDED_REPORTED","BAAB":"EXCLUDED_BY_SYMMETRY"},
        "fo_feasibility":"EXCLUDED_CONDITIONAL_ON_ESTABLISHED_REDUCTION_AND_CERTIFICATES",
        "interval_reconstruction_replayed":False,
        "independent_reduction_audit_completed":False,
        "mix_feasibility":"UNKNOWN","qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN",
    }


if __name__=="__main__":
    print(json.dumps(audit(),indent=2))
