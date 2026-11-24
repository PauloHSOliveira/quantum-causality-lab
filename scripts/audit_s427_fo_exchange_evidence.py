#!/usr/bin/env python3
"""S4.27 archive integrity and exact endpoint audit (NOT interval replay)."""
from fractions import Fraction
from hashlib import sha1, sha256
import json
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
BASE_COMMIT = "a80a670fd4b112ed5aa7c5142390a352870d3e2d"
BLOBS = {
    "evidence/s424-abab-al-intensive.al.npz": "b9ace4b82d0c5844df994f9d29d73c82cec114ec",
    "evidence/s424-abab-al-intensive.json": "b72e8e5c993632aa62bd31515329240ff2b4911b",
    "evidence/s425-abab-certificate.json": "da643e0dc346b47856aba75b92ff5ad3bce452dc",
    "evidence/s426-abab-certificate-160bit.json": "1b7ad20a91586a0228ddab5925b892d40858f79b",
    "evidence/s426-certification-tests.xml": "cfe4d6b64b449ed6837273cbf03c65b5931ff2a9",
}
REPORT = "evidence/s424-abab-al-intensive.json"
WITNESS = "evidence/s424-abab-al-intensive.al.npz"
SOURCE = {
    "scripts/verify_qcs01_fo4_ball_certificate.py": "b728af9d44ca63932209f243b941fa6a03287b5192eb808727d424247bfa4759",
    "src/qclab/qcs01_fo4_ball_certificate.py": "8d07897d65582d0519324d681a7659dd4240cfb3100afd0fa460ba075f6b91cc",
}
PAIRS = [[0,0],[0,34],[3,3],[3,21],[11,5],[11,24],[19,14],[59,59]]
DIMENSIONS = [168,360,300,140,36,4]
THRESHOLD = Fraction(27,2000)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dyadic(endpoint):
    return Fraction(int(endpoint["mantissa"])) * Fraction(2)**int(endpoint["exponent2"])


def audit(root=ROOT):
    data = {}
    hashes = {}
    for path, blob in BLOBS.items():
        raw = (root/path).read_bytes()
        got = sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
        require(got == blob, "Archived Git blob mismatch: "+path)
        data[path] = raw
        hashes[path] = sha256(raw).hexdigest()
    for path, expected in SOURCE.items():
        require(sha256((root/path).read_bytes()).hexdigest() == expected,
                "Verifier source mismatch: "+path)
    report = json.loads(data[REPORT])
    require(report["witness_sha256"] == hashes[WITNESS], "Witness hash mismatch")
    rows = []
    for bits, name in [(96,"s425-abab-certificate.json"),
                       (160,"s426-abab-certificate-160bit.json")]:
        c = json.loads(data["evidence/"+name])
        require(c["schema_version"] == "QCL-S4-25-ABAB-BALL-CERTIFICATE-1", "Schema")
        require(c["order"] == "ABAB" and c["eta"] == c["lambda"] == .5
                and c["pairs"] == PAIRS and c["trace"] == 64, "Problem mismatch")
        require(c["precision_bits"] == bits and c["optimizer_calls"] == 0
                and c["rigorous_certificate"] is True
                and c["margin_strictly_positive"] is True
                and c["status"] == "ABAB_EXCLUSION_CERTIFIED"
                and c["fo_order_status"] == "EXCLUDED"
                and c["fo_feasibility"] == c["qcs01_status"] == "UNKNOWN",
                "Unexpected certificate status")
        require(c["input_report_sha256"] == hashes[REPORT]
                and c["input_witness_sha256"] == hashes[WITNESS]
                and c["certificate_source_sha256"] == SOURCE, "Provenance mismatch")
        shift = dyadic(c["shift_exact_dyadic"])
        require(shift == Fraction(-384444447035519,2**56), "Shift mismatch")
        recorded = dyadic(c["margin_lower_endpoint"])
        recomputed = 64*shift-dyadic(c["rhs_upper_endpoint"])
        # Endpoints may be separately rounded. Both lower bounds must pass.
        require(min(recorded,recomputed)>THRESHOLD, "Nonpositive/insufficient margin")
        sectors = c["sector_checks"]
        require([s["spin"] for s in sectors] == list(range(6))
                and [s["dimension"] for s in sectors] == DIMENSIONS, "Sector inventory")
        require(all(s["positive_congruence_verified"] is True
                    and dyadic(s["congruence_row_margin_endpoint"])>0
                    for s in sectors), "Sector check failed")
        rows.append({"precision_bits":bits,"recorded_lower":str(recorded),
                     "recomputed_lower":str(recomputed),"margin_gt_27_over_2000":True})
    xml = ET.fromstring(data["evidence/s426-certification-tests.xml"])
    suites = list(xml.iter("testsuite"))
    require(len(suites)==1 and suites[0].get("tests")=="11"
            and all(suites[0].get(k)=="0" for k in ("errors","failures","skipped"))
            and len(list(xml.iter("testcase")))==11, "Archived tests failed")
    return {"status":"ARCHIVE_ENDPOINT_AUDIT_PASS", "base_commit":BASE_COMMIT,
            "artifact_sha256":hashes,"endpoint_checks":rows,
            "interval_reconstruction_replayed":False,
            "archived_regressions_passed":11,
            "fo_order_status":{"ABAB":"EXCLUDED_REPORTED",
                               "BABA":"EXCLUDED_BY_ANALYTIC_SYMMETRY_CONDITIONAL_ON_ABAB",
                               "AABB":"UNKNOWN","BBAA":"UNKNOWN",
                               "ABBA":"UNKNOWN","BAAB":"UNKNOWN"},
            "fo_feasibility":"UNKNOWN","mix_feasibility":"UNKNOWN",
            "qc_cc_feasibility":"UNKNOWN","qcs01_status":"UNKNOWN"}


if __name__ == "__main__":
    print(json.dumps(audit(),indent=2))
