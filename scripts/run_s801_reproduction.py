#!/usr/bin/env python3
"""S8.1 reproduction orchestration; no optimization or new proof coefficients."""
import argparse
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
BASE = "d8ae8a0869aa841c13480f67aa4199b2df53c64c"
ALLOWED_ADDITIONS = {
    "paper/manuscript.md", "paper/reproducibility.md",
    "scripts/run_s801_reproduction.py", "tests/test_s801_reproduction.py",
    "docs/SPRINT-8.1-REPRODUCIBILITY.md",
}
ARCHIVED_XML = ("s607-consolidated-tests.xml",
                "s703-consolidated-review-tests.xml",
                "s704-qccc-error-bound-tests.xml")
REPORT = "evidence/s653-qccc-dual-polish.json"
ORDERS = ["AABB", "ABAB", "ABBA", "BAAB", "BABA", "BBAA"]
DIMS = [168, 360, 300, 140, 36, 4]
PAIRS = [[0,0],[0,34],[3,3],[3,21],[11,5],[11,24],[19,14],[59,59]]
SHIFT = Fraction(-294628837633219, 2**55)
SCOPE = "QC_CC_2_2_AT_ETA_LAMBDA_HALF_ASSUMING_ESTABLISHED_TYPE_TREE_SU2_CAUSAL_REDUCTION"
CASES = (
    ("original-96", 96, False, "s606-qccc-certificate-96bit.json"),
    ("original-160", 160, False, "s606-qccc-certificate-160bit.json"),
    ("reference-96", 96, True, "s703-qccc-reference-certificate-96bit.json"),
)
CRITICAL = ("test_audit_s701_", "test_audit_s702", "test_qcs01_reference_certificate",
            "test_audit_s704_", "test_s801_reproduction")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def utc():
    return datetime.now(timezone.utc).isoformat()


def json_write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+"\n",
                    encoding="utf-8")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def baseline(out=None, previous=None):
    head = git("rev-parse", "HEAD")
    require(subprocess.run(["git","merge-base","--is-ancestor",BASE,head], cwd=ROOT).returncode==0,
            "Evidence baseline must be an ancestor of execution commit")
    changes = git("diff", "--name-status", "--no-renames", BASE, head)
    for line in changes.splitlines():
        status, name = line.split("\t", 1)
        require(status == "A" and name in ALLOWED_ADDITIONS,
                "Non-documentation/reproduction change from evidence baseline: "+name)
    require(not git("status", "--porcelain", "--untracked-files=no"),
            "Tracked checkout/index must be clean")
    for name in git("ls-files","--others","--exclude-standard").splitlines():
        require(any(p is not None and (ROOT/name).resolve().is_relative_to(p)
                    for p in (out,previous)),
                "Untracked file outside the reproduction directory: "+name)
    return head


def clean_env():
    env = os.environ.copy()
    for k in ("PYTEST_ADDOPTS", "PYTEST_PLUGINS", "QCL_RUN_CONIC_IN_TESTS",
              "QCL_S703_CHILD", "PYTHONOPTIMIZE"):
        env.pop(k, None)
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
               PYTHONPATH=str(ROOT/"src"), PYTHONHASHSEED="0")
    return env


def capture_environment(out, env):
    # pip list records exact installed versions without exposing direct URLs.
    # Reject non-index provenance rather than pretending a version pin
    # recreates an arbitrary VCS/local dependency. The project's editable
    # install is instead pinned by the Git commit and source baseline.
    raw = subprocess.check_output([sys.executable, "-m", "pip", "list",
                                   "--format=json"], cwd=ROOT, env=env, text=True)
    packages = json.loads(raw)
    inspect = subprocess.check_output([sys.executable, "-m", "pip", "inspect"],
                                      cwd=ROOT, env=env, text=True)
    project = "quantum-causality-lab"
    norm = lambda name: re.sub(r"[-_.]+", "-", name).lower()
    for row in json.loads(inspect)["installed"]:
        name = norm(row["metadata"]["name"])
        require(name == project or not row.get("direct_url"),
                "Non-index dependency requires separate safe provenance: "+name)
    portable = sorted(({"name":p["name"], "version":p["version"]} for p in packages),
                      key=lambda p:norm(p["name"]))
    require(all(re.fullmatch(r"[A-Za-z0-9_.-]+", p["name"]) and
                re.fullmatch(r"[A-Za-z0-9_.!+-]+", p["version"]) for p in portable),
            "Unexpected package name/version format")
    required = {"numpy","scipy","pytest","cvxpy","clarabel","psutil","python-flint"}
    require(required <= {norm(p["name"]) for p in portable}, "Missing reproduction dependencies")
    json_write(out/"packages.json", portable)
    (out/"requirements-reproduction.txt").write_text(
        "# Exact installed distribution versions; project source pinned separately.\n"
        "# Not a hash-locked wheel archive or a historical environment snapshot.\n"+
        "\n".join(p["name"]+"=="+p["version"] for p in portable
                  if norm(p["name"]) != project)+"\n", encoding="utf-8")
    info = {
        "captured_at_utc": utc(), "python":platform.python_version(),
        "implementation":platform.python_implementation(), "system":platform.system(),
        "release":platform.release(), "machine":platform.machine(),
        "processor":platform.processor(), "cpu_count":os.cpu_count(),
        "thread_limits":{k:env[k] for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS",
                           "MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")},
        "pytest_plugin_autoload":False, "optional_conic_test_opt_in":False,
        "historical_environment_snapshot":False,
    }
    json_write(out/"environment.json", info)
    run(out,"pip-check",["-m","pip","check"],env)
    run(out,"numeric-config",["-c",
        "import numpy,scipy,flint,cvxpy,psutil,qclab;"
        "from pathlib import Path;"
        "assert Path(qclab.__file__).resolve().is_relative_to(Path.cwd()/'src');"
        "print('numpy',numpy.__version__,'scipy',scipy.__version__,"
        "'flint',flint.__version__,'cvxpy',cvxpy.__version__);"
        "print('solvers',cvxpy.installed_solvers());"
        "print('RAM bytes',psutil.virtual_memory().total);"
        "numpy.show_config();scipy.show_config()"],env)


def run(out, name, args, env, timeout=None):
    print("S8.1:",name,flush=True)
    with (out/(name+".log")).open("xb") as log:
        result = subprocess.run([sys.executable,*args], cwd=ROOT, env=env,
                                stdout=log, stderr=subprocess.STDOUT,
                                timeout=timeout, check=False)
    require(result.returncode == 0, f"{name}: exit {result.returncode}; inspect log")


def xml_inventory(path):
    root = ET.parse(path).getroot()
    cases = root.findall(".//testcase")
    suites = [root] if root.tag == "testsuite" else root.findall("testsuite")
    require(bool(suites) and bool(cases), "Empty JUnit result")
    counts = {k:sum(int(s.get(k,"0")) for s in suites)
              for k in ("tests","errors","failures","skipped")}
    require(counts["tests"] == len(cases), "JUnit test count mismatch")
    require(counts["errors"] == counts["failures"] == 0
            and not any(c.find("error") is not None or c.find("failure") is not None
                        for c in cases), "JUnit failures/errors")
    ids = Counter((c.get("classname"),c.get("name")) for c in cases)
    require(all(a and b for a,b in ids), "Invalid testcase identity")
    skips = Counter((c.get("classname"),c.get("name")) for c in cases
                    if c.find("skipped") is not None)
    require(sum(skips.values()) == counts["skipped"], "JUnit skip count mismatch")
    return ids,skips,counts


def check_tests(path, archived):
    ids,skips,counts = xml_inventory(path)
    expected,allowed_skips = Counter(),Counter()
    for a in archived:
        old,old_skips,_ = xml_inventory(a)
        expected.update(old)
        allowed_skips.update(old_skips)
    require(not expected-ids, "Missing archived testcase identities")
    require(not skips-allowed_skips, "Unexpected skipped tests")
    require(not any(any(marker in a for marker in CRITICAL) for a,b in skips),
            "Critical proof regression skipped")
    require(any("test_s801_reproduction" in a for a,b in ids),
            "Orchestration regressions absent")
    return {**counts,"passed":counts["tests"]-counts["skipped"],
            "archived_testcases_required":sum(expected.values()),
            "skipped_ids":[list(k) for k in skips]}


def dyadic(x):
    require(type(x["exponent2"]) is int and isinstance(x["mantissa"],str),
            "Malformed endpoint")
    return Fraction(int(x["mantissa"]))*Fraction(2)**x["exponent2"]


def check_certificate(c, old, bits, reference):
    status = "QCCC_REFERENCE_EXCLUSION_CERTIFIED" if reference else "QCCC_EXCLUSION_CERTIFIED"
    source_key = "reference_source_sha256" if reference else "certificate_source_sha256"
    checkpoint = "REFERENCE_CERTIFICATE_COMPLETED" if reference else "CERTIFICATE_CHECK_COMPLETED"
    require(c["status"] == status and c["schema_version"] == old["schema_version"]
            and c["precision_bits"] == bits and c["rigorous_certificate"] is True
            and c["margin_strictly_positive"] is True
            and c["qc_cc_feasibility"] == c["qcs01_status"] == "EXCLUDED"
            and c["proof_scope"] == SCOPE and c["eta"] == c["lambda"] == .5
            and c["trace"] == 64 and c["optimizer_calls"] == 0
            and c["order_types"] == ORDERS and c["pairs"] == PAIRS
            and c["input_report_sha256"] == old["input_report_sha256"]
            and c["input_witness_sha256"] == old["input_witness_sha256"]
            and c[source_key] == old[source_key], "Certificate scope/provenance")
    require(c["worker_spawned"] is True and c["monitor"]["worker_exit_code"] == 0
            and c["monitor"]["termination_reason"] is None
            and c["worker_checkpoint"]["stage"] == checkpoint
            and c["worker_checkpoint"]["status"] == status, "Worker did not complete")
    if reference:
        require(c["production_numeric_replay_executed"] is False,
                "Unexpected reference replay mode")
    t,m = dyadic(c["shift_exact_dyadic"]),dyadic(c["margin_lower_endpoint"])
    require(t == SHIFT and Fraction(999,10**6) < m <= 64*t-dyadic(c["rhs_upper_endpoint"]),
            "Exact margin gate")
    rows = c["sector_checks"]
    key = "twice_spin" if reference else "spin"
    require([(x["order"],x[key],x["dimension"]) for x in rows] ==
            [(o,2*j if reference else j,d) for o in ORDERS for j,d in enumerate(DIMS)],
            "Wrong sector inventory")
    for x in rows:
        if reference:
            u,g = dyadic(x["frobenius_squared_upper"]),dyadic(x["positivity_gap_lower"])
            require(x["positive_verified"] is True and 0 <= u < 1 and 0 < g <= 1-u,
                    "Reference positivity gate")
        else:
            require(x["positive_congruence_verified"] is True and
                    dyadic(x["congruence_row_margin_endpoint"]) > 0,
                    "Original positivity gate")
    return m


def check_outputs(out):
    evidence = ROOT/"evidence"
    tests = check_tests(out/"full-tests.xml",[evidence/a for a in ARCHIVED_XML])
    require(read_json(out/"archive-audit.json")["status"] == "QCCC_ARCHIVE_AUDIT_PASS",
            "Historical archive audit failed")
    bound = read_json(out/"error-bound.json")
    old_bound = read_json(evidence/"s704-qccc-error-bound.json")
    require(bound == old_bound and bound["status"] == "QCCC_OPERATIONAL_BOUND_AUDIT_PASS",
            "Archived rational bound mismatch")
    margins = []
    details = {}
    for stem,bits,ref,archive in CASES:
        c = read_json(out/(stem+".json"))
        margin = check_certificate(c,read_json(evidence/archive),bits,ref)
        require(c["worker_log"] == stem+".worker.log"
                and (out/c["worker_log"]).is_file(),"Worker log missing")
        margins.append(margin)
        details[stem] = {"margin_lower":str(margin),"positive_sectors":36,
                         "worker_log":c["worker_log"],"monitor":c["monitor"]}
    replay_bound = min(margins)/(8*Fraction(bound["sum_frobenius_upper"]))
    return {"tests":tests,"certificates":details,"positive_sector_checks":108,
            "archived_half_diamond_lower":bound["half_diamond_worst_case_lower"],
            "fresh_half_diamond_lower":str(replay_bound),
            "fresh_half_diamond_lower_display":float(replay_bound),
            "fresh_bound_at_least_archived":replay_bound>=Fraction(bound["half_diamond_worst_case_lower"]),
            "optimizer_calls":0}


def manifest(out):
    return {p.name:{"sha256":digest(p),"bytes":p.stat().st_size}
            for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}


def verify_package(out):
    require(not any(p.is_symlink() or not p.is_file() for p in out.iterdir()),
            "Unexpected directory or symlink")
    require(read_json(out/"manifest.json") == manifest(out), "Manifest mismatch")
    summary = read_json(out/"summary.json")
    require(summary["status"] == "S801_REPRODUCTION_PASS" and summary["evidence_baseline"] == BASE,
            "Package not a successful reproduction")
    check_recovery_metadata(out,summary)
    actual = check_outputs(out)
    require(actual == summary["results"], "Summary differs from exact replay checks")
    for name in ("environment.json","packages.json","requirements-reproduction.txt",
                 "pip-check.log","numeric-config.log","full-tests.log","archive-audit.log",
                 "error-bound.log",*(stem+".log" for stem,_,_,_ in CASES)):
        require((out/name).is_file() and (out/name).stat().st_size>0, "Missing capture: "+name)
    return summary


def reproduce(out):
    head = baseline()
    out.mkdir(parents=True,exist_ok=False)
    env = clean_env()
    summary = {"schema":"QCL-S8-01-REPRODUCTION-1","status":"S801_REPRODUCTION_INCOMPLETE",
               "evidence_baseline":BASE,"execution_commit":head,"started_at_utc":utc(),
               "independent_external_review":False,"novelty_established":False}
    try:
        capture_environment(out,env)
        run(out,"full-tests",["-m","pytest","tests","-o","addopts=","-v",
                            "--junitxml="+str(out/"full-tests.xml")],env,timeout=1800)
        check_tests(out/"full-tests.xml",[ROOT/"evidence"/a for a in ARCHIVED_XML])
        run(out,"archive-audit",["scripts/audit_s607_qccc_evidence.py"],env)
        # This historical CLI prints its JSON to stdout rather than using --output.
        (out/"archive-audit.json").write_bytes((out/"archive-audit.log").read_bytes())
        run(out,"error-bound",["scripts/audit_s704_qccc_error_bound.py",
                              "--output",str(out/"error-bound.json")],env)
        for stem,bits,ref,archive in CASES:
            script = ("scripts/verify_qcs01_qccc_reference_certificate.py" if ref else
                      "scripts/verify_qcs01_qccc_ball_certificate.py")
            run(out,stem,[script,REPORT,"--run-certification","--acknowledge-high-memory-risk",
                         "--precision-bits",str(bits),"--rss-limit-mib","4096",
                         "--wall-limit-seconds","1800","--output",str(out/(stem+".json"))],env)
            check_certificate(read_json(out/(stem+".json")),read_json(ROOT/"evidence"/archive),
                              bits,ref)
        summary["results"] = check_outputs(out)
        require(baseline(out)==head, "Execution commit changed")
        summary["status"]="S801_REPRODUCTION_PASS"
    except (Exception,KeyboardInterrupt) as e:
        summary["error"]=f"{type(e).__name__}: {e}"
        raise
    finally:
        summary["finished_at_utc"]=utc()
        json_write(out/"summary.json",summary)
        json_write(out/"manifest.json",manifest(out))
    return verify_package(out)


RECOVER_FILES = (
    "environment.json","packages.json","requirements-reproduction.txt",
    "pip-check.log","numeric-config.log","full-tests.log","full-tests.xml",
    "archive-audit.log","archive-audit.json","error-bound.log","error-bound.json",
    "original-96.log","original-96.json","original-96.worker.log",
    "original-160.log","original-160.json","original-160.worker.log",
)
INTERRUPTED_FILES = {"reference-96.log","reference-96.worker.log","reference-96.json"}


def check_recoverable(previous):
    require(not any(p.is_symlink() or not p.is_file() for p in previous.iterdir()),
            "Unexpected directory or symlink in previous attempt")
    prior = read_json(previous/"summary.json")
    recorded = read_json(previous/"manifest.json")
    actual = manifest(previous)
    require(prior["status"]=="S801_REPRODUCTION_INCOMPLETE"
            and prior["evidence_baseline"]==BASE
            and prior.get("error","").startswith("KeyboardInterrupt:"),
            "Recovery only supports an interrupted S8.1 attempt")
    require(recorded.get("summary.json")==actual.get("summary.json"),
            "Previous summary changed")
    differences = {k for k in recorded.keys() | actual.keys()
                   if recorded.get(k)!=actual.get(k)}
    require(differences<=INTERRUPTED_FILES,
            "Completed stage artifacts changed: "+str(sorted(differences-INTERRUPTED_FILES)))
    require(all(k in recorded and recorded[k]==actual.get(k) for k in RECOVER_FILES),
            "Missing or modified completed-stage artifacts")
    require("reference-96.log" in recorded, "Interruption was not at final stage")
    evidence=ROOT/"evidence"
    check_tests(previous/"full-tests.xml",[evidence/a for a in ARCHIVED_XML])
    require(read_json(previous/"archive-audit.json")["status"]=="QCCC_ARCHIVE_AUDIT_PASS",
            "Archive audit not completed")
    require(read_json(previous/"error-bound.json")==read_json(evidence/"s704-qccc-error-bound.json"),
            "Error-bound audit mismatch")
    for stem,bits,ref,archive in CASES[:2]:
        c=read_json(previous/(stem+".json"))
        check_certificate(c,read_json(evidence/archive),bits,ref)
        require(c["worker_log"]==stem+".worker.log","Wrong original worker log")
    return prior,recorded,sorted(differences)


def ensure_no_cert_workers():
    import psutil
    names={"verify_qcs01_qccc_ball_certificate.py","verify_qcs01_qccc_reference_certificate.py"}
    active=[]
    for proc in psutil.process_iter(["pid","cmdline"]):
        try:
            args=proc.info["cmdline"] or []
            if any(Path(a).name in names for a in args):
                active.append(proc.info["pid"])
        except (psutil.NoSuchProcess,psutil.AccessDenied):
            continue
    require(not active,"Certificate processes still active: "+str(active))


def check_recovery_metadata(out,summary):
    recovery=summary.get("recovery")
    if recovery is None:
        return
    old=read_json(out/"previous-summary.json")
    recorded=read_json(out/"previous-manifest.json")
    require(old["status"]=="S801_REPRODUCTION_INCOMPLETE"
            and old["evidence_baseline"]==BASE
            and old.get("error","").startswith("KeyboardInterrupt:")
            and recovery["previous_execution_commit"]==old["execution_commit"]
            and recovery["reused_files"]==list(RECOVER_FILES),
            "Invalid recovery provenance")
    require(recorded.get("summary.json",{}).get("sha256")==digest(out/"previous-summary.json"),
            "Previous summary digest mismatch")
    for name in RECOVER_FILES:
        source="previous-"+name if name in ("environment.json","packages.json",
                    "requirements-reproduction.txt","pip-check.log","numeric-config.log") else name
        require(recorded.get(name,{}).get("sha256")==digest(out/source),
                "Reused file digest mismatch: "+name)
    for name in ("packages.json","requirements-reproduction.txt","numeric-config.log"):
        require(digest(out/name)==digest(out/("previous-"+name)),
                "Recorded environment changed: "+name)
    def comparable(p):
        e=read_json(p); e.pop("captured_at_utc",None); return e
    require(comparable(out/"environment.json")==comparable(out/"previous-environment.json"),
            "Recorded platform changed")
    ids,skips,counts=xml_inventory(out/"recovery-tests.xml")
    require(not skips and counts["tests"]>=15
            and all("test_s801_reproduction" in a for a,b in ids),
            "Recovery gate tests incomplete")


def recover(previous,out):
    require(previous.parent==ROOT/"evidence" and previous.name.startswith("s801-"),
            "Previous attempt must be in evidence/s801-*")
    head=baseline(previous=previous)
    ensure_no_cert_workers()
    prior,recorded,differences=check_recoverable(previous)
    old_head=prior["execution_commit"]
    require(re.fullmatch(r"[0-9a-f]{40}",old_head) is not None
            and subprocess.run(["git","merge-base","--is-ancestor",old_head,head],cwd=ROOT).returncode==0,
            "Previous commit is not an ancestor")
    changes=git("diff","--name-only",old_head,head).splitlines()
    require(set(changes)<= {"scripts/run_s801_reproduction.py","tests/test_s801_reproduction.py",
                            "docs/SPRINT-8.1-REPRODUCIBILITY.md"},
            "Recovery must not change proof sources")
    out.mkdir(parents=True,exist_ok=False)
    env=clean_env()
    summary={"schema":"QCL-S8-01-REPRODUCTION-1","status":"S801_REPRODUCTION_INCOMPLETE",
             "evidence_baseline":BASE,"execution_commit":head,"started_at_utc":utc(),
             "independent_external_review":False,"novelty_established":False,
             "recovery":{"previous_execution_commit":old_head,"reused_files":list(RECOVER_FILES),
                         "previous_manifest_differences":differences,
                         "rerun_stages":["environment","recovery-tests","reference-96"],
                         "full_suite_execution_commit":old_head}}
    try:
        shutil.copyfile(previous/"summary.json",out/"previous-summary.json")
        shutil.copyfile(previous/"manifest.json",out/"previous-manifest.json")
        for name in RECOVER_FILES:
            target="previous-"+name if name in ("environment.json","packages.json",
                      "requirements-reproduction.txt","pip-check.log","numeric-config.log") else name
            shutil.copyfile(previous/name,out/target)
        capture_environment(out,env)
        run(out,"recovery-tests",["-m","pytest","tests/test_s801_reproduction.py",
             "-o","addopts=","-v","--junitxml="+str(out/"recovery-tests.xml")],env,timeout=180)
        check_recovery_metadata(out,summary)
        run(out,"reference-96",["scripts/verify_qcs01_qccc_reference_certificate.py",REPORT,
            "--run-certification","--acknowledge-high-memory-risk","--precision-bits","96",
            "--rss-limit-mib","4096","--wall-limit-seconds","1800",
            "--output",str(out/"reference-96.json")],env)
        summary["results"]=check_outputs(out)
        require(baseline(out,previous)==head,"Execution commit changed")
        summary["status"]="S801_REPRODUCTION_PASS"
    except (Exception,KeyboardInterrupt) as e:
        summary["error"]=f"{type(e).__name__}: {e}"
        raise
    finally:
        summary["finished_at_utc"]=utc()
        json_write(out/"summary.json",summary)
        json_write(out/"manifest.json",manifest(out))
    return verify_package(out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--output",type=Path)
    g.add_argument("--verify-only",type=Path)
    p.add_argument("--recover-from",type=Path,help="Reuse validated stages of interrupted final-stage attempt")
    a=p.parse_args()
    if a.verify_only:
        require(a.recover_from is None,"Recovery requires --output")
        result=verify_package(a.verify_only.resolve())
    else:
        out=a.output.resolve()
        require(out.parent==ROOT/"evidence" and out.name.startswith("s801-"),
                "Use a new evidence/s801-* directory")
        result=recover(a.recover_from.resolve(),out) if a.recover_from else reproduce(out)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
