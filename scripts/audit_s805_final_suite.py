#!/usr/bin/env python3
"""Verify final-suite JUnit inventory and archive local evidence hashes.

This audits recorded test results, not test execution or proof arithmetic.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
E=ROOT/"evidence"
ARCHIVES=(
    "s801-reproduction-mac-recovered/full-tests.xml",
    "s801-reproduction-mac-recovered/recovery-tests.xml",
    "s802-strengthened-bounds-tests.xml",
    "s803-pair-tests.xml",
    "s804-integer-psd-tests.xml",
    "s804b-dyadic-tests.xml",
)
BASE="1c6d81d248c8fa3af8759ecf5bda4baf01406cdc"


def require(ok,message):
    if not ok:raise ValueError(message)


def digest(p):return sha256(p.read_bytes()).hexdigest()


def inventory(p):
    tree=ET.parse(p)
    cases=Counter();skips=Counter();fails=0;errors=0
    for t in tree.iter("testcase"):
        key=(t.attrib.get("classname",""),t.attrib["name"])
        cases[key]+=1
        skips[key]+=int(t.find("skipped") is not None)
        fails+=int(t.find("failure") is not None)
        errors+=int(t.find("error") is not None)
    skips=+skips
    require(sum(cases.values())>0 and not fails and not errors,
            f"Empty or failing suite: {p}")
    suites=list(tree.iter("testsuite"))
    require(len(suites)==1,"Expected a single pytest JUnit suite")
    attrs=suites[0].attrib
    require(int(attrs["tests"])==sum(cases.values()) and int(attrs["skipped"])==sum(skips.values())
            and int(attrs["failures"])==int(attrs["errors"])==0,"JUnit totals mismatch")
    return cases,skips


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,text=True).strip()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    folder=a.folder.resolve()
    required=Counter();allowed_skips=Counter()
    archived={}
    for path in ARCHIVES:
        old,skip=inventory(E/path)
        required|=old;allowed_skips|=skip
        archived[path]=digest(E/path)
    current,skips=inventory(folder/"tests.xml")
    missing=required-current
    require(not missing,"Missing archived test identities: "+repr(missing))
    require(not skips-allowed_skips,"Unexpected skipped test identities: "+repr(skips-allowed_skips))
    revision=(folder/"execution-commit.txt").read_text().strip()
    require(re.fullmatch(r"[0-9a-f]{40}",revision) is not None,"Invalid execution commit")
    require(subprocess.run(["git","merge-base","--is-ancestor",BASE,revision],cwd=ROOT).returncode==0,
            "Execution commit is not descended from revised evidence baseline")
    require(not git("diff","--name-only",revision,"HEAD","--","src","scripts","tests","pyproject.toml"),
            "Proof or test source changed since execution")
    require(not git("status","--porcelain","--","src","scripts","tests","pyproject.toml"),
            "Proof or test source has uncommitted changes")
    artifacts={}
    for name in ("tests.xml","tests.log","execution-commit.txt","packages.json","pip-check.txt"):
        f=folder/name
        require(f.is_file() and f.stat().st_size>0,"Missing evidence: "+name)
        artifacts[name]={"sha256":digest(f),"bytes":f.stat().st_size}
    pkgs=json.loads((folder/"packages.json").read_text())
    require(isinstance(pkgs,list) and all("name" in x and "version" in x for x in pkgs),"Invalid package inventory")
    require((folder/"pip-check.txt").read_text().strip()=="No broken requirements found.",
            "pip check did not pass")
    result={"schema_version":"QCL-S805-FINAL-SUITE-1","status":"S805_FINAL_SUITE_AUDIT_PASS",
            "evidence_baseline":BASE,"execution_commit":revision,
            "archived_test_identities_required":sum(required.values()),
            "tests":sum(current.values()),"passed":sum(current.values())-sum(skips.values()),
            "skipped":sum(skips.values()),"failures":0,"errors":0,
            "skipped_ids":[list(k) for k in sorted(skips)],
            "archive_sha256":archived,"artifacts":artifacts,
            "test_execution_replayed":False,"proof_arithmetic_replayed":False,
            "independent_external_review":False,"novelty_established":False}
    require(a.output.suffix==".json" and not a.output.exists(),"Use fresh JSON output")
    with a.output.open("x") as f:json.dump(result,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":main()
