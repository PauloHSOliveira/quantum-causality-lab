"""Orchestration gate tests; no certificate reconstruction or optimization."""
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from run_s801_reproduction import (
    ROOT, CASES, read_json, check_certificate, check_tests, manifest, digest,
)


@pytest.mark.parametrize("stem,bits,ref,archive",CASES)
def test_archived_certificate_gate(stem,bits,ref,archive):
    c=read_json(ROOT/"evidence"/archive)
    assert check_certificate(c,c,bits,ref)>Fraction(999,10**6)


@pytest.mark.parametrize("failure",["margin","sector","provenance","worker","positive"])
def test_certificate_corruption_rejected(failure):
    old=read_json(ROOT/"evidence"/CASES[-1][3])
    c=deepcopy(old)
    if failure=="margin":
        c["margin_lower_endpoint"]={"mantissa":"0","exponent2":0}
    if failure=="sector":c["sector_checks"].pop()
    if failure=="provenance":c["input_witness_sha256"]="0"*64
    if failure=="worker":c["monitor"]["worker_exit_code"]=1
    if failure=="positive":
        c["sector_checks"][0]["frobenius_squared_upper"]={"mantissa":"1","exponent2":0}
    with pytest.raises(ValueError):
        check_certificate(c,old,96,True)


def make_xml(path,cases):
    suite=ET.Element("testsuite",tests=str(len(cases)),errors="0",failures="0",
                     skipped=str(sum(skip for _,_,skip in cases)))
    for module,name,skip in cases:
        c=ET.SubElement(suite,"testcase",classname=module,name=name)
        if skip:ET.SubElement(c,"skipped")
    ET.ElementTree(suite).write(path)


def test_junit_gate(tmp_path):
    old=tmp_path/"old.xml";new=tmp_path/"new.xml"
    cases=[("tests.old","test_a",False),("tests.old","test_b",True)]
    make_xml(old,cases)
    make_xml(new,cases+[("tests.test_s801_reproduction","test_c",False)])
    assert check_tests(new,[old])["passed"]==2


@pytest.mark.parametrize("failure",["missing","new_skip","no_runner"])
def test_junit_gate_rejects(failure,tmp_path):
    old=tmp_path/"old.xml";new=tmp_path/"new.xml"
    cases=[("tests.old","test_a",False)]
    make_xml(old,cases)
    extra=[("tests.test_s801_reproduction","test_c",False)]
    if failure=="missing":cases=[]
    if failure=="new_skip":cases=[("tests.old","test_a",True)]
    if failure=="no_runner":extra=[]
    make_xml(new,cases+extra)
    with pytest.raises(ValueError):check_tests(new,[old])


def test_manifest_includes_worker_logs(tmp_path):
    p=tmp_path/"reference.worker.log";p.write_text("worker complete")
    a=manifest(tmp_path)
    assert a[p.name]["sha256"]==digest(p)
    p.write_text("changed")
    assert manifest(tmp_path)!=a
