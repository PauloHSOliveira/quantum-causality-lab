"""Regression fixtures; full interval reconstruction is a separate run."""
from fractions import Fraction as F
from pathlib import Path
import sys
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from audit_s803_pair_selection import audit,indices
from run_s803_pair_sensitivity import cases,selected_cases,summarize_case,ORDERS,DIMS,SHIFT


@pytest.mark.parametrize("n",[4,6,8,10])
def test_integer_selection(n):
    ix=indices(n)
    assert len(ix)==len(set(ix))==n and ix[0]==0 and ix[-1]==76
    assert all(k<=76 for k in ix)


def test_exact_archived_selection():
    r=audit()
    assert r["status"]=="S803_PAIR_SELECTION_AUDIT_PASS"
    assert r["orbit_count"]==77
    assert r["samples"]["8"]["indices"]==[0,10,21,32,43,54,65,76]
    assert sum(int(k)*v for k,v in r["orbit_size_histogram"].items())==3600
    assert len(r["certified_pairs"])==8
    assert not r["selection_depends_on_optimizer"]


def test_subsets_are_frozen():
    c=cases()
    assert len(c)==11 and len(selected_cases("baseline"))==1
    assert all(len(c[f"drop-{i}"])==7 and i not in c[f"drop-{i}"] for i in range(8))
    assert len(c["subset-four"])==4 and len(c["subset-six"])==6


def ep(v):
    v=F(v)
    assert v.denominator&(v.denominator-1)==0
    return {"mantissa":str(v.numerator),"exponent2":-(v.denominator.bit_length()-1)}


def fixture():
    rows=[{"order":o,"twice_spin":2*j,"dimension":d,"positive_verified":True,
           "frobenius_squared_upper":ep(F(1,4)),"positivity_gap_lower":ep(F(3,4))}
          for o in ORDERS for j,d in enumerate(DIMS)]
    return rows,ep(SHIFT),ep(64*SHIFT-F(1,1024)),ep(F(1,1024))


def test_complete_certificate():
    rows,t,b,m=fixture()
    c=summarize_case("all-eight",cases()["all-eight"],rows,t,b,m,F(1,2))
    assert c["rigorous_certificate"] and F(c["half_diamond_lower"])==F(1,4096)


@pytest.mark.parametrize("failure",["partial","nonpositive_margin","failed_psd"])
def test_inconclusive_not_feasible(failure):
    rows,t,b,m=fixture()
    if failure=="partial":rows=rows[:35]
    if failure=="nonpositive_margin":m=ep(0)
    if failure=="failed_psd":rows[-1]["positive_verified"]=False
    c=summarize_case("all-eight",cases()["all-eight"],rows,t,b,m,F(1,2))
    assert c["status"]=="FIXED_WITNESS_INCONCLUSIVE"
    assert c["qc_cc_feasibility"]=="UNKNOWN" and c["half_diamond_lower"] is None


@pytest.mark.parametrize("failure",["wrong_order","wrong_subset","bad_gap","inflated_margin","wrong_shift"])
def test_corrupt_case_rejected(failure):
    rows,t,b,m=fixture()
    ix=cases()["all-eight"]
    if failure=="wrong_order":rows[0]["order"]="BBAA"
    if failure=="wrong_subset":ix=ix[:-1]
    if failure=="bad_gap":rows[0]["positivity_gap_lower"]=ep(1)
    if failure=="inflated_margin":m=ep(1)
    if failure=="wrong_shift":t=ep(0)
    with pytest.raises(ValueError):
        summarize_case("all-eight",ix,rows,t,b,m,F(1,2))
