"""Structural validation, not adaptive feasibility."""
import itertools
import pytest
from qclab.qcs01_qccc_tree import histories,children,block_dims,inventory
from qclab.qcs01_su2_fo4_causal import layout


@pytest.mark.parametrize("a,b",[(1,1),(2,1),(1,2),(2,2),(2,0),(0,1)])
def test_history_tree(a,b):
    levels=histories(a,b)
    expected={"".join(p) for p in itertools.permutations("A"*a+"B"*b)}
    assert set(levels[-1])==expected
    for k,level in enumerate(levels):
        assert len(level)==len(set(level))
        assert all(len(h)==k for h in level)
        if k<len(levels)-1:
            assert sorted(q for h in level for q in children(h,levels))==sorted(levels[k+1])
    assert all(children(h,levels)==() for h in levels[-1])


def test_full_inventory():
    v=inventory()
    assert v["history_counts"]==[1,2,4,6,6]
    assert v["prefix_count"]==18
    assert v["residual_family_count"]==19
    assert v["terminal_count"]==6
    assert list(v["terminal_sector_dimensions"].values())==[168,360,300,140,36,4]
    assert v["leaf_only_real_hermitian_coordinates"]==1612416
    assert v["global_physical_trace"]==64
    assert v["qcs01_status"]=="UNKNOWN"


@pytest.mark.parametrize("n,c",[(1,1),(2,1),(3,1),(4,1),(5,1),(6,1),(7,1),(8,1),(9,1),(10,2)])
def test_layout_against_existing_schur(n,c):
    expected={int(j):v["block_dim"] for j,v in layout(n,c)["spin_sectors"].items()}
    assert block_dims(n,c)==expected


@pytest.mark.parametrize("a,b",[(0,0),(3,1),(1,-1),(True,1)])
def test_invalid_budget(a,b):
    with pytest.raises(ValueError):histories(a,b)


def test_invalid_history():
    with pytest.raises(ValueError):children("AAAAA",histories())
