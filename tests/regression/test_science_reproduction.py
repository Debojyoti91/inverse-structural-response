"""Science (v2) Level-2 reproduction: every computed manuscript quantity must PASS (no quantum chemistry)."""
import pytest

pytestmark = pytest.mark.science


@pytest.fixture(scope="module")
def ledger():
    from reproduction import common, run_all
    L = common.Ledger()
    for m in run_all.MODULES:
        m.run(L)
    return L


def test_no_failed_checks(ledger):
    failed = [r["check_id"] for r in ledger.rows if r["result"] == "FAIL"]
    assert failed == []


DOCUMENTED_DISCREPANCIES = {"MF.C12.cold_S11", "DS1.S11.D19", "DS1.S11.D20"}


def test_only_documented_discrepancies(ledger):
    assert {r["check_id"] for r in ledger.rows if r["result"] == "DISCREPANCY"} == DOCUMENTED_DISCREPANCIES


def test_every_computed_row_has_a_comparison(ledger):
    for r in ledger.rows:
        if r["result"] != "NOT_COMPUTED":
            assert r["published_value"] or r["archived_value"], r["check_id"]


@pytest.mark.parametrize("cid,expected", [("SEL.BD.Pi", 6.42), ("SEL.VA.Pi", 11.59), ("SEL.MMN.Pi", 20.75),
                                          ("SEL.BD.obs", 6.32), ("SEL.VA.obs", 10.69), ("SEL.MMN.bound", 18.685)])
def test_headline_selectivity(ledger, cid, expected):
    r = next(r for r in ledger.rows if r["check_id"] == cid)
    assert round(float(r["reproduced_value"]), len(str(expected).split(".")[1])) == expected


def test_mmn_is_a_saddle_not_a_minimum(ledger):
    r = next(r for r in ledger.rows if r["check_id"] == "SEL.MMN.lmin")
    assert float(r["reproduced_value"]) < 0
    assert next(r for r in ledger.rows if r["check_id"] == "SEL.MMN.nneg")["reproduced_value"] == "1.0"


def test_ksi_coupled_susceptibility(ledger):
    r = next(r for r in ledger.rows if r["check_id"] == "KSI.chi")
    assert float(r["reproduced_value"]) == pytest.approx(4.9986087, abs=5e-8)


def test_status_classes_are_consistent(ledger):
    for r in ledger.rows:
        if r["result"] == "NOT_COMPUTED":
            assert r["status_class"] in (3, 4, 5, 6, 7, 8), r["check_id"]


def test_every_row_has_an_authoritative_location(ledger):
    import csv
    from reproduction import common
    with (common.PKG / "AUTHORITATIVE_LOCATIONS.csv").open(newline="") as f:
        auth = {r["check_id"]: r for r in csv.DictReader(f)}
    ids = [r["check_id"] for r in ledger.rows]
    assert len(ids) == len(set(ids))
    assert set(ids) == set(auth)
    assert all(auth[c]["authoritative_location"] for c in ids)


def test_no_unresolved_rows(ledger):
    """rc.2: the nine statements left at class 7 in rc.1 are re-derived from archived records."""
    assert [r["check_id"] for r in ledger.rows if r["status_class"] == 7] == []


@pytest.mark.parametrize("cid,lo,hi", [("TRZ.short_survey", 1.095, 1.105), ("TRZ.short_survey.max", 2.235, 2.245),
                                       ("TRZ.short_survey.median", 1.265, 1.275)])
def test_shortest_route_survey(ledger, cid, lo, hi):
    r = next(r for r in ledger.rows if r["check_id"] == cid)
    assert lo <= float(r["reproduced_value"]) < hi
