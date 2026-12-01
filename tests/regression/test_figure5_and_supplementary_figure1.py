"""Regression: publication renditions of Figure 5 and Supplementary Fig. 1.

Scientific equivalence is checked on matplotlib's artist data, independent of fonts and rasterisation:
the publication rendition of Figure 5 must plot exactly the same markers, lines, bars, axis limits and
axes rectangles as the approved archive-ID figure, differing only in the documented label text.
"""
import importlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.regression

pytest.importorskip("matplotlib")
pytest.importorskip("pandas")
rdkit = pytest.importorskip("rdkit")


@pytest.fixture(scope="module")
def f5(root):
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(root / "figures/Figure5"))
    import matplotlib
    matplotlib.use("Agg")
    mod = importlib.import_module("figure5_publication")
    arch_fig, arch = mod.build("archive")
    arch_fig.set_dpi(600)
    arch_fig.canvas.draw()
    pub_fig, pub = mod.build("publication")
    pub_fig.canvas.draw()
    yield mod, arch_fig, arch, pub_fig, pub
    import matplotlib.pyplot as plt
    plt.close("all")
    sys.path.remove(str(root / "figures/Figure5"))


def artist_data(ax):
    out = {"xlim": np.round(ax.get_xlim(), 10).tolist(), "ylim": np.round(ax.get_ylim(), 10).tolist()}   # autoscale noise ~1e-15
    out["offsets"] = [np.asarray(c.get_offsets()).round(12).tolist() for c in ax.collections]
    out["lines"] = [np.asarray(ln.get_xydata()).round(12).tolist() for ln in ax.lines]
    out["patches"] = [(round(p.get_x(), 12), round(p.get_y(), 12), round(p.get_width(), 12), round(p.get_height(), 12))
                      for p in ax.patches if hasattr(p, "get_width")]
    return out


def test_plotted_data_identical(f5):
    _, _, arch, _, pub = f5
    for k in ("a", "b", "c", "ctrl", "d", "e", "f"):
        assert artist_data(arch[k]) == artist_data(pub[k]), k


def test_panels_a_to_f_keep_archived_geometry(f5):
    mod, _, arch, _, pub = f5
    H = 9.2 + mod.G_HEIGHT
    for k in ("a", "b", "c", "status", "ctrl", "d", "e", "f"):
        x0, y0, w, h = arch[k].get_position().bounds
        X0, Y0, W, Hh = pub[k].get_position().bounds
        assert X0 == pytest.approx(x0, abs=1e-12) and W == pytest.approx(w, abs=1e-12)
        assert Y0 * H == pytest.approx(mod.G_HEIGHT + y0 * 9.2, abs=1e-9) and Hh * H == pytest.approx(h * 9.2, abs=1e-9)


def test_labels_are_the_documented_mapping(f5, root):
    mod, _, arch, _, pub = f5
    num = mod.number_map()
    assert {num[k] for k in ("T01", "T02", "T03", "L21", "P5", "T06", "Q06", "Q07")} == {"1", "2", "3", "21", "16", "6", "12", "13"}
    a_arch = sorted(t.get_text() for t in arch["a"].texts if t.get_text() in num)
    a_pub = sorted(t.get_text() for t in pub["a"].texts if t.get_text() in num.values())
    assert sorted(num[x] for x in a_arch) == a_pub
    assert [t.get_text() for t in pub["b"].get_yticklabels()] == ["1", "2", "3"]
    assert pub["e"].get_xlabel() == "Compound 2: N (kJ mol⁻¹)"
    status_pub = {t.get_text() for t in pub["status"].texts}
    assert {"Outcome", "Geometry-led", "Geometry-led (pair)", "Not geometry-led", "Indeterminate"} <= status_pub
    assert not any(x in " ".join(t.get_text() for ax in pub.values() for t in ax.texts) for x in ("T01", "T02", "T03", "L21", "Q06", "Q07"))


def test_panel_g_structures_are_compounds_1_to_3(f5, root):
    _, _, _, _, pub = f5
    labels = [[t.get_text() for t in pub[f"g{i}"].texts][-1] for i in (1, 2, 3)]
    assert labels == ["1", "2", "3"]
    sys.path.insert(0, str(root / "figures/SupplementaryFigure1"))
    try:
        st = importlib.import_module("structures")
        checks = {c["archive_id"]: c for c in st.identity_checks(st.load_graphs())}
    finally:
        sys.path.remove(str(root / "figures/SupplementaryFigure1"))
    for ident, n in (("T01", "1"), ("T02", "2"), ("T03", "3")):
        c = checks[ident]
        assert c["manuscript_number"] == n and c["canonical_smiles_equals_table_S26"] and c["mapped_N_site_labels"] == [1, 2, 4]


def test_supplementary_figure1_identity(root):
    sys.path.insert(0, str(root / "figures/SupplementaryFigure1"))
    try:
        st = importlib.import_module("structures")
        checks = st.identity_checks(st.load_graphs())
    finally:
        sys.path.remove(str(root / "figures/SupplementaryFigure1"))
    assert len(checks) == 23
    for c in checks:
        for k in ("formula_matches_build_record", "mapped_smiles_equals_identity_master", "canonical_smiles_equals_identity_master",
                  "canonical_smiles_equals_table_S26", "formula_equals_table_S26"):
            assert c[k] is True, (c["archive_id"], k)
        assert c["element_sequence_matches_build_record"] in (True, None) and c["bond_list_matches_build_record"] in (True, None)
