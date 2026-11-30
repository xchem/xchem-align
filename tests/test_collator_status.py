from xchemalign.collator import Collator
from xchemalign.utils import Constants


def _make_collator(force_superseded=False, rejected_xtals=None):
    # bypass the heavy __init__ (config/working dir); exercise only _get_xtal_status
    c = Collator.__new__(Collator)
    c.force_superseded = force_superseded
    c.rejected_xtals = rejected_xtals or set()
    return c


def _xtal_data(sha256):
    return {Constants.META_XTAL_FILES: {Constants.META_XTAL_PDB: {Constants.META_SHA256: sha256}}}


def test_status_unchanged_when_pdb_identical():
    c = _make_collator()
    old = _xtal_data("aaa")
    new = _xtal_data("aaa")
    assert c._get_xtal_status("xtal-1", old, new) == Constants.META_STATUS_UNCHANGED


def test_status_superseded_when_pdb_differs():
    c = _make_collator()
    old = _xtal_data("aaa")
    new = _xtal_data("bbb")
    assert c._get_xtal_status("xtal-1", old, new) == Constants.META_STATUS_SUPERSEDED


def test_force_superseded_promotes_unchanged():
    c = _make_collator(force_superseded=True)
    old = _xtal_data("aaa")
    new = _xtal_data("aaa")
    assert c._get_xtal_status("xtal-1", old, new) == Constants.META_STATUS_SUPERSEDED


def test_rejected_xtal_stays_deprecated_regardless_of_force():
    c = _make_collator(force_superseded=True, rejected_xtals={"xtal-1"})
    old = _xtal_data("aaa")
    new = _xtal_data("aaa")
    assert c._get_xtal_status("xtal-1", old, new) == Constants.META_STATUS_DEPRECATED


def _xtal_data_full(pdb="p", mtz="m", cif="c", event_maps=None):
    files = {
        Constants.META_XTAL_PDB: {Constants.META_SHA256: pdb},
        Constants.META_XTAL_MTZ: {Constants.META_SHA256: mtz},
        Constants.META_XTAL_CIF: {Constants.META_SHA256: cif},
    }
    if event_maps is not None:
        files[Constants.META_BINDING_EVENT] = [
            {
                Constants.META_PROT_MODEL: 1,
                Constants.META_PROT_CHAIN: "A",
                Constants.META_PROT_RES: res,
                Constants.META_PROT_ALTLOC: "",
                Constants.META_SHA256: sha,
            }
            for res, sha in event_maps.items()
        ]
    return {Constants.META_XTAL_FILES: files}


def test_status_unchanged_when_all_files_identical():
    c = _make_collator()
    old = _xtal_data_full(event_maps={1: "e1"})
    new = _xtal_data_full(event_maps={1: "e1"})
    assert c._get_xtal_status("xtal-1", old, new) == Constants.META_STATUS_UNCHANGED


def test_status_superseded_when_only_mtz_differs():
    c = _make_collator()
    assert (
        c._get_xtal_status("xtal-1", _xtal_data_full(), _xtal_data_full(mtz="m2")) == Constants.META_STATUS_SUPERSEDED
    )


def test_status_superseded_when_only_cif_differs():
    c = _make_collator()
    assert (
        c._get_xtal_status("xtal-1", _xtal_data_full(), _xtal_data_full(cif="c2")) == Constants.META_STATUS_SUPERSEDED
    )


def test_status_superseded_when_event_map_changed():
    c = _make_collator()
    old = _xtal_data_full(event_maps={1: "e1"})
    new = _xtal_data_full(event_maps={1: "e2"})
    assert c._get_xtal_status("xtal-1", old, new) == Constants.META_STATUS_SUPERSEDED


def test_status_superseded_when_event_map_added_or_removed():
    c = _make_collator()
    one = _xtal_data_full(event_maps={1: "e1"})
    two = _xtal_data_full(event_maps={1: "e1", 2: "e2"})
    assert c._get_xtal_status("xtal-1", one, two) == Constants.META_STATUS_SUPERSEDED
    assert c._get_xtal_status("xtal-1", two, one) == Constants.META_STATUS_SUPERSEDED


def test_status_superseded_when_file_added():
    # e.g. an MTZ that was missing in the previous upload is now present
    c = _make_collator()
    assert c._get_xtal_status("xtal-1", _xtal_data("p"), _xtal_data_full(pdb="p")) == Constants.META_STATUS_SUPERSEDED
