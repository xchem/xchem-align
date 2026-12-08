"""
Integration test for issue #125: the collator must treat a crystal as ``superseded`` when any relevant
file (MTZ, CIF, event map) changes, even if the PDB file is unchanged, and must copy the changed file.

Scenario:
  * upload_1 collates test-data/inputs_1 (copied to a temp dir so the inputs can be modified).
  * the MTZ of one crystal, the event map of another and the ligand CIF of a third are modified.
  * upload_2 is run.

Expected outcome:
  * the modified crystals are ``superseded`` and the changed file is copied into upload_2;
  * the unchanged files of those crystals keep pointing at upload_1;
  * a crystal with no changes is ``unchanged``.
"""

import os
import shutil
from pathlib import Path

import yaml

from xchemalign.collator import Collator
from xchemalign.utils import Constants

MODEL_BUILDING = "dls/labxchem/data/2020/lb27995-1/processing/analysis/model_building"
PANDDAS = "dls/labxchem/data/2020/lb27995-1/processing/analysis/panddas/processed_datasets"

MTZ_CHANGED = "Mpro-IBM0045"
EVENT_MAP_CHANGED = "Mpro-IBM0058"
CIF_CHANGED = "Mpro-IBM0078"
UNCHANGED = "Mpro-IBM0045_icode"


def _read_meta(upload_dir: Path) -> dict:
    with open(upload_dir / Constants.METADATA_XTAL_FILENAME.format("")) as f:
        return yaml.safe_load(f)


def _run_collator(working_dir: Path):
    c = Collator(str(working_dir), no_validate_configs=True)
    meta = c.validate()
    assert meta is not None and len(c.logger.errors) == 0, c.logger.errors
    c.run(meta)


def _append(path: Path, data: bytes):
    with open(path, "ab") as f:
        f.write(data)


def _setup(tmp_path):
    inputs = tmp_path / "inputs"
    shutil.copytree("test-data/inputs_1", inputs)

    version_dir = tmp_path / "work" / "upload-v3"
    (version_dir / "upload_1").mkdir(parents=True)
    os.symlink(version_dir, tmp_path / "work" / "upload-current", target_is_directory=True)
    shutil.copy("test-data/assemblies.yaml", version_dir / "assemblies.yaml")
    with open("test-data/config_1.yaml") as f:
        config = yaml.safe_load(f)
    config["base_dir"] = str(inputs)
    with open(version_dir / "config.yaml", "w") as f:
        yaml.dump(config, f, sort_keys=False)
    return inputs, tmp_path / "work", version_dir


def test_changed_mtz_cif_and_event_map_supersede(tmp_path):
    inputs, working_dir, version_dir = _setup(tmp_path)

    _run_collator(working_dir)
    xtals_1 = _read_meta(version_dir / "upload_1")[Constants.META_XTALS]
    for name in (MTZ_CHANGED, EVENT_MAP_CHANGED, CIF_CHANGED, UNCHANGED):
        assert xtals_1[name][Constants.META_STATUS] == Constants.META_STATUS_NEW

    # modify one non-PDB file in each of three crystals
    mb = inputs / MODEL_BUILDING
    mtz = inputs / xtals_1[MTZ_CHANGED][Constants.META_XTAL_FILES][Constants.META_XTAL_MTZ][Constants.META_SOURCE_FILE]
    cif = inputs / xtals_1[CIF_CHANGED][Constants.META_XTAL_FILES][Constants.META_XTAL_CIF][Constants.META_SOURCE_FILE]
    event_map = next((inputs / PANDDAS / EVENT_MAP_CHANGED).glob("*.ccp4"))
    assert mb.is_dir()
    _append(mtz, b"\0changed")
    _append(cif, b"\n# changed\n")
    _append(event_map, b"\0changed")

    (version_dir / "upload_2").mkdir()
    _run_collator(working_dir)
    xtals_2 = _read_meta(version_dir / "upload_2")[Constants.META_XTALS]

    # all three are superseded even though their PDB files did not change
    for name in (MTZ_CHANGED, EVENT_MAP_CHANGED, CIF_CHANGED):
        assert xtals_2[name][Constants.META_STATUS] == Constants.META_STATUS_SUPERSEDED, name
    assert xtals_2[UNCHANGED][Constants.META_STATUS] == Constants.META_STATUS_UNCHANGED

    # the changed file is copied to upload_2, the unchanged PDB still points at upload_1
    files = xtals_2[MTZ_CHANGED][Constants.META_XTAL_FILES]
    mtz_file = files[Constants.META_XTAL_MTZ][Constants.META_FILE]
    assert mtz_file.startswith("upload_2/"), mtz_file
    assert (version_dir / mtz_file).is_file()
    assert files[Constants.META_XTAL_PDB][Constants.META_FILE].startswith("upload_1/")

    files = xtals_2[CIF_CHANGED][Constants.META_XTAL_FILES]
    cif_file = files[Constants.META_XTAL_CIF][Constants.META_FILE]
    assert cif_file.startswith("upload_2/"), cif_file
    assert (version_dir / cif_file).is_file()

    events = xtals_2[EVENT_MAP_CHANGED][Constants.META_XTAL_FILES][Constants.META_BINDING_EVENT]
    event_files = [e[Constants.META_FILE] for e in events if e.get(Constants.META_FILE)]
    assert event_files and all(f.startswith("upload_2/") for f in event_files), event_files
    assert all((version_dir / f).is_file() for f in event_files)

    # the unchanged crystal is not re-copied at all, and unchanged event maps are not re-copied
    assert not (version_dir / "upload_2" / "crystallographic_files" / UNCHANGED).exists()
    events = xtals_2[MTZ_CHANGED][Constants.META_XTAL_FILES][Constants.META_BINDING_EVENT]
    assert events and all(e[Constants.META_FILE].startswith("upload_1/") for e in events)


def test_mtz_missing_then_restored_supersedes(tmp_path):
    inputs, working_dir, version_dir = _setup(tmp_path)

    # find the MTZ of a crystal and hide it for upload_1
    mtz = next((inputs / MODEL_BUILDING / MTZ_CHANGED).glob("Refine_*/*.mtz"))
    hidden = mtz.with_name(mtz.name + ".hidden")
    mtz.rename(hidden)
    with open(version_dir / "config.yaml", "a") as f:
        yaml.dump({Constants.CONFIG_MTZ_MISSING_OK: [MTZ_CHANGED]}, f)

    _run_collator(working_dir)
    files_1 = _read_meta(version_dir / "upload_1")[Constants.META_XTALS][MTZ_CHANGED][Constants.META_XTAL_FILES]
    assert Constants.META_XTAL_MTZ not in files_1

    # restore the MTZ for upload_2
    hidden.rename(mtz)
    (version_dir / "upload_2").mkdir()
    _run_collator(working_dir)
    xtal_2 = _read_meta(version_dir / "upload_2")[Constants.META_XTALS][MTZ_CHANGED]

    assert xtal_2[Constants.META_STATUS] == Constants.META_STATUS_SUPERSEDED
    # the keys keep their standard order
    assert list(xtal_2[Constants.META_XTAL_FILES])[:4] == [
        Constants.META_XTAL_PDB,
        Constants.META_XTAL_MTZ,
        Constants.META_XTAL_CIF,
        Constants.META_BINDING_EVENT,
    ]
    mtz_file = xtal_2[Constants.META_XTAL_FILES][Constants.META_XTAL_MTZ][Constants.META_FILE]
    assert mtz_file.startswith("upload_2/"), mtz_file
    assert (version_dir / mtz_file).is_file()
