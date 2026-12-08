"""
Test for issue #129: a model_building crystal with no MTZ file is an error unless listed in mtz_missing_ok.
"""

import os
import shutil
import sqlite3
from pathlib import Path

import pytest
import yaml

from xchemalign import utils
from xchemalign.collator import Collator
from xchemalign.utils import Constants

DATASET = "Mpro-IBM0045"


@pytest.fixture(autouse=True)
def clean_logger():
    # the logger is a singleton, and any errors already in it stop the collator validating the data
    logger = utils.get_singleton_logger()
    logger.errors.clear()
    yield
    logger.errors.clear()


def _validate(tmp_path: Path, mtz_entry, mtz_missing_ok: list[str]) -> Collator:
    """Run validation against a copy of the inputs in which DATASET has the given SoakDB MTZ entry."""
    version_dir = tmp_path / "upload-v3"
    (version_dir / "upload_1").mkdir(parents=True)
    os.symlink(version_dir, tmp_path / "upload-current", target_is_directory=True)
    shutil.copy("test-data/assemblies.yaml", version_dir / "assemblies.yaml")

    with open("test-data/config_1.yaml") as f:
        config = yaml.safe_load(f)

    inputs = tmp_path / "inputs"
    shutil.copytree(config[Constants.CONFIG_BASE_DIR], inputs, symlinks=True)
    config[Constants.CONFIG_BASE_DIR] = str(inputs)
    config[Constants.CONFIG_MTZ_MISSING_OK] = mtz_missing_ok
    with open(version_dir / "config.yaml", "w") as f:
        yaml.dump(config, f, sort_keys=False)

    model_building = config["inputs"][0]
    soakdb = inputs / model_building["dir"] / model_building["soakdb"]
    con = sqlite3.connect(soakdb)
    with con:
        cursor = con.execute(
            "UPDATE mainTable SET {} = ? WHERE {} = ?".format(
                Constants.SOAKDB_COL_MTZ_LATEST, Constants.SOAKDB_XTAL_NAME
            ),
            (mtz_entry, DATASET),
        )
    con.close()
    assert cursor.rowcount == 1

    c = Collator(str(tmp_path))
    c.validate()
    return c


@pytest.mark.parametrize("mtz_entry", [None, "/no/such/file.mtz"])
def test_missing_mtz_is_error(tmp_path, mtz_entry):
    c = _validate(tmp_path, mtz_entry, [])

    assert len(c.errors) == 1, c.errors
    assert DATASET in c.errors[0]
    assert Constants.CONFIG_MTZ_MISSING_OK in c.errors[0]


@pytest.mark.parametrize("mtz_entry", [None, "/no/such/file.mtz"])
def test_missing_mtz_allowed(tmp_path, mtz_entry):
    c = _validate(tmp_path, mtz_entry, [DATASET])

    assert c.errors == []
    assert any(DATASET in w and Constants.CONFIG_MTZ_MISSING_OK in w for w in c.warnings), c.warnings
