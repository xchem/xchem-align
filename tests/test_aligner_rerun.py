# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0

"""Unit tests for re-running aligner over the output of an earlier run."""

import sys
from pathlib import Path

import pytest
import yaml

from xchemalign import aligner, utils

C = utils.Constants

COLLATOR_FILES = [
    "meta_collator.yaml",
    "meta_collator_0.yaml",
    "config.yaml",
    "collator.log",
    "crystallographic_files/x1/x1.pdb",
    "extra_files/notes.txt",
    "something_else.yaml",
]

ALIGNER_FILES = [name for name in aligner.ALIGNER_OUTPUT_NAMES if name != C.META_ALIGNED_FILES] + [
    f"{C.META_ALIGNED_FILES}/x1/x1_A_1.pdb"
]


def _write(path, content="x"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)


def _snapshot(root):
    """Every file and symlink under root, with its content."""
    return {
        str(p.relative_to(root)): p.read_text() if p.is_file() else None
        for p in sorted(root.rglob("*"))
        if p.is_file() or p.is_symlink()
    }


@pytest.fixture
def working_dir(tmp_path):
    current = tmp_path / "upload-v3"
    meta = yaml.safe_dump({C.META_DATA_FORMAT_VERSION: utils.DATA_FORMAT_VERSION})
    _write(current / "config.yaml", "{}")
    _write(current / C.ASSEMBLIES_FILENAME)
    for version in ("upload_1", "upload_2"):
        for name in COLLATOR_FILES:
            _write(current / version / name)
        for name in ALIGNER_FILES:
            _write(current / version / name)
        _write(current / version / C.METADATA_COLLATOR_FILENAME, meta)
    # an incremental alignment symlinks to files from the previous version
    (current / "upload_2" / C.META_ALIGNED_FILES / "x1" / "old.pdb").symlink_to(
        current / "upload_1" / C.META_ALIGNED_FILES / "x1" / "x1_A_1.pdb"
    )
    (tmp_path / "upload-current").symlink_to("upload-v3")
    return tmp_path


@pytest.fixture
def run_main(working_dir, monkeypatch):
    """Run aligner.main() with the alignment itself stubbed out. Returns a function giving the number of runs."""
    runs = []
    monkeypatch.setattr(utils, "LOG", None)
    monkeypatch.setattr(aligner.Aligner, "run", lambda self: runs.append(self.version_dir))

    def _run(*args, tty=True, answer=None):
        def _input(prompt):
            if answer is None:
                raise AssertionError("unexpected prompt")
            if isinstance(answer, BaseException):
                raise answer
            return answer

        monkeypatch.setattr(sys, "argv", ["aligner", "-d", str(working_dir), *args])
        monkeypatch.setattr(sys.stdin, "isatty", lambda: tty, raising=False)
        monkeypatch.setattr("builtins.input", _input)
        aligner.main()
        return len(runs)

    return _run


def _expected_after_delete(before):
    """Only the aligner output of the latest version dir goes."""
    prefix = "upload-v3/upload_2/"
    deleted = {prefix + name for name in ALIGNER_FILES} | {prefix + C.META_ALIGNED_FILES + "/x1/old.pdb"}
    # aligner.log is written again at the end of the run
    return {k: v for k, v in before.items() if k not in deleted}


@pytest.mark.parametrize(
    "args, kwargs", [((), {"answer": "y"}), ((), {"answer": " YES "}), (("--delete-existing",), {})]
)
def test_deletes_only_latest_aligner_output(working_dir, run_main, args, kwargs):
    before = _snapshot(working_dir / "upload-v3")
    before = {f"upload-v3/{k}": v for k, v in before.items()}

    assert run_main(*args, **kwargs) == 1

    after = {f"upload-v3/{k}": v for k, v in _snapshot(working_dir / "upload-v3").items()}
    expected = _expected_after_delete(before)
    for log in ("upload-v3/aligner.log", "upload-v3/upload_2/aligner.log"):
        expected.pop(log, None)
        after.pop(log, None)
    assert after == expected
    assert not (working_dir / "upload-v3" / "upload_2" / C.META_ALIGNED_FILES).exists()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"answer": ""},
        {"answer": "n"},
        {"answer": EOFError()},
        {"answer": KeyboardInterrupt()},
        {"tty": False},
    ],
)
def test_nothing_deleted_without_permission(working_dir, run_main, kwargs):
    before = _snapshot(working_dir / "upload-v3" / "upload_2")

    with pytest.raises(SystemExit) as e:
        run_main(**kwargs)

    assert e.value.code == 1
    assert _snapshot(working_dir / "upload-v3" / "upload_2") == before


def test_validate_only_deletes_nothing(working_dir, run_main):
    before = _snapshot(working_dir / "upload-v3" / "upload_2")

    assert run_main("--validate", "--delete-existing") == 0

    assert _snapshot(working_dir / "upload-v3" / "upload_2") == before


def test_data_format_mismatch_deletes_nothing(working_dir, run_main):
    version_dir = working_dir / "upload-v3" / "upload_2"
    _write(version_dir / C.METADATA_COLLATOR_FILENAME, yaml.safe_dump({C.META_DATA_FORMAT_VERSION: 2.0}))
    before = _snapshot(version_dir)

    with pytest.raises(SystemExit):
        run_main("--delete-existing")

    assert _snapshot(version_dir) == before
    assert any("data format version (2.0)" in msg for msg in utils.LOG.errors)


def test_symlinked_output_dir_keeps_its_target(working_dir, run_main):
    version_dir = working_dir / "upload-v3" / "upload_2"
    target = working_dir / "elsewhere"
    _write(target / "keep.pdb")
    aligned = version_dir / C.META_ALIGNED_FILES
    aligned.rename(working_dir / "moved_aside")
    aligned.symlink_to(target, target_is_directory=True)

    run_main("--delete-existing")

    assert not aligned.is_symlink()
    assert (target / "keep.pdb").exists()


def test_open_log_file_is_not_previous_output(tmp_path, monkeypatch):
    """Running without -d from inside upload_N puts the live log file in the version dir."""
    log_file = tmp_path / aligner.ALIGNER_LOG_FILENAME
    monkeypatch.setattr(utils, "LOG", None)
    a = aligner.Aligner.__new__(aligner.Aligner)
    a.version_dir = Path(tmp_path)
    a.logger = utils.create_singleton_logger(log_file, 0)

    assert a._find_previous_output() == []
