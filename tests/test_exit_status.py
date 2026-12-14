# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0

"""Collator and aligner must exit with a non-zero status when they fail."""

import sys
from pathlib import Path

import pytest

from xchemalign import aligner, collator, utils


@pytest.fixture
def working_dir(tmp_path, monkeypatch):
    (tmp_path / "upload-v3" / "upload_1").mkdir(parents=True)
    (tmp_path / "upload-current").symlink_to("upload-v3")
    monkeypatch.setattr(utils, "LOG", None)
    return tmp_path


def _fake_tool(failure, validation_errors, runs):
    """A stand-in for Collator or Aligner that fails in the requested way."""

    class Fake:
        num_alignments = 0
        num_crystals = 0

        def __init__(self, *args, **kwargs):
            self.version_dir = Path("upload_1")
            self.output_path = Path("unused")

        def validate(self):
            for i in range(validation_errors):
                utils.get_singleton_logger().error("validation error", i)
            return validation_errors

        def run(self, *args):
            runs.append(True)
            if failure:
                raise failure

        def _find_previous_output(self):
            return []

    return Fake


@pytest.fixture(params=[(aligner, "Aligner"), (collator, "Collator")], ids=["aligner", "collator"])
def run_main(request, working_dir, monkeypatch):
    module, class_name = request.param
    runs = []

    def _run(*args, failure=None, validation_errors=0):
        monkeypatch.setattr(module, class_name, _fake_tool(failure, validation_errors, runs))
        monkeypatch.setattr(sys, "argv", [module.__name__, "-d", str(working_dir), *args])
        try:
            module.main()
            status = 0
        except SystemExit as e:
            status = e.code
        return status, len(runs)

    return _run


@pytest.mark.parametrize("failure", [ValueError("boom"), Exception(), MemoryError()])
def test_fatal_error_exits_non_zero(run_main, failure):
    assert run_main(failure=failure) == (1, 1)
    assert any("error occurred when running" in msg for msg in utils.LOG.errors)


@pytest.mark.parametrize("args", [(), ("--validate",)])
def test_validation_errors_exit_non_zero(run_main, args):
    assert run_main(*args, validation_errors=1) == (1, 0)
    # a deliberate exit is not an unexpected error
    assert not any("error occurred when running" in msg for msg in utils.LOG.errors)


def test_successful_validate_exits_zero(run_main):
    assert run_main("--validate") == (0, 0)


def test_interrupt_is_not_reported_as_fatal_error(run_main):
    with pytest.raises(KeyboardInterrupt):
        run_main(failure=KeyboardInterrupt())
    assert not utils.LOG.errors


def test_copy_log_file_onto_itself(tmp_path):
    """Running from inside upload_N puts the live log file where its copy would go."""
    log_file = tmp_path / "upload_1" / "aligner.log"
    log_file.parent.mkdir()
    log_file.write_text("x")
    (tmp_path / "upload-current").symlink_to("upload_1")

    utils.copy_log_file(log_file, tmp_path / "upload-current" / "aligner.log")
    utils.copy_log_file(log_file, tmp_path / "copy.log")

    assert (tmp_path / "copy.log").read_text() == "x"
