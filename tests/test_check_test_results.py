"""Tests for the CI guard .github/scripts/check_test_results.py."""

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[1]
    / ".github"
    / "scripts"
    / "check_test_results.py"
)


def _load_checker():
    spec = importlib.util.spec_from_file_location("check_test_results", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


checker = _load_checker()

PYTEST_REPORT = (
    '<?xml version="1.0" encoding="utf-8"?>'
    '<testsuites name="pytest tests">'
    '<testsuite name="pytest" errors="{errors}" failures="{failures}" '
    'skipped="1" tests="{tests}" time="1.0"/>'
    "</testsuites>"
)


def _write(tmp_path, text, name="test-results.xml"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


class TestCheckTestResults:
    def test_passing_report_returns_zero(self, tmp_path, capsys):
        path = _write(
            tmp_path, PYTEST_REPORT.format(tests=5, failures=0, errors=0)
        )
        assert checker.main([path]) == 0
        assert "all 5 tests passed" in capsys.readouterr().out

    @pytest.mark.parametrize(
        "failures, errors", [(3, 0), (0, 2), (1, 1)], ids=str
    )
    def test_failures_or_errors_return_one(
        self, tmp_path, capsys, failures, errors
    ):
        path = _write(
            tmp_path,
            PYTEST_REPORT.format(tests=9, failures=failures, errors=errors),
        )
        assert checker.main([path]) == 1
        err = capsys.readouterr().err
        assert f"{failures} failed and {errors} errors out of 9 tests" in err

    def test_failures_summed_over_several_suites(self, tmp_path):
        path = _write(
            tmp_path,
            "<testsuites>"
            '<testsuite tests="2" failures="0" errors="0"/>'
            '<testsuite tests="4" failures="1" errors="0"/>'
            "</testsuites>",
        )
        assert checker.count_problems(path) == (6, 1, 0)

    def test_single_testsuite_root(self, tmp_path):
        path = _write(
            tmp_path, '<testsuite tests="3" failures="0" errors="0"/>'
        )
        assert checker.count_problems(path) == (3, 0, 0)

    @pytest.mark.parametrize(
        "text",
        [None, "<testsuites", "<testsuites/>"],
        ids=["missing", "malformed", "no-suite"],
    )
    def test_unreadable_report_returns_one(self, tmp_path, capsys, text):
        path = (
            str(tmp_path / "absent.xml")
            if text is None
            else _write(tmp_path, text)
        )
        assert checker.main([path]) == 1
        assert "Cannot read test results" in capsys.readouterr().err

    def test_wrong_arguments_show_usage(self, capsys):
        assert checker.main([]) == 2
        assert "Usage:" in capsys.readouterr().err

    def test_command_line_exit_code(self, tmp_path):
        """The script's process exit code is what make and CI rely on."""
        path = _write(
            tmp_path, PYTEST_REPORT.format(tests=2, failures=1, errors=0)
        )
        result = subprocess.run(
            [sys.executable, str(SCRIPT), path], capture_output=True, text=True
        )
        assert result.returncode == 1
