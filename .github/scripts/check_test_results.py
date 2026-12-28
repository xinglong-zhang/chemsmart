"""Fail when a pytest JUnit XML report records failed or broken tests.

``make test`` runs this after pytest, so a failing test suite fails the
build even if the pytest process itself exits with code 0. That happened
when a library ended the process with code 0 (``pymol.finish_launching``),
and GitHub Actions reported a suite with 65 failures as passing.

Usage: python .github/scripts/check_test_results.py test-results.xml
"""

import sys
import xml.etree.ElementTree as ET


def count_problems(path):
    """Return ``(tests, failures, errors)`` summed over all test suites."""
    root = ET.parse(path).getroot()
    suites = [root] if root.tag == "testsuite" else root.iter("testsuite")
    totals = [0, 0, 0]
    found = False
    for suite in suites:
        found = True
        for i, key in enumerate(("tests", "failures", "errors")):
            totals[i] += int(suite.get(key, 0))
    if not found:
        raise ValueError(f"No <testsuite> element in {path}")
    return tuple(totals)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    path = argv[0]
    try:
        tests, failures, errors = count_problems(path)
    except (OSError, ET.ParseError, ValueError) as e:
        print(f"Cannot read test results from {path}: {e}", file=sys.stderr)
        return 1
    if failures or errors:
        print(
            f"Test report {path}: {failures} failed and {errors} errors "
            f"out of {tests} tests.",
            file=sys.stderr,
        )
        return 1
    print(f"Test report {path}: all {tests} tests passed or were skipped.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
