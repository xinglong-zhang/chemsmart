"""Quality policy controls acceptance without bypassing hard constraints."""

import numpy as np
import pytest

from chemsmart.jobs.iterate.jlgo import JointLagrangeConfig
from tests.helpers import candidate, controlled_search


@pytest.mark.parametrize("mode,success", [("strict", False), ("warn", True)])
def test_quality_reject_search_exhausted(monkeypatch, mode, success):
    optimizer, calls = controlled_search(
        monkeypatch,
        mode,
        [[candidate(1)], [candidate(2)]],
        repairs=[candidate(3), candidate(4)],
    )
    result = optimizer.optimize()
    assert result.success is success
    assert not result.quality_ok
    assert result.stats.build.adaptive_levels == 2
    assert calls == [False, True, False, True]
    if success:
        # The best candidate came from repair, not an ordinary start.
        assert result.final.positions[0, 0] == 4
        assert result.stats.accepted_successes == 1
        assert "quality warning" in result.message
    else:
        assert result.final is None


def test_warn_prefers_later_passing_candidate(monkeypatch):
    optimizer, calls = controlled_search(
        monkeypatch, "warn", [[candidate(90)], [candidate(2)]], passing=(2,)
    )
    result = optimizer.optimize()
    assert result.success and result.quality_ok
    assert result.final.positions[0, 0] == 2
    assert calls == [False, True, False]


def test_off_does_not_repair_or_reject_quality(monkeypatch):
    optimizer, calls = controlled_search(
        monkeypatch, "off", [[candidate(1)], [candidate(2)]]
    )
    result = optimizer.optimize()
    assert result.success and not result.quality_ok
    assert result.final.positions[0, 0] == 1
    assert calls == [False]
    assert not result.stats.quality_repair_triggered


@pytest.mark.parametrize("mode", ["warn", "off"])
@pytest.mark.parametrize(
    "invalid",
    [
        {"equality_error": 0.1},
        {"inequality_slack": -0.1},
        {"equality_error": float("nan")},
        {"x": np.array([float("nan")])},
        {"objective": float("inf")},
        {"raw_ok": False},
    ],
)
def test_relaxed_modes_still_reject_invalid_candidates(
    monkeypatch, mode, invalid
):
    optimizer, calls = controlled_search(
        monkeypatch, mode, [[candidate(1, **invalid)]]
    )
    result = optimizer.optimize()
    assert not result.success
    assert result.final is None
    assert calls == [False]


@pytest.mark.parametrize("mode", ["strict", "warn", "off"])
def test_no_starts_remains_failure(monkeypatch, mode):
    optimizer, calls = controlled_search(monkeypatch, mode, [[]])
    assert not optimizer.optimize().success
    assert calls == []


def test_strict_gate_is_independent_of_early_stop(monkeypatch):
    optimizer, _ = controlled_search(
        monkeypatch,
        "strict",
        [[candidate(1)]],
        use_early_stop=False,
        use_quality_early_stop=False,
    )
    assert not optimizer.optimize().success


def test_off_respects_disabled_early_stop(monkeypatch):
    optimizer, calls = controlled_search(
        monkeypatch,
        "off",
        [[candidate(1), candidate(2)]],
        passing=(1,),
        use_early_stop=False,
    )
    result = optimizer.optimize()
    assert result.final.positions[0, 0] == 2
    assert calls == [False, False]


def test_invalid_core_quality_mode():
    with pytest.raises(ValueError, match="quality_mode"):
        JointLagrangeConfig(quality_mode="invalid").validate()
