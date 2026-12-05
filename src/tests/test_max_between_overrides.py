"""OPT-5.1a: per-genus override of --max-between via the
ITS_MAX_BETWEEN_OVERRIDES env var, parsed by `_parse_max_between_overrides`.
Does not change the global default (still 200); a genus not named keeps
using --max-between as before (OPT-5, 2026-08-29).
"""
from __future__ import annotations

import warnings


def test_empty_env_yields_empty_overrides(engine) -> None:
    assert engine._parse_max_between_overrides("") == {}
    assert engine._parse_max_between_overrides(None) == {}


def test_parses_multiple_genus_value_pairs(engine) -> None:
    got = engine._parse_max_between_overrides("Aspergillus=1000,Exophiala=1000,Curvularia=1000")
    assert got == {"Aspergillus": 1000, "Exophiala": 1000, "Curvularia": 1000}


def test_tolerates_whitespace_around_entries(engine) -> None:
    got = engine._parse_max_between_overrides(" Aspergillus = 1000 , Curvularia=500 ")
    assert got == {"Aspergillus": 1000, "Curvularia": 500}


def test_malformed_entry_is_skipped_with_warning_not_raised(engine) -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        got = engine._parse_max_between_overrides("Aspergillus=1000,GarbageNoEquals,Curvularia=500")
    assert got == {"Aspergillus": 1000, "Curvularia": 500}
    assert any("malformed" in str(w.message) for w in caught)


def test_non_integer_value_is_skipped_with_warning_not_raised(engine) -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        got = engine._parse_max_between_overrides("Aspergillus=abc,Curvularia=500")
    assert got == {"Curvularia": 500}
    assert any("non-integer" in str(w.message) for w in caught)


def test_trailing_comma_and_blank_segments_are_ignored(engine) -> None:
    got = engine._parse_max_between_overrides("Aspergillus=1000,,Curvularia=500,")
    assert got == {"Aspergillus": 1000, "Curvularia": 500}
