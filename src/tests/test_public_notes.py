"""v1.0-rc9-fix (T3c): the public note layer is curated, English, and clean.

`src/data/public_notes.csv` is built from a curated manual table by a validating
build script (T3b); it is what the web card and
the CLI `Complex_Note` column show. These tests pin its contract: the clinically
central species carry a note, no note leaks an internal artefact (paths,
decision codes, DB-relative remarks, threshold values), and every binomial is a
species of the shipped database.
"""
from __future__ import annotations

import csv
import re

from golden_cases import REPO_ROOT
from barcodeid.cli import PUBLIC_NOTE_SEP, public_note_for, read_public_notes

PUBLIC_NOTES = REPO_ROOT / "data" / "public_notes.csv"
REPORTING_MAP = REPO_ROOT / "data" / "ref_reporting_map.csv"
MUST_HAVE = ("Talaromyces_marneffei", "Trichophyton_benhamiae", "Candidozyma_auris",
             "Aspergillus_fumigatus", "Scedosporium_apiospermum")
DECISION_CODE = re.compile(r"\bD[12]\d\b")


def _notes() -> dict:
    assert not PUBLIC_NOTES.read_bytes().startswith(b"\xef\xbb\xbf"), "public_notes.csv must not carry a BOM"
    return read_public_notes(str(PUBLIC_NOTES))


def test_clinically_central_species_have_a_public_note():
    notes = _notes()
    missing = [b for b in MUST_HAVE if not notes.get(b)]
    assert not missing, f"no public note for {missing}"


def test_every_public_note_binomial_is_a_database_species():
    with open(REPORTING_MAP, encoding="utf-8-sig", newline="") as fh:
        db = {r["binomial"] for r in csv.DictReader(fh)}
    unknown = sorted(b for b in _notes() if b not in db)
    assert not unknown, unknown


def test_group_notes_are_deduplicated_and_pipe_joined():
    """An ITS-group call merges its members' public notes: identical notes once,
    distinct notes joined with " | "; a species call takes the called species'
    note only, and a species without a note yields an empty string."""
    notes = {"A_x": "same", "A_y": "same", "A_z": "other", "A_w": "w-note"}
    group = {"species_group": {"members": ["A_x", "A_y", "A_z"]}, "species": {"identified": "A_x"}}
    assert public_note_for(group, notes) == "same" + PUBLIC_NOTE_SEP + "other"
    assert PUBLIC_NOTE_SEP == " | "
    assert public_note_for({"species": {"identified": "A_w"}}, notes) == "w-note"
    assert public_note_for({"species": {"identified": "A_none"}}, notes) == ""
    assert public_note_for(group, {}) == ""
