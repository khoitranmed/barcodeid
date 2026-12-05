"""Regenerate the golden file for the CURRENT engine and decision rule.

Run this only when a call is intentionally meant to change, and review the diff
by hand -- the file exists to make unintended changes loud.

    python tests/make_golden.py                        # -> golden_calls.json (hybrid, all CASES)
    ITS_DECISION_RULE=rc6 python tests/make_golden.py  # -> golden_calls_rc6.json (RC6_CASES only)

The rc6 file is the pre-rc9 golden kept byte-identical (T1, v1.0-rc9): it covers
exactly RC6_CASES with the original eight fields, so regenerating it under an
unchanged rc6 path must reproduce the file byte for byte (test_golden_rc6.py).
"""
from __future__ import annotations

import json
from pathlib import Path

from golden_cases import (
    CASES, GOLDEN_FIELDS_HYBRID, GOLDEN_FIELDS_RC6, RC6_CASES, build_case_queries,
    golden_record, load_db,
)
from barcodeid.config import DECISION_RULE_RC6, decision_rule

HERE = Path(__file__).resolve().parent

#: (output file, cases, pinned fields) per decision rule.
GOLDEN_BY_RULE = {
    DECISION_RULE_RC6: ("golden_calls_rc6.json", RC6_CASES, GOLDEN_FIELDS_RC6),
}
GOLDEN_DEFAULT = ("golden_calls.json", CASES, GOLDEN_FIELDS_HYBRID)


def main() -> None:
    rule = decision_rule()
    out_name, cases, fields = GOLDEN_BY_RULE.get(rule, GOLDEN_DEFAULT)
    ki, ref_db, meta, thr, rows = load_db()
    import barcodeid_engine as E

    golden = {}
    for case in cases:
        qid, qseq = build_case_queries(ref_db, case)
        out = E.run_query(qid, qseq, ki, ref_db, meta, thr, rows,
                          top_k=case["top_k"], reps=3)
        golden[case["name"]] = golden_record(out, fields)
    (HERE / out_name).write_text(
        json.dumps(golden, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {len(golden)} golden calls ({rule}) -> {out_name}")


if __name__ == "__main__":
    main()
