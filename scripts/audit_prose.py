#!/usr/bin/env python3
"""W9: bound-table rows whose comment contradicts their asterisk.

Advisory, and deliberately *not* part of the merge gate.

``check_pages.py`` earns its authority by being structural: every check it
makes reads a table, a marker or a link, so when it prints no warnings that
means something. This check reads English. It looks for a row that carries no
asterisk while its own comment still says the result is unverified or has not
been replayed -- a real defect, and the only way to catch it is to recognise
the phrasing, which means a regex that needs a new alternative every time a
contributor words a comment differently. Inside the gate that is an arms race
against English, and each new alternative erodes what a clean gate run means.

So it lives here instead, and a pass runs it beside the rounding audit. Being
advisory does not make it optional -- it makes it fallible, which is the
honest description.

What this must never become: evidence. Prose saying a result was replayed is
not a replay, and no asterisk is ever cleared on the strength of a sentence on
the page. Clearing one takes a second party (CONTRIBUTING, the asterisk rule).

Usage:  python3 scripts/audit_prose.py [repo_root]
Exit status is 1 if any row is flagged. Pure Python 3 standard library.
"""
import io
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bounds import has_any_star, bound_table_sections  # noqa: E402


UNVERIFIED_PROSE = re.compile(
    r"\bnot\s+(?:yet\s+)?independently\s+replayed\b"
    r"|\bpending\s+independent(?:\s+(?:third-party|second-party|community))?\s+(?:replay|review)\b"
    r"|\basterisked\s*:"
    r"|\b(?:asterisk|marker)\s+(?:is\s+retained\s+pending|kept\s+pending|pending\s+a\s+second\s+party|remains|(?:therefore\s+)?stays)\b"
    r"|(?:^|[.;:)\]]\s+)(unverified(?:\.|(?:\s+by\s+a\s+third\s+party\b)|(?=\s*\()))"
    r"|(\(unverified\))",
    re.I)


def unstarred_unverified_prose(page_text, rel):
    """W9: an unasterisked bound row whose comment still states it is unverified or not replayed."""
    out = []
    raw_rows, _ = bound_table_sections(page_text)
    for side in ("upper", "lower"):
        for ln, raw_cell, comments in raw_rows[side]:
            if has_any_star(raw_cell):
                continue
            m = UNVERIFIED_PROSE.search(comments)
            if m:
                phrase = next((g for g in m.groups() if g), m.group(0)).strip()
                out.append(("W9", f"{rel}:{ln}",
                            f"row is unasterisked, but its comment still says {phrase!r} "
                            f"(update the prose or restore the asterisk)"))
    return out


def main(root):
    const_dir = os.path.join(root, "constants")
    found = []
    for fname in sorted(os.listdir(const_dir)):
        if not fname.endswith(".md"):
            continue
        with io.open(os.path.join(const_dir, fname), encoding="utf-8") as fh:
            found += unstarred_unverified_prose(fh.read(), "constants/" + fname)
    for level, where, msg in found:
        print("%s  %s: %s" % (level, where, msg))
    print("\n%d row%s flagged" % (len(found), "" if len(found) == 1 else "s"))
    return 1 if found else 0


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..")))
