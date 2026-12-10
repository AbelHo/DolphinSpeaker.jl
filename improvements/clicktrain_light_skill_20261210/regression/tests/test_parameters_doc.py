"""Every SCHEMA key of scripts/params.py must be documented in references/parameters.md under its section heading.

parameters.md layout: one heading per section, written `## [section]` (any heading level, the section name in square
brackets), followed by a table whose first column is the key in backticks (`click_interval_ms`). Only headings and
first table cells are parsed; free text is ignored.
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SKILL = os.path.normpath(os.path.join(HERE, "..", "..", "clicktrain-annotation"))
sys.path.insert(0, os.path.join(SKILL, "scripts"))
import params  # noqa: E402

DOC = os.path.join(SKILL, "references", "parameters.md")


def documented_keys(path):
    """{section: set(keys)} from the `## [section]` headings and the backticked first column of their tables."""
    out, sec = {}, None
    with open(path, encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s.startswith("#"):
                title = s.lstrip("#").strip()
                sec = title[1:title.index("]")] if title.startswith("[") and "]" in title else None
                if sec is not None:
                    out.setdefault(sec, set())
                continue
            if sec is None or not s.startswith("|"):
                continue
            first = s.strip("|").split("|")[0].strip()
            if len(first) > 2 and first.startswith("`") and first.endswith("`"):
                out[sec].add(first[1:-1])
    return out


def test_every_schema_key_is_documented():
    assert os.path.isfile(DOC), f"missing {DOC}"
    doc = documented_keys(DOC)
    missing = [f"{sec}.{k}" for sec, keys in params.SCHEMA.items() for k in keys if k not in doc.get(sec, set())]
    assert not missing, "parameters.md lacks these keys (under their [section] heading): " + ", ".join(missing)


def test_no_unknown_keys_documented():
    doc = documented_keys(DOC) if os.path.isfile(DOC) else {}
    extra = [f"{sec}.{k}" for sec, keys in doc.items() for k in keys
             if sec not in params.SCHEMA or k not in params.SCHEMA[sec]]
    assert not extra, "parameters.md documents keys that SCHEMA does not have: " + ", ".join(extra)
