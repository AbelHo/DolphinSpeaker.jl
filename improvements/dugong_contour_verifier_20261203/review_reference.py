"""Apply source-group-owned review subtype corrections to a copy of the reference."""
from collections import defaultdict
from dataclasses import replace
import json

from common import CONFIG, GROUPS, HERE, KINDS, TABLES, allowed, digest


def adjudicated_records(records, overlay, groups):
    if overlay is None:
        return records
    document = json.loads(overlay.read_text())
    adjustments = defaultdict(dict)
    for item in document["items"]:
        group = item["group"]
        ancestry = item["acquisition_groups"]
        if group not in groups or not set(ancestry) <= set(groups):
            continue
        allowed(ancestry, groups, set(GROUPS) - set(groups))
        key = item["recording"]
        record = records[key]
        if int(record.path.name[6:8]) not in CONFIG["groups"][group] or group not in ancestry:
            raise ValueError(f"Review group does not match {key}")
        for mark in item["annotations"]:
            original = mark.get("supersedes")
            if original is None:
                continue
            selection = original["selection"]
            if (selection in adjustments[key] or original["table"] != TABLES[record.path.parent.name]
                    or len(mark["classes"]) != 1 or mark["classes"][0] not in KINDS):
                raise ValueError(f"Invalid or duplicate subtype correction in {key}, selection {selection}")
            adjustments[key][selection] = original["label"], mark["classes"][0]
    if not adjustments:
        return records
    if document.get("reference_code_sha256") != digest(HERE/"review_reference.py"):
        raise ValueError("Subtype correction code differs from the frozen review overlay")
    copied = records.copy()
    for key, expected in adjustments.items():
        record = records[key]
        labels = []
        received = set()
        for label in record.labels:
            if label.selection in expected:
                original, corrected = expected[label.selection]
                if label.kind != original or label.selection in received:
                    raise ValueError(f"Original subtype differs in {key}, selection {label.selection}")
                received.add(label.selection)
                label = replace(label, kind=corrected)
            labels.append(label)
        if received != expected.keys():
            raise ValueError(f"Missing original selection in {key}: {expected.keys()-received}")
        copied[key] = replace(record, labels=labels)
    return copied
