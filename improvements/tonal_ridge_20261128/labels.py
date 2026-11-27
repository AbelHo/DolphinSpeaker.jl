"""Read Raven file offsets and preserve every row's review disposition."""
from collections import Counter, defaultdict
from dataclasses import dataclass, asdict
import csv
import re
from pathlib import PureWindowsPath

import soundfile as sf

from batch import ROOT, inventory

TABLES = {
    "D1_080426": "20260408_090547.Table.1.selections.txt",
    "D1_120426": "20260412_084505.Table.1.selections.txt",
    "D1_180626": "20260618_080058.Table.1.selections.txt",
}
POLICY_VERSION = 1
TARGETS = {"chirp", "trill", "whistle", "mixed"}


@dataclass(frozen=True)
class Label:
    file: str
    selection: str
    start: float
    end: float
    low: float
    high: float
    kind: str
    faint: bool
    note: str


def classify(note):
    name = note.lower().strip()
    for typo, correct in (("whsitle", "whistle"), ("whislte", "whistle"), ("whitsle", "whistle"),
                          ("chrip", "chirp"), ("chgirp", "chirp"), ("harmonc", "harmonic")):
        name = name.replace(typo, correct)
    faint = bool(re.search(r"faint|weak", name))
    species = [kind for kind in ("chirp", "trill", "whistle") if kind in name]
    # 'Trill bruh 4 in a row?' questions the count rather than the identification.
    uncertain = bool(re.search(r"possible|maybe|uncertain|not sure|check with|\?", name))
    if name == "trill bruh 4 in a row?":
        uncertain = False
    if species and uncertain:
        return "ambiguous", faint
    if species:
        mixed = "whistle" in species and bool(re.search(r"pulse|click|chirp|trill", name))
        return ("mixed" if mixed else species[0]), faint
    if re.match(r"^boats?\b|^vessel\b", name):
        return "boat", faint
    if re.match(r"^(isolated |burst )?(pulse|click)", name) and not uncertain:
        return "pulse", faint
    if "harmonic" in name and not uncertain:
        return "harmonic", faint
    if re.match(r"^check\s*point|^complete|^start|^end", name):
        return "checkpoint", faint
    return "ambiguous", faint


def load(folder):
    directory = ROOT / folder
    files = inventory(directory)
    headers = {}
    for path in files:
        info = sf.info(path)
        headers[path.name] = dict(seconds=info.frames / info.samplerate, frames=info.frames,
                                  sample_rate=info.samplerate, channels=info.channels,
                                  bytes=path.stat().st_size, format=info.format)
    table = directory / TABLES[folder]
    with table.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    issues = []
    file_rows = Counter()
    implied_origins = defaultdict(list)
    candidates = defaultdict(list)
    disposition = defaultdict(list)
    identity = {}
    for row in rows:
        selection = row["Selection"]
        note = row["Notes"].strip()
        file = PureWindowsPath(row["Begin File"]).name
        kind, faint = classify(note)
        record = dict(selection=selection, file=file, note=note, policy=kind, faint=faint)
        if file not in headers:
            issues.append({**record, "issue": "Begin File missing from top-level audio inventory"})
            continue
        try:
            start = float(row["File Offset (s)"])
            origin = float(row["Begin Time (s)"]) - start
            duration = float(row["End Time (s)"]) - float(row["Begin Time (s)"])
            low, high = float(row["Low Freq (Hz)"]), float(row["High Freq (Hz)"])
        except (ValueError, KeyError) as error:
            issues.append({**record, "issue": f"invalid Raven coordinates: {error}"})
            continue
        file_rows[file] += 1
        implied_origins[file].append(origin)
        stop = start + duration
        if start < -0.001 or start >= headers[file]["seconds"] + 0.001 or duration <= 0:
            issues.append({**record, "issue": "out-of-bounds offset or duration", "start": start, "end": stop})
            continue
        start = max(start, 0)
        eof = headers[file]["seconds"]
        segments = [(file, start, min(eof, stop))]
        if stop > eof + 0.001:
            # Use only a successor whose measured Raven origin confirms adjacency.
            remaining = stop - eof
            source = file
            this_origin = origin
            continuations = []
            while remaining > 0.001:
                next_origin = this_origin + headers[source]["seconds"]
                matches = []
                for other in rows:
                    target = PureWindowsPath(other["Begin File"]).name
                    if not target or target == source or target not in headers:
                        continue
                    try:
                        candidate = float(other["Begin Time (s)"]) - float(other["File Offset (s)"])
                    except (ValueError, KeyError):
                        continue
                    if abs(candidate - next_origin) <= 0.002 and target not in matches:
                        matches.append(target)
                if len(matches) != 1:
                    issues.append({**record, "issue": "unresolved cross-file continuation", "remaining_s": remaining})
                    break
                source = matches[0]
                length = min(remaining, headers[source]["seconds"])
                segments.append((source, 0.0, length))
                continuations.append(source)
                this_origin = next_origin
                remaining -= length
            issues.append({**record, "issue": "cross-file row", "continuations": continuations, "start": start, "end": stop})
        for segment_file, a, b in segments:
            if b <= a:
                continue
            key = (segment_file, round(a, 4), round(b, 4), round(low, 1), round(high, 1))
            previous = identity.get(key)
            if previous is not None:
                issues.append({**record, "issue": "duplicate bounds", "other_selection": previous.selection})
                if kind not in TARGETS or previous.kind in TARGETS:
                    continue
                disposition[segment_file].remove(previous)
            label = Label(segment_file, selection, a, b, low, high, kind, faint, note)
            identity[key] = label
            disposition[segment_file].append(label)
            if kind in TARGETS:
                candidates[segment_file].append(label)
    for file, origins in implied_origins.items():
        if max(origins) - min(origins) > 0.002:
            issues.append(dict(file=file, issue="inconsistent Raven origin", first=min(origins), last=max(origins)))
    harmonics = []
    for file, values in disposition.items():
        for harmonic in values:
            if harmonic.kind != "harmonic":
                continue
            associated = []
            for call in candidates[file]:
                overlap = max(0, min(call.end, harmonic.end) - max(call.start, harmonic.start))
                if overlap >= 0.5 * min(call.end - call.start, harmonic.end - harmonic.start) and call.low < harmonic.low:
                    associated.append(call.selection)
            harmonics.append({**asdict(harmonic), "associated_source_rows": associated})
    coverage = dict(folder=folder, policy_version=POLICY_VERSION, table=str(table), files=headers,
                    files_without_rows=[file for file in headers if file_rows[file] == 0],
                    inventory_counts=dict(Counter(path.suffix.lower() for path in files)),
                    total_hours=sum(value["seconds"] for value in headers.values()) / 3600,
                    raven_rows=len(rows), raven_rows_by_file=file_rows,
                    notes=dict(Counter(row["Notes"].strip() for row in rows)),
                    issues=issues, harmonics=harmonics)
    return headers, disposition, coverage
