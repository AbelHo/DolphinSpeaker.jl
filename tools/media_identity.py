#!/usr/bin/env python3
"""Camera and media identity for any video or audio file (T21, generic prepare). Read-only.

For each file: ffprobe container metadata (make, model, serial, resolution, fps, codec, rotation,
audio streams, creation time) and, when the file carries a GoPro GPMF stream, the GPMF identity
(CASN, EISA, ZFOV, VFOV, LINF) from tools/gpmf_lens_info.py. GPMF is used when present, never
required. Stabilisation is assumed OFF unless the metadata says otherwise.

The output follows docs/calibrate_rig_contract.md section 2.1 (`camera_identity`), plus `kind`
(video|audio|unreadable), the stream summary and, with --rig, the rig setting the file matches.

Usage:
  .venv/bin/python -I tools/media_identity.py identify [--rig rig.json] [--out OUT.json] FILE [FILE ...]
Prints one JSON document (a list of records) to stdout when --out is not given.
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

SCHEMA = "calibrate_rig/media_identity/1"

# Container tags that name the maker / model / serial, in priority order (lower-case keys).
MAKE_TAGS = ("com.apple.quicktime.make", "make", "manufacturer", "com.android.manufacturer", "encoder_make")
MODEL_TAGS = ("com.apple.quicktime.model", "model", "com.android.model", "device_model", "camera_model")
SERIAL_TAGS = ("com.apple.quicktime.serial", "serial", "serial_number", "camera_serial_number",
               "com.apple.quicktime.camera.identifier", "device_serial")
STAB_TAGS = ("stabilization", "stabilisation", "com.apple.quicktime.video-stabilization", "eis", "image_stabilization")
COVER_DISPOSITIONS = ("attached_pic", "timed_thumbnails")


def ffprobe(path, exe=None):
    exe = exe or os.environ.get("FFPROBE") or "ffprobe"
    cmd = [exe, "-v", "error", "-print_format", "json", "-show_format", "-show_streams", str(path)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError("ffprobe could not read this file: " + (res.stderr.strip()[:300] or "no output"))
    return json.loads(res.stdout or "{}")


def _rate(text):
    try:
        num, den = str(text or "0/1").split("/")
        return float(num) / float(den) if float(den) else None
    except ValueError:
        return None


def _tags(*dicts):
    out = {}
    for d in dicts:
        for k, v in ((d or {}).get("tags") or {}).items():
            out.setdefault(k.lower(), v)
    return out


def _pick(tags, keys):
    for k in keys:
        v = tags.get(k)
        if v not in (None, ""):
            return str(v).strip()
    return None


def _rotation(stream):
    tags = {k.lower(): v for k, v in (stream.get("tags") or {}).items()}
    if "rotate" in tags:
        try:
            return int(float(tags["rotate"])) % 360
        except ValueError:
            pass
    for sd in stream.get("side_data_list") or []:
        if "rotation" in sd:
            try:
                return int(round(-float(sd["rotation"]))) % 360   # display matrix: negative = clockwise
            except (TypeError, ValueError):
                pass
    return 0


def _is_real_video(s):
    if s.get("codec_type") != "video":
        return False
    disp = s.get("disposition") or {}
    if any(disp.get(k) for k in COVER_DISPOSITIONS):
        return False
    if s.get("codec_name") in ("mjpeg", "png", "bmp") and (_rate(s.get("avg_frame_rate")) or 0) <= 0:
        return False
    return True


def _gpmf(path):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import gpmf_lens_info as g   # noqa: E402  (sibling tool, stdlib only)
    rec = g.info_for(str(path))
    udta = rec.get("udta_gpmf") or {}

    def first(v):
        return v[0] if isinstance(v, list) and v else v

    return {"CASN": rec.get("CASN"), "CAME": rec.get("CAME"), "LINF": rec.get("LINF"),
            "EISA": first(udta.get("EISA")), "EISE": first(udta.get("EISE")),
            "ZFOV": rec.get("ZFOV"), "VFOV": rec.get("VFOV"), "FMWR": rec.get("FMWR"),
            "errors": rec.get("errors") or []}


def identify(path, exe=None, read_gpmf=True):
    """One identity record for `path` (never raises for an unreadable file)."""
    path = os.path.abspath(path)
    rec = {"schema": SCHEMA, "path": path, "filename": os.path.basename(path), "kind": "unreadable",
           "reason": None, "bytes": os.path.getsize(path) if os.path.isfile(path) else None}
    try:
        pr = ffprobe(path, exe)
    except FileNotFoundError:
        raise SystemExit("ffprobe (part of FFmpeg) is not installed or not on the PATH. Install FFmpeg, "
                         "or set FFPROBE to the full path of ffprobe.")
    except (RuntimeError, OSError, ValueError) as e:
        rec["reason"] = str(e)
        return rec
    streams = pr.get("streams") or []
    fmt = pr.get("format") or {}
    videos = [s for s in streams if _is_real_video(s)]
    audios = [s for s in streams if s.get("codec_type") == "audio"]
    gpmd = [s for s in streams if s.get("codec_tag_string") == "gpmd"
            or "gopro met" in str((s.get("tags") or {}).get("handler_name", "")).lower()]
    rec["kind"] = "video" if videos else ("audio" if audios else "unreadable")
    if rec["kind"] == "unreadable":
        rec["reason"] = "no video or audio stream"
    rec["format_name"] = fmt.get("format_name")
    rec["duration_s"] = float(fmt["duration"]) if fmt.get("duration") else None
    tags = _tags(fmt, *(videos[:1] + audios[:1]))
    rec["creation_time"] = tags.get("creation_time")
    rec["audio_streams"] = [{"index": s.get("index"), "codec": s.get("codec_name"),
                             "sample_rate_hz": int(s["sample_rate"]) if s.get("sample_rate") else None,
                             "channels": s.get("channels"), "sample_fmt": s.get("sample_fmt"),
                             "bits_per_raw_sample": int(s["bits_per_raw_sample"]) if str(s.get("bits_per_raw_sample", "")).isdigit() else None,
                             "duration_s": float(s["duration"]) if s.get("duration") else None,
                             "start_time_s": float(s.get("start_time") or 0.0)} for s in audios]
    container = None
    if videos:
        v = videos[0]
        container = {"make": _pick(tags, MAKE_TAGS), "model": _pick(tags, MODEL_TAGS),
                     "serial": _pick(tags, SERIAL_TAGS), "width": v.get("width"), "height": v.get("height"),
                     "fps": round(_rate(v.get("avg_frame_rate")) or _rate(v.get("r_frame_rate")) or 0.0, 4) or None,
                     "codec": v.get("codec_name"), "rotation_deg": _rotation(v),
                     "has_audio": bool(audios), "pix_fmt": v.get("pix_fmt"),
                     "nb_frames": int(v["nb_frames"]) if str(v.get("nb_frames", "")).isdigit() else None}
    gp = None
    if gpmd and read_gpmf:
        try:
            gp = _gpmf(path)
        except Exception as e:   # GPMF is optional: never fatal
            gp = {"errors": ["gpmf read failed: %s" % e]}
        if not gp.get("CASN") and not gp.get("EISA") and gp.get("ZFOV") is None:
            gp = None if not gp.get("errors") else {**gp, "usable": False}
    stab_tag = _pick(tags, STAB_TAGS)
    if gp and gp.get("EISA"):
        eis = "Off" if gp["EISA"] in ("N/A", "Off", "off") else gp["EISA"]
        stab = {"eis_mode": eis, "stabilised": eis != "Off", "source": "gpmf EISA"}
    elif stab_tag is not None:
        on = str(stab_tag).strip().lower() not in ("0", "off", "false", "none", "no")
        stab = {"eis_mode": str(stab_tag), "stabilised": on, "source": "container tag"}
    else:
        stab = {"eis_mode": "Off", "stabilised": False, "source": "assumed off (no stabilisation metadata)"}
    rec["stabilisation"] = stab
    serial = (gp or {}).get("CASN") or (container or {}).get("serial")
    source = "gpmf" if gp and gp.get("CASN") else ("container" if container and (container.get("serial")
                                                    or container.get("make") or container.get("model")) else "user")
    rec["camera_identity"] = None if not videos else {
        "source": source, "name": None,
        "gpmf": None if not gp else {k: gp.get(k) for k in ("CASN", "CAME", "LINF", "EISA", "ZFOV", "VFOV")},
        "container": container}
    rec["camera_key"] = None if not videos else (serial or "|".join(str(x or "") for x in
                                                ((container or {}).get("make"), (container or {}).get("model"))) or None)
    rec["setting_identity"] = None if not videos else {
        "eis_mode": stab["eis_mode"], "zfov_deg": (gp or {}).get("ZFOV"), "lens_mode": (gp or {}).get("VFOV"),
        "width": container["width"], "height": container["height"], "fps": container["fps"], "codec": container["codec"]}
    return rec


# ------------------------------------------------------------------ canonical camera key (T29/I06)

def _key_str(x):
    if x is None:
        return None
    s = str(x).strip()
    return s or None


def canonical_camera_key(identity, camera_name=None):
    """THE camera key (contract 2.1 section 2.1), the same as Julia's camera_key_2_1 with the identity's name set to the
    rig's camera name: GPMF CASN, else the container serial, else make|model|name ("||name" when only the name is known).
    `identity` is a camera_identity block (or a 2.0 block with CASN at the top); `camera_name` (rig.json camera.name)
    replaces the identity's name. None when nothing identifies the camera."""
    if not isinstance(identity, dict):
        return None
    if "CASN" in identity and "gpmf" not in identity:
        return _key_str(identity["CASN"])
    g = identity.get("gpmf")
    if isinstance(g, dict) and _key_str(g.get("CASN")):
        return _key_str(g["CASN"])
    c = identity.get("container")
    c = c if isinstance(c, dict) else {}
    if _key_str(c.get("serial")):
        return _key_str(c["serial"])
    parts = [_key_str(c.get("make")), _key_str(c.get("model")), _key_str(camera_name if camera_name is not None else identity.get("name"))]
    if all(p is None for p in parts):
        return None
    return "|".join(p or "" for p in parts)


# ------------------------------------------------------------------ rig matching (contract 1.1)

def _eis_equal(a, b):
    norm = lambda x: "Off" if str(x) in ("N/A", "Off", "off") else str(x)   # noqa: E731
    return norm(a) == norm(b)


def setting_matches(match, ident):
    """True when the recording identity satisfies one rig setting's `match` (contract 1.1 tolerances)."""
    for k, want in (match or {}).items():
        have = ident.get(k)
        if have is None:
            return False
        if k == "eis_mode":
            ok = _eis_equal(have, want)
        elif k == "zfov_deg":
            ok = abs(float(have) - float(want)) <= 0.01
        elif k == "fps":
            ok = abs(float(have) - float(want)) <= 0.005 * float(want)
        elif k in ("width", "height"):
            ok = int(have) == int(want)
        else:
            ok = str(have) == str(want)
        if not ok:
            return False
    return True


def camera_matches(match, rec):
    gp = (rec.get("camera_identity") or {}).get("gpmf") or {}
    co = (rec.get("camera_identity") or {}).get("container") or {}
    for k, want in (match or {}).items():
        have = gp.get("CASN") if k == "casn" else co.get(k)
        if have is None or str(have) != str(want):
            return False
    return True


def match_rig(rec, rig):
    """{camera_ok, setting_id, candidates, message} for one video record against a rig file."""
    cam = rig.get("camera") or {}
    out = {"camera_ok": camera_matches(cam.get("match"), rec), "setting_id": None, "candidates": []}
    ident = rec.get("setting_identity") or {}
    cands = [s["id"] for s in cam.get("settings") or [] if setting_matches(s.get("match"), ident)]
    out["candidates"] = cands
    if not out["camera_ok"]:
        out["message"] = ("This video does not come from the camera named in the rig settings (%s). "
                          "Check that you picked the right rig, or edit the camera's serial number there." % cam.get("name"))
    elif len(cands) == 1:
        out["setting_id"] = cands[0]
    elif not cands:
        out["message"] = ("This video's recording mode (%s) matches none of the rig's settings. "
                          "Pick the setting by hand, or add a new setting in the rig settings." % _describe(ident))
    else:
        out["message"] = ("This video matches several rig settings (%s). Pick the right one by hand." % ", ".join(cands))
    return out


def _describe(ident):
    parts = ["%sx%s" % (ident.get("width"), ident.get("height")), "%s fps" % ident.get("fps"), str(ident.get("codec"))]
    if ident.get("eis_mode") not in (None, "Off"):
        parts.append("stabilisation " + str(ident["eis_mode"]))
    if ident.get("zfov_deg") is not None:
        parts.append("ZFOV %s" % ident["zfov_deg"])
    return ", ".join(parts)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("identify")
    a.add_argument("files", nargs="+")
    a.add_argument("--rig")
    a.add_argument("--out")
    a.add_argument("--no-gpmf", action="store_true")
    args = ap.parse_args(argv)
    rig = json.load(open(args.rig)) if args.rig else None
    recs = []
    for f in args.files:
        r = identify(f, read_gpmf=not args.no_gpmf)
        if rig is not None and r["kind"] == "video":
            r["rig_match"] = match_rig(r, rig)
        recs.append(r)
    text = json.dumps(recs, indent=1, default=str)
    if args.out:
        tmp = args.out + ".tmp-%d" % os.getpid()
        with open(tmp, "w") as fh:
            fh.write(text)
        os.replace(tmp, args.out)
        print(json.dumps({"out": os.path.abspath(args.out), "files": len(recs)}))
    else:
        print(text)


if __name__ == "__main__":
    main()
