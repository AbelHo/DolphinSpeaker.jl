"""All April files, two pretrained ears, four views, matched sign-scrambled recordings."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import os
import time

import numpy as np
import soundfile as sf
import torch

from lab import (
    CACHE,
    OUT,
    SR,
    POOLS,
    VIEWS,
    CONDITIONS,
    OLD,
    arrays,
    audio_root,
    inventory,
    read,
    save,
    sha,
    source_id,
)
from runlog import incident

SOURCE = ("lab.py", "ridge.py", "links.py", "scan.py", "SCAN.md")
JOBS = OUT / "scan"
STATUS = CACHE / "logs" / "scan.json"


def stamp():
    return datetime.now(timezone.utc).isoformat()


def seed(name):
    return int.from_bytes(hashlib.sha256(("control-261226-" + name).encode()).digest()[:4], "little")


def read_audio(root, key, meta):
    try:
        path = root / key
        assert path.stat().st_size == meta["bytes"]
        with sf.SoundFile(path) as f:
            assert f.samplerate == SR and f.channels == 1 and len(f) == meta["frames"]
            x = f.read(dtype="float32")
        assert x.shape == (meta["frames"],) and np.isfinite(x).all()
        return x, hashlib.sha256(memoryview(x)).hexdigest()
    except BaseException as exc:
        incident("FLAC reader " + key, exc)
        raise


def execute(args):
    import ridge
    from links import pack, link

    inv = inventory()
    files = sorted(k for k, v in inv.items() if v["frames"])
    assert len(inv) == 150 and len(files) == 149
    source = dict(
        code=source_id(SOURCE),
        manifest=sha(OLD / "manifest.json"),
        network=read(OLD / "manifest.json")["pool_ear"],
        torch=str(torch.__version__),
        cuda=torch.version.cuda,
        device=torch.cuda.get_device_name(0),
        batch_base=ridge.BATCH_BASE,
        core=ridge.CORE,
        side=ridge.SIDE,
        specs={k: list(v) for k, v in ridge.SPECS.items()},
    )
    signature = hashlib.sha256(
        str(sorted(source["code"].items())).encode() + source["manifest"].encode()
    ).hexdigest()
    cfg = OUT / "scan_spec.json"
    if cfg.exists():
        if read(cfg) != source:
            raise RuntimeError(
                "Scan source or device changed. Keep the existing scan and check provenance first."
            )
    else:
        save(cfg, source)
    ready = []
    waiting = []
    for i, key in enumerate(files):
        stem = JOBS / f"{i:03}"
        meta = stem.with_suffix(".json")
        if meta.exists():
            log = read(meta)
            assert (
                log["signature"] == signature
                and log["key"] == key
                and sha(stem.with_suffix(".npz")) == log["digest"]
            )
            ready.append(log)
        else:
            waiting.append((i, key))
    if args.limit:
        waiting = waiting[: args.limit]
    state = dict(pid=os.getpid(), started=stamp(), done=len(ready), total=len(files), status="running")
    save(STATUS, state)
    print("Scan started", stamp(), len(ready), "reused", len(waiting), "to process", flush=True)
    if waiting:
        root = audio_root()
        nets = ridge.networks()
        grids = {k: ridge.Grid(k) for k in VIEWS}
        with ThreadPoolExecutor(max_workers=1, thread_name_prefix="april-reader") as reader:
            future = reader.submit(read_audio, root, waiting[0][1], inv[waiting[0][1]])
            for it, (i, key) in enumerate(waiting):
                state.update(recording=key, at=stamp())
                save(STATUS, state)
                started = time.monotonic()
                x, pcm = future.result()
                if it + 1 < len(waiting):
                    nxt = waiting[it + 1][1]
                    future = reader.submit(read_audio, root, nxt, inv[nxt])
                else:
                    future = None
                item = dict(
                    key=key,
                    position=i,
                    signature=signature,
                    frames=len(x),
                    pcm=pcm,
                    seed=seed(key),
                    measures={},
                )
                data = {}
                for condition in CONDITIONS:
                    state.update(condition=condition, at=stamp())
                    save(STATUS, state)
                    torch.cuda.reset_peak_memory_stats()
                    start = time.monotonic()
                    w, g = ridge.waveform(x, None if condition == "real" else seed(key))
                    torch.cuda.synchronize()
                    item[condition + "_prep"] = time.monotonic() - start
                    for view, grid in grids.items():
                        start = time.monotonic()
                        rows, _ = grid.listen(w, g, nets)
                        elapsed = time.monotonic() - start
                        shape = grid.frames(len(w))
                        cells = (
                            ((len(w) // 256 + ridge.CORE) // ridge.CORE)
                            * grid.scale
                            * ridge.SPAN
                            * grid.bins
                        )
                        note = dict(seconds=elapsed, posterior_frames=shape, cnn_cells_per_ear=cells)
                        item["measures"][condition + "_" + view] = note
                        for p in POOLS:
                            events = link(rows[p], shape, grid.keep)
                            packed = pack(events)
                            assert all(np.isfinite(v).all() for v in packed.values())
                            assert not len(packed["frame"]) or packed[
                                "frame"
                            ].max() * grid.hop + grid.shift <= len(w)
                            data.update({f"{condition}_{view}_{p}__{k}": v for k, v in packed.items()})
                            note[p] = dict(
                                retained=len(rows[p]), events=len(events), observations=len(packed["frame"])
                            )
                        note["total_seconds"] = time.monotonic() - start
                    item[condition + "_gpu_bytes"] = torch.cuda.max_memory_allocated()
                    del w, g
                del x
                stem = JOBS / f"{i:03}"
                arrays(stem.with_suffix(".npz"), **data)
                item.update(digest=sha(stem.with_suffix(".npz")), wall=time.monotonic() - started)
                save(stem.with_suffix(".json"), item)
                ready.append(item)
                state.update(done=len(ready), at=stamp(), last_seconds=item["wall"])
                save(STATUS, state)
                print(
                    f"{len(ready)}/{len(files)} {key} {item['wall']:.1f}s peak {max(item['real_gpu_bytes'], item['null_gpu_bytes']) / 1e9:.2f}GB",
                    [item["measures"]["real_" + v][POOLS[0]]["events"] for v in VIEWS],
                    flush=True,
                )
    state.update(status="complete" if len(ready) == len(files) else "limited", at=stamp())
    save(STATUS, state)
    if len(ready) == len(files):
        save(
            OUT / "scan_index.json",
            dict(
                signature=signature,
                files=[q["key"] for q in sorted(ready, key=lambda r: r["position"])],
                hashes={q["key"]: q["digest"] for q in ready},
                spec=sha(cfg),
                empty=sorted(set(inv) - set(files)),
            ),
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int)
    try:
        execute(ap.parse_args())
    except BaseException as exc:
        stage = "scan"
        if STATUS.exists():
            stage += " " + STATUS.read_text().strip()
        incident(stage, exc)
        raise
