"""Sparse observed-window inference. Uses the same frozen grids, never reference marks."""

import argparse
import time
import numpy as np
from lab import OUT, POOLS, SR, read, save, load, sha, source_id, arrays
from tracks import FILES, INV, Tracks, file_path
from select_rows import windows
from runlog import incident
from scan import read_audio, audio_root

TARGET = OUT / "restricted"
VIEWS = ("short256", "short512")


def requests():
    targets = {}
    for p in POOLS:
        t = Tracks(p)
        base = load(OUT / p / "masks.npz", ["old__R28"])["old__R28"]
        targets[p] = windows(t, base, "old")
    return targets


def tiles(n, view, spans, core):
    total = ((n // 256 + core) // core) * view.scale
    available = np.arange(total)
    use = np.zeros(total, bool)
    duration = core * view.hop
    a = available * duration + view.shift
    for lo, hi in spans:
        use |= (a < hi + SR) & (a + duration > lo - SR)
    return total, np.flatnonzero(use)


def infer(x, g, view, net, spans):
    import torch
    from ridge import CORE, SIDE
    from links import link

    total, take = tiles(len(x), view, spans, CORE)
    n = view.frames(len(x))
    if not len(take):
        return [], dict(total=total, active=0, padded=0)
    wf, gf = view.sections(x), view.sections(g)
    batch = view.batch
    rem = total % batch
    groups = []
    for subset, b in [(take[take < total - rem], batch), (take[take >= total - rem], rem)]:
        for first in range(0, len(subset), max(1, b)):
            idx = subset[first : first + b]
            groups.append((idx, len(idx), b))
    gathered = []
    for idx, num, b in groups:
        ids = torch.as_tensor(np.pad(idx, (0, b - num), mode="edge"), device=x.device)
        signal = wf.index_select(0, ids)
        level = gf.index_select(0, ids).clamp_min(0.25)
        level = torch.where(signal == 0, torch.ones_like(level), level)
        feat = view.front(signal, level).contiguous(memory_format=torch.channels_last)
        with torch.autocast("cuda", torch.float16):
            logits = net(feat)
        result = (
            logits[:num, :, : view.keep, SIDE : SIDE + CORE].permute(0, 3, 2, 1).reshape(-1, view.keep, 7)
        )
        val = result[:, :, 0].float()
        ok = val - 1.6 > -3
        ok[:, 1:] &= val[:, 1:] >= val[:, :-1]
        ok[:, :-1] &= val[:, :-1] >= val[:, 1:]
        t, k = torch.where(ok)
        near = result[t, k].float()
        clock = ids[t // CORE] * CORE + t % CORE
        packed = torch.stack(
            [clock.float(), k.float(), near[:, 0], near[:, 1], 1.0 + near[:, 2:].argmax(1).float()], 1
        )
        gathered.append(packed[clock < n])
    cells = torch.cat(gathered).cpu().numpy()
    events = link(cells, n, view.keep)
    return events, dict(total=total, active=len(take), padded=sum(b for i, k, b in groups))


def main(stop):
    import torch
    from links import pack
    from ridge import networks, Grid, waveform

    request = requests()
    root = audio_root()
    banks = networks()
    grids = {v: Grid(v) for v in VIEWS}
    sources = source_id(
        ["local_scan.py", "LOCAL.md", "ridge.py", "links.py", "tracks.py", "lab.py", "select_rows.py"]
    )
    for i, file in enumerate(FILES[:stop]):
        base = TARGET / f"{i:03}"
        path = base.with_suffix(".npz")
        summary = base.with_suffix(".json")
        if summary.exists():
            r = read(summary)
            assert r["sources"] == sources and r["digest"] == sha(path)
            continue
        start = time.monotonic()
        x, digest = read_audio(root, file, INV[file])
        assert digest == read(file_path(i).with_suffix(".json"))["pcm"]
        with torch.inference_mode():
            if any(len(request[p][i]) for p in POOLS):
                w, g = waveform(x)
                torch.cuda.synchronize()
            else:
                w, g = x, None
            data = {}
            meta = {}
            for p in POOLS:
                for name, grid in grids.items():
                    key = p + "_" + name
                    s = time.monotonic()
                    events, counts = infer(w, g, grid, banks[p], request[p][i])
                    meta[key] = dict(**counts, lines=len(events), time=time.monotonic() - s)
                    data.update({key + "__" + k: v for k, v in pack(events).items()})
            del w, g, x
        arrays(path, **data)
        save(
            summary,
            dict(file=file, sources=sources, meta=meta, digest=sha(path), seconds=time.monotonic() - start),
        )
        if not i % 10 or i + 1 == stop:
            print(i + 1, file, round(time.monotonic() - start, 2), "seconds", flush=True)
    if stop == len(FILES):
        save(
            OUT / "local_scan.json",
            dict(sources=sources, files={f.name: sha(f) for f in sorted(TARGET.iterdir())}),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stop", type=int, default=len(FILES))
    try:
        main(parser.parse_args().stop)
    except BaseException as exc:
        incident("local inference with real tile gating", exc)
        raise
