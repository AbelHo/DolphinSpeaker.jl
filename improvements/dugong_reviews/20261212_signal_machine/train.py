"""Teach the ear on dreamed voices in unlabelled sea noise.

    python train.py ears/june.pt --noise D1_180626 --steps 12000

`--noise` names the deployments that lend background sound. No annotation table
is opened. Evaluate on a different deployment.
"""
import argparse
import datetime
import os
from pathlib import Path
import time
import traceback

import numpy as np
import torch
import torch.nn.functional as F

import data
import dream
import ear
from scan import log_error

SAMPLES = 768 * ear.HOP                                              # 4.1 s


def noise_bank(folders, hours, seed=0):
    """Whitened background as int16 (200 counts per noise unit) from evenly spread ten-minute pieces."""
    files = sorted(p for f in folders for p in (data.ROOT / f).glob("*.flac"))
    rng = np.random.default_rng(seed)
    n = int(hours * 6)
    pick = [files[i % len(files)] for i in rng.permutation(max(n, len(files)))[:n]]
    out = []
    import soundfile as sf
    for p in pick:
        frames = sf.info(p).frames
        if frames < 60 * data.SR:
            continue
        length = min(frames, 600 * data.SR)
        at = int(rng.integers(0, frames - length + 1))
        x = data.read(f"{p.parent.name}/{p.name}", at / data.SR, length / data.SR)
        w = ear.whitened(x) * 200
        out.append(w.clamp(-32000, 32000).round().to(torch.int16).cpu())
    return torch.cat(out)


def draw(bank, batch, g, gcpu):
    at = torch.randint(len(bank) - SAMPLES, (batch,), generator=gcpu)
    x = torch.stack([bank[a:a + SAMPLES] for a in at]).pin_memory().to(g.device, non_blocking=True).float() / 200
    gain = torch.exp(torch.randn(batch, 1, device=g.device, generator=g) * 0.15)
    return x * gain


def loss_of(out, truth):
    ridge, vague, slope, order = (t[..., :out.shape[-1]] for t in truth)
    logit = out[:, 0]
    use = (vague < 0.05) | (ridge > 0.3)
    bce = F.binary_cross_entropy_with_logits(logit, ridge, reduction="none")
    # Cells on voices are rare. The factor is removed again where log-odds are read.
    detect = (bce * use * (1 + 4 * ridge)).sum() / logit.shape[0] / 100
    on = ridge > 0.5
    if on.any():
        bend = (out[:, 1][on] - slope[on]).abs().mean()
        which = F.cross_entropy(out[:, 2:].permute(0, 2, 3, 1)[on], (order[on].long() - 1).clamp(0, 4))
    else:
        bend = which = out.sum() * 0
    return detect, bend, which


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--noise", nargs="+", default=["D1_180626"])
    ap.add_argument("--hours", type=float, default=10)
    ap.add_argument("--steps", type=int, default=12000)
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--lr", type=float, default=2e-3)
    ap.add_argument("--start", help="checkpoint to continue from")
    ap.add_argument("--library", help="contours heard on real audio (npz from wake.py)")
    ap.add_argument("--library-share", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    out = Path(args.out)
    if not out.is_absolute():
        out = data.HERE / "artifacts" / out
    out.parent.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(args.seed)
    g = torch.Generator("cuda").manual_seed(args.seed)
    gcpu = torch.Generator().manual_seed(args.seed)
    t0 = time.time()
    bank = noise_bank(args.noise, args.hours, args.seed)
    print(f"noise: {len(bank) / data.SR / 3600:.1f} h from {args.noise} in {time.time() - t0:.0f}s", flush=True)
    prior = dream.Prior()
    if args.library:
        lib = torch.as_tensor(np.load(data.HERE / "artifacts" / args.library)["contours"], dtype=torch.float32, device="cuda")
        prior = dream.Prior(library=lib, library_share=args.library_share)
        print(f"library: {len(lib)} contours", flush=True)
    front, net = ear.Front(), ear.Ear().cuda()
    net = net.to(memory_format=torch.channels_last)
    if args.start:
        net.load_state_dict(torch.load(data.HERE / "artifacts" / args.start, weights_only=True)["ema"])
    ema = {k: v.detach().clone() for k, v in net.state_dict().items()}
    opt = torch.optim.AdamW(net.parameters(), lr=args.lr, weight_decay=0.01, betas=(0.9, 0.99))
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, args.lr, total_steps=args.steps, pct_start=0.05)
    scaler = torch.amp.GradScaler("cuda")
    tally = np.zeros(3)
    for step in range(1, args.steps + 1):
        with torch.no_grad():
            x, truth = dream.make(draw(bank, args.batch, g, gcpu), prior, g)
            feats = front(x)[..., :768].to(memory_format=torch.channels_last)
        with torch.autocast("cuda", torch.float16):
            y = net(feats)
        detect, bend, which = loss_of(y.float(), truth)
        loss = detect + 0.2 * bend + 0.1 * which
        opt.zero_grad(set_to_none=True)
        scaler.scale(loss).backward()
        scaler.unscale_(opt)
        torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
        scaler.step(opt)
        scaler.update()
        sched.step()
        with torch.no_grad():
            d = min(0.999, step / (step + 20))
            for k, v in net.state_dict().items():
                if v.dtype.is_floating_point:
                    ema[k].lerp_(v, 1 - d)
                else:
                    ema[k].copy_(v)
        tally += [detect.item(), bend.item(), which.item()]
        if step % 200 == 0 or step == args.steps:
            print(f"step {step} detect {tally[0] / 200:.4f} slope {tally[1] / 200:.4f} order {tally[2] / 200:.4f} "
                  f"{(time.time() - t0) / 60:.1f} min", flush=True)
            tally[:] = 0
        if step % 2000 == 0 or step == args.steps:
            torch.save(dict(ema=ema, step=step, args=vars(args)), out)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        log_error("train.py")
        raise
