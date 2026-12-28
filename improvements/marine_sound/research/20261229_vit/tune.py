"""The small DINOv3 (S) and Bird-MAE (B) taught end to end with our sounds.    uv run tune.py    # some minutes on a graphics card. Writes artifacts/tuned_S.npy and tuned_B.npy

Four models of each, each without one group of April dates and one group of trips and places. June teaches nothing. Every model says of every crop: nothing, dugong call,
Irrawaddy dolphin or humpback dolphin. So that it does not learn the places by their background, the background of other places is mixed into most crops. They are also
moved a little in time and pitch.
"""
import time

import numpy as np
import torch
from torch import nn
from transformers import AutoModel

from bird import WIDE, Bird, sound
from pictures import ARTIFACTS, VITS, data, folds, numbers, on_line, picture, read, summary

KINDS = ("place", "call", "irrawaddy", "humpback")                   # classes, in this order
STEPS, BATCH, SHARES = 1000, 48, (0.4, 0.3, 0.15, 0.15)              # of each class in a batch
RATE, NEW, SLOWER, DECAY = 5e-5, 1e-3, 0.8, 0.05                     # learning rates of the ViT and of the last layer, how much slower each deeper layer learns, weight decay
TIME, PITCH, MIXED = 24, 8, 0.6                                      # points by which a batch is moved at most, share of the crops with a second background
SPEED = "slowed down"                                                 # of the sounds for Bird-MAE, see bird.py
power = lambda x: (x * 6 - 1).exp() - 0.05                           # from the value in a crop (0 to 1) to power above the noise, and back
value = lambda p: ((p.clamp_min(0) + 0.05).log() + 1) / 6


class Judge(nn.Module):
    def __init__(self, size):
        super().__init__()
        self.bird = size == "B"
        self.vit = Bird() if self.bird else AutoModel.from_pretrained(VITS[size][0], revision=VITS[size][1])
        self.depth, wide = (self.vit.layers, 3 * WIDE) if self.bird else (self.vit.config.num_hidden_layers, 3 * self.vit.config.hidden_size)
        self.even, self.last = nn.LayerNorm(wide), nn.Sequential(nn.Linear(wide + 2, 256), nn.GELU(), nn.Dropout(0.2), nn.Linear(256, len(KINDS)))

    def forward(self, crops, line, n):
        """crops: 0 to 1, line: from `on_line`, n: from `numbers`"""
        with torch.no_grad():
            x, w = sound(crops, line, SPEED) if self.bird else picture(crops, line)
        z = summary(self.vit(x)[-1], w, 1) if self.bird else read(self.vit, x, w)
        return self.last(torch.cat((self.even(z), 5 * n), 1))

    def rates(self):
        """The deeper a layer, the less it changes."""
        for name, p in self.vit.named_parameters():
            depth = next((int(s) for s in name.split(".") if s.isdigit()), self.depth - 1 if name.startswith("norm") else -1)
            yield dict(params=[p], lr=RATE * SLOWER ** (self.depth - 1 - depth))
        yield dict(params=[*self.even.parameters(), *self.last.parameters()], lr=NEW)


def teach(size, fold, rows, crops, kind, folds_of, t):
    torch.manual_seed(fold)
    rng, net = np.random.default_rng(fold), Judge(size).cuda().train()
    may = (folds_of >= 0) & (folds_of != fold)
    by, others = [np.flatnonzero(may & (kind == k)) for k in range(len(KINDS))], np.flatnonzero(may & (kind == -1))
    learn = torch.optim.AdamW(net.rates(), weight_decay=DECAY)
    plan = torch.optim.lr_scheduler.LambdaLR(learn, lambda s: min(1, (s + 1) / 100) * 0.5 * (1 + np.cos(np.pi * s / STEPS)))
    for step in range(STEPS):
        js = np.concatenate([rng.choice(by[k], round(BATCH * s)) for k, s in enumerate(SHARES)])
        some, move = [rows[j] for j in js], (int(rng.integers(-PITCH, PITCH + 1)), int(rng.integers(-TIME, TIME + 1)))
        x, line, n = crops[js].cuda().float() / 255, on_line(some, 1), torch.as_tensor(numbers(some, move[0]), device="cuda")
        x, line = torch.roll(x, move, (2, 3)), torch.roll(line, move, (2, 3))
        much = torch.as_tensor(rng.uniform(0.2, 1, len(js)) * (rng.random(len(js)) < MIXED), device="cuda", dtype=torch.float32).view(-1, 1, 1, 1)
        x = value((power(x) + much * power(crops[rng.choice(others, len(js))].cuda().float() / 255)) / (1 + much)).clamp(0, 1)
        with torch.autocast("cuda", torch.bfloat16):
            y = net(x, line, n)
        loss = nn.functional.cross_entropy(y.float(), torch.as_tensor(kind[js], device="cuda"), label_smoothing=0.05)
        learn.zero_grad(set_to_none=True)
        loss.backward()
        nn.utils.clip_grad_norm_(net.parameters(), 1.0)
        learn.step()
        plan.step()
        if step % 250 == 0:
            print(f"  {size}, model {fold + 1} of 4, step {step} of {STEPS}, loss {loss.item():.2f}, {time.time() - t:.0f} s", flush=True)
    return net.eval()


def main():
    (rows, crops), t = data(), time.time()
    crops, kind = torch.as_tensor(np.array(crops)), np.array([next((k for k, name in enumerate(KINDS) if name in r["roles"]), -1 if "background" in r["roles"] else -2) for r in rows])
    for size in "SB":
        out = np.zeros((4, len(rows), len(KINDS)), np.float32)
        for fold in range(4):
            net = teach(size, fold, rows, crops, kind, folds(rows), t)
            with torch.no_grad(), torch.autocast("cuda", torch.bfloat16):
                for a in range(0, len(rows), 128):
                    some = rows[a:a + 128]
                    out[fold, a:a + 128] = net(crops[a:a + 128].cuda().float() / 255, on_line(some, 1), torch.as_tensor(numbers(some), device="cuda")).float().cpu().numpy()
            del net
            torch.cuda.empty_cache()
        np.save(ARTIFACTS / f"tuned_{size}.npy", out)
        print(f"{size} done, {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main()
