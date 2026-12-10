"""Frozen DRASDIC inference with shared query features and original sample timing."""
from contextlib import contextmanager
from importlib import metadata
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryFile
import time

import numpy as np
import pandas as pd
from scipy.signal import resample_poly
import soundfile as sf
import torch
import yaml

from qualification import CONFIG_SHA, MODEL_HOP, MODEL_SR, REVISION, SR, VENDOR, WEIGHT_SHA, digest
from drasdic.inference.interface import InferenceInterface
from drasdic.models.model import get_model

CONFIG_PATH = VENDOR / "weights" / "drasdic_args.yaml"
WEIGHT_PATH = VENDOR / "weights" / "drasdic_weights.pt"
WINDOW = 10 * MODEL_SR
STRIDE = WINDOW // 2
BLOCK = 60 * SR
HALO = 3072


def environment(device, weights=True):
    revision = check_output(["git", "-C", str(VENDOR), "rev-parse", "HEAD"], text=True).strip()
    if revision != REVISION or digest(CONFIG_PATH) != CONFIG_SHA or (weights and digest(WEIGHT_PATH) != WEIGHT_SHA):
        raise ValueError("DRASDIC checkout, config, or official checkpoint hash differs")
    dirty = check_output(["git", "-C", str(VENDOR), "status", "--porcelain", "--untracked-files=no"], text=True)
    if dirty:
        raise ValueError(f"DRASDIC checked-out sources changed:\n{dirty}")
    libs = ("torch", "torchaudio", "x-transformers", "einops", "numpy", "pandas", "scipy",
            "PyYAML", "librosa", "soundfile", "tqdm", "numba")
    return dict(revision=revision, config_sha256=CONFIG_SHA, weight_sha256=WEIGHT_SHA,
                versions={lib: metadata.version(lib) for lib in libs}, device=device,
                gpu=torch.cuda.get_device_name(device) if device.startswith("cuda") else None,
                torch_cuda=torch.version.cuda)


def model_from_release(device):
    args = yaml.safe_load(CONFIG_PATH.read_text())
    args["previous_checkpoint_fp"] = None
    model = get_model(args, device=device)
    checkpoint = torch.load(WEIGHT_PATH, map_location="cpu", weights_only=True, mmap=True)
    model.load_state_dict(checkpoint["model_state_dict"], strict=True)
    model = model.to(device).eval()
    if (model.downsample_factor, args["sr"], args["window_len_sec"]) != (MODEL_HOP, MODEL_SR, 10):
        raise ValueError("Unexpected release time grid")
    # Reuse the release interface methods on this strict-loaded model.
    official = InferenceInterface.__new__(InferenceInterface)
    official.args = args
    official.device = device
    official.model = model
    official.cached_support = []
    official.min_support_vox_dur = np.inf
    official.pos_label = "POS"
    return official


def block_audio(stream, start, count, stretch):
    """Resample an aligned source block with the same phase and FIR as a whole-file pass."""
    if start % 3 or stretch not in (1, 2):
        raise ValueError("Audio blocks must start on the shared source grid")
    lower, upper = start - HALO, start + count + HALO
    a, b = max(0, lower), min(len(stream), upper)
    audio = np.zeros(upper - lower, dtype=np.float32)
    if b > a:
        stream.seek(a)
        got = stream.read(b - a, dtype="float32")
        if len(got) != b - a or got.ndim != 1:
            raise OSError(f"Expected {b - a} mono samples at {a}, received {got.shape}")
        audio[a - lower:b - lower] = got
    pad = HALO * stretch // 3
    return resample_poly(audio, stretch, 3)[pad:pad + (count * stretch + 2) // 3]


@contextmanager
def recording_audio(record, stretch, spool):
    """Bound decoded working memory and keep whole-file DC centering."""
    if not record.frames:
        yield np.empty(0, np.float32), 0.
        return
    spool.mkdir(parents=True, exist_ok=True)
    with sf.SoundFile(record.path) as stream, TemporaryFile(dir=spool) as handle:
        if len(stream) != record.frames or stream.samplerate != SR or stream.channels != 1:
            raise ValueError(f"Recorded source metadata changed: {record.key}")
        length = (len(stream) * stretch + 2) // 3
        audio = np.memmap(handle, mode="w+", dtype=np.float32, shape=(length,))
        total = 0.
        for start in range(0, len(stream), BLOCK):
            part = block_audio(stream, start, min(BLOCK, len(stream) - start), stretch)
            offset = start * stretch // 3
            audio[offset:offset + len(part)] = part
            total += part.sum(dtype=np.float64)
        try:
            yield audio, total / length
        finally:
            del audio


def support_audio(record, prompt, stretch, sham_seed=None):
    start, stop = prompt.context(stretch)
    with sf.SoundFile(record.path) as stream:
        audio = block_audio(stream, start, stop - start, stretch)
    a, b = [(boundary - start) * stretch / 3 for boundary in (prompt.start, prompt.stop)]
    a = int(a)
    b = max(a + 1, int(b))
    if sham_seed is not None:
        # Change phase on the marked interval only. Preserve DC and real Nyquist bins.
        rng = np.random.default_rng(sham_seed)
        spectrum = np.fft.rfft(audio[a:b])
        end = len(spectrum) - int((b - a) % 2 == 0)
        spectrum[1:end] = abs(spectrum[1:end]) * np.exp(1j * rng.uniform(-np.pi, np.pi, end - 1))
        audio[a:b] = np.fft.irfft(spectrum, n=b - a).astype(np.float32)
    table = pd.DataFrame({"Begin Time (s)": [a / MODEL_SR], "End Time (s)": [b / MODEL_SR],
                          "Annotation": ["POS"]})
    # Use the precise sample mask in fast inference. The official float-to-int mask may
    # differ by one model-audio sample; the pilot compares the resulting frames directly.
    labels = torch.zeros(len(audio))
    labels[a:b] = 2
    audio -= audio.mean(dtype=np.float64)
    return torch.from_numpy(audio), labels, table


def amp(device, precision):
    return torch.autocast(device_type=device.split(":")[0], dtype=torch.bfloat16,
                          enabled=precision == "bf16")


@torch.inference_mode()
def encode_support(model, wave, labels, device, precision):
    with amp(device, precision):
        return model.encode_support(wave[None].to(device), labels[None].to(device))[0]


def n_windows(samples):
    return 0 if samples == 0 else 1 + max(0, (samples - WINDOW + STRIDE - 1) // STRIDE)


def window_batch(audio, dc, start, stop):
    batch = np.zeros((stop - start, WINDOW), dtype=np.float32)
    for index, window in enumerate(range(start, stop)):
        first = window * STRIDE
        wave = audio[first:first + WINDOW]
        batch[index, :len(wave)] = wave - dc
    return torch.from_numpy(batch)


@torch.inference_mode()
def scores(model, support, audio, dc, device, precision, query_batch, pairs, heartbeat=None):
    """Release aggregation streamed by query window and prompt; preserve raw per-prompt logits."""
    count = n_windows(len(audio))
    frames = (len(audio) + MODEL_HOP - 1) // MODEL_HOP
    output = np.full((len(support), frames), np.nan, dtype=np.float32)
    if not count:
        return output
    size = WINDOW // MODEL_HOP
    stride = STRIDE // MODEL_HOP
    quarter = size // 4
    if pairs < query_batch:
        raise ValueError("Decoder pair batch capacity must be at least query batch")
    for begin in range(0, count, query_batch):
        end = min(count, begin + query_batch)
        wave = window_batch(audio, dc, begin, end).to(device)
        n_query = len(wave)
        prompt_batch = max(1, pairs // n_query)
        with amp(device, precision):
            query = model.encode_audio(wave)
            for p0 in range(0, len(support), prompt_batch):
                enc = support[p0:p0 + prompt_batch]
                n = len(enc)
                s = enc[:, None].expand(n, n_query, *enc.shape[1:])
                q = query[None].expand(n, *query.shape)
                inp = torch.cat((s, q), dim=2).flatten(0, 1)
                hidden = model.decoder(inp)[:, enc.shape[1]:]
                batch = model.head(hidden).squeeze(-1).float().cpu().numpy().reshape(n, n_query, size)
                if not np.isfinite(batch).all():
                    raise ValueError(f"Nonfinite {precision} logits at query windows {begin}:{end}, prompt group {p0}")
                for j, window in enumerate(range(begin, end)):
                    left = 0 if window == 0 else quarter
                    right = size if window + 1 == count else size - quarter
                    offset = window * stride
                    right = min(right, frames - offset)
                    output[p0:p0 + n, offset + left:offset + right] = batch[:, j, left:right]
        if heartbeat is not None:
            heartbeat(end, count)
    if not np.isfinite(output).all():
        raise ValueError("Some source frames were not written to the DRASDIC score array")
    return output


def passes(audio, dc, official, prompts, device, precision, query_batch, pairs, heartbeat=None):
    model = official.model
    begin = time.monotonic()
    encoded = torch.stack([encode_support(model, wave, mask, device, precision) for wave, mask, _ in prompts])
    encode_sec = time.monotonic() - begin
    output = scores(model, encoded, audio, dc, device, precision, query_batch, pairs, heartbeat)
    return output, encode_sec
