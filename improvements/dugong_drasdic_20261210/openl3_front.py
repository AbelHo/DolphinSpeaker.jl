"""Time-resolved prefix of the released OpenL3 48 kHz linear audio encoder."""
import h5py
import numpy as np
import soundfile as sf
import torch
from torch import nn
from torch.nn import functional as F

from qualification import HERE, SR, digest

FFT = 512
STFT_HOP = 242
HOP = 2 * STFT_HOP
WINDOW = SR
CENTRAL = 64
LEFT = 17
CONTEXT = 4
OFFSET = FFT // 2 + STFT_HOP // 2 + LEFT * HOP
WEIGHTS = HERE / "vendor/openl3/weights/linear_env.h5"
WEIGHTS_SHA = "80fb90c6a24b595a15eb6d0c8d73cb1c6363980a641a0962e63acf9a2b9b4431"
EPSILON = 1e-3


def tensors(store, layer):
    return {key.split(":", 1)[0]: np.asarray(value) for key, value in store[layer][layer].items()}


def batch_norm(store, number):
    x = tensors(store, f"batch_normalization_{number}")
    gain = x["gamma"] / np.sqrt(x["moving_variance"] + EPSILON)
    return gain, x["beta"] - x["moving_mean"] * gain


class Prefix(nn.Module):
    def __init__(self, path=WEIGHTS):
        super().__init__()
        if digest(path) != WEIGHTS_SHA:
            raise ValueError("Official OpenL3 weight hash differs")
        self.layers = nn.ModuleList()
        with h5py.File(path) as store:
            gain, offset = batch_norm(store, 64)
            self.register_buffer("gain", torch.as_tensor(gain))
            self.register_buffer("offset", torch.as_tensor(offset))
            for number in range(50, 54):
                kernel = tensors(store, f"conv2d_{number}")
                gain, offset = batch_norm(store, number + 15)
                weight = kernel["kernel"].transpose(3, 2, 0, 1)
                out_ch, in_ch, _, _ = weight.shape
                layer = nn.Conv2d(in_ch, out_ch, 3, padding=1)
                with torch.no_grad():
                    layer.weight.copy_(torch.as_tensor(weight * gain[:, None, None, None]))
                    layer.bias.copy_(torch.as_tensor(kernel["bias"] * gain + offset))
                self.layers.append(layer)
        self.register_buffer("window", torch.hann_window(FFT))
        self.requires_grad_(False)

    def spectrum(self, raw):
        z = torch.stft(raw, FFT, hop_length=STFT_HOP, window=self.window, center=False, return_complex=True)
        magnitude = torch.view_as_real(z).square().sum(dim=-1).sqrt()
        db = 10. * torch.log10(magnitude.clamp_min(1e-10))
        return (db - db.amax(dim=(1, 2), keepdim=True)).clamp_min(-80.)

    def encode(self, spectrum):
        x = (spectrum[:, None] * self.gain + self.offset).contiguous(memory_format=torch.channels_last)
        for number, layer in enumerate(self.layers):
            x = F.relu(layer(x))
            if number == 1:
                x = F.max_pool2d(x, 2)
        return x

    def forward(self, raw, precision):
        input_spec = self.spectrum(raw)
        with torch.autocast(device_type=raw.device.type, dtype=torch.bfloat16, enabled=precision == "bf16"):
            embedding = self.encode(input_spec).float()
        pooled = F.adaptive_avg_pool2d(embedding, (16, embedding.shape[-1]))
        paired = F.avg_pool2d(input_spec[:, None], (1, 2), stride=(1, 2))
        spectrum = F.adaptive_avg_pool2d(paired, (32, embedding.shape[-1]))
        return {"openl3": center_context(pooled), "spectrum": center_context(spectrum)}


def center_context(tensor):
    # Slice 196 original STFT cells into 98 pooled-time cells before contextual concatenation.
    data = tensor.flatten(1, 2).transpose(1, 2)
    return torch.cat([data[:, LEFT + shift:LEFT + shift + CENTRAL]
                      for shift in (-CONTEXT, 0, CONTEXT)], dim=-1)


def read_range(stream, start, stop):
    raw = np.zeros(stop - start, dtype=np.float32)
    a = max(0, start)
    b = min(len(stream), stop)
    if b > a:
        stream.seek(a)
        wave = stream.read(b - a, dtype="float32")
        if len(wave) != b - a or wave.ndim != 1:
            raise ValueError(f"Missing source PCM at {a}:{b}")
        raw[a-start:b-start] = wave
    return raw


def patches(stream, chunks):
    starts = np.asarray(chunks) * CENTRAL * HOP - OFFSET
    left, right = int(starts[0]), int(starts[-1]) + WINDOW
    if right - left <= 4 * WINDOW * len(chunks):
        source = read_range(stream, left, right)
        return np.stack([source[i-left:i-left+WINDOW] for i in starts])
    return np.stack([read_range(stream, int(i), int(i)+WINDOW) for i in starts])


def source_stream(record):
    stream = sf.SoundFile(record.path)
    if (stream.samplerate, len(stream), stream.channels) != (SR, record.frames, 1):
        stream.close()
        raise ValueError(f"Source metadata changed for {record.key}")
    return stream


def chunks_for(frames):
    return (frames + HOP*CENTRAL - 1) // (HOP*CENTRAL)
