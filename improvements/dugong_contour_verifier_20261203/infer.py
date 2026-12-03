"""Shared verifier scoring used by the held evaluator and public scanner."""

import numpy as np
import torch

from model import Verifier, contour_points, tensors
from views import view_batches


def load_network(path, device):
    stored = torch.load(path, map_location=device, weights_only=True)
    net = Verifier(stored["width"], trace=stored["trace"]).to(device, memory_format=torch.channels_last)
    net.load_state_dict(stored["model"])
    net.without_tabular = stored.get("without_tabular", False)
    return net.eval()


@torch.inference_mode()
def score_networks(record, region, boxes, features, networks, device, batch=96, trace_mask=None, core=None):
    result = {name: np.full((len(boxes), 2), np.nan, dtype=np.float32) for name in networks}
    traces = {}
    if not len(boxes) or not networks:
        return result, traces
    kwargs = {"core": core} if core is not None else {}
    for indices, packed in view_batches(record, region, boxes, batch=batch, **kwargs):
        inputs = tensors(packed, features[indices], device)
        for name, network in networks.items():
            want_trace = trace_mask is not None and network.trace is not None and trace_mask[indices].any()
            features_input = torch.zeros_like(inputs[-1]) if getattr(network, "without_tabular", False) else inputs[-1]
            with torch.autocast(device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
                logits, trace = network(*inputs[:-1], features_input, need_trace=want_trace)
            result[name][indices] = logits.float().sigmoid().cpu().numpy()
            if want_trace:
                supported = trace_mask[indices[packed.local_index[:, 0]]]
                for local, points in contour_points(trace[supported].float().cpu().numpy(),
                        packed.local[supported], packed.local_index[supported]).items():
                    traces[int(indices[local])] = points
    for name, scores in result.items():
        if not np.isfinite(scores).all():
            raise FloatingPointError(f"{record.key}: missing or non-finite {name} predictions")
    return result, traces
