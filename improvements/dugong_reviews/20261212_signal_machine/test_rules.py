"""The counting rules, as decided by Abel on 27 December 2026, and when the tool writes "dolphins?".    python test_rules.py"""
import numpy as np

import around
import decode
import describe
import one_call as O


def line(start, seconds, pitch):
    """A line from `start` with this pitch in Hz: a number, or a function of time from 0 to 1."""
    f = np.arange(round(start / decode.FRAME), round((start + seconds) / decode.FRAME))
    u = np.linspace(0, 1, len(f))
    return f, np.broadcast_to(np.asarray(pitch(u) if callable(pitch) else pitch, float), len(f)).copy()


def calls(lines, trill):
    start, end = (np.array([(f[i] + s) * decode.FRAME for f, _ in lines]) for i, s in ((0, -0.5), (-1, 0.5)))
    return sorted(sorted(g) for g in O.join(lines, start, end, np.array(trill)))


wander = lambda k=1.0: lambda u: k * 3000 * 2 ** (0.3 * u + 0.05 * np.sin(9 * u))
arch = lambda k=1.0: lambda u: k * 4000 * 2 ** (-1.2 * (u - 0.4) ** 2)
RULES = [
    ("a harmonic at twice the pitch belongs to its call", [line(1, 1.5, wander()), line(1.2, 0.9, lambda u: 2 * wander()(0.2 / 1.5 + u * 0.6))], [1, 1], 1),
    ("so does the harmonic of a chirp", [line(1, 0.12, arch()), line(1, 0.12, arch(2))], [0, 0], 1),
    ("a line at 1.67 times the pitch is another animal", [line(1, 1.5, wander()), line(1, 1.5, wander(1.67))], [1, 1], 2),
    ("and so is one at 1.5 times", [line(1, 1.5, wander()), line(1, 1.5, wander(1.5))], [1, 1], 2),
    ("two trills crossing in time at unrelated pitches stay apart", [line(1, 2, 3000), line(1.5, 1, 4300)], [1, 1], 2),
    ("a trill goes on after a pause of 0.4 s", [line(1, 1, 3000), line(2.4, 1, 3050)], [1, 1], 1),
    ("not after 0.7 s", [line(1, 1, 3000), line(2.7, 1, 3050)], [1, 1], 2),
    ("nor at another pitch", [line(1, 1, 3000), line(2.4, 1, 4000)], [1, 1], 2),
    ("a run of chirps is not one call", [line(1 + 0.35 * k, 0.12, arch()) for k in range(4)], [0] * 4, 4),
    ("a line cut by a click is one call", [line(1, 0.5, 3000), line(1.51, 0.5, 3020)], [1, 1], 1),
    ("three pieces make one call", [line(1, 1, 3000), line(2.3, 1, 3050), line(3.5, 0.5, 3000)], [1, 1, 1], 1),
]
TONES = [("a level hum at 3 kHz", 3000, 3060, 0.5, True), ("a slowly drifting hum at 7.7 kHz", 7600, 7850, 3.0, True), ("a trill", 2600, 3300, 1.5, False),
         ("a short level chirp", 3000, 3090, 0.1, False), ("a gently rising call at 7.7 kHz", 7600, 7850, 0.4, False)]



def heard(*groups):
    """Sounds as the tool describes them. Each group: how many, from and to which second, pitch in Hz, seconds each."""
    rng, rows = np.random.default_rng(0), []
    for n, a, b, pitch, seconds in groups:
        for t in rng.uniform(a, b, n):
            rows.append((t, t + seconds, pitch * 2 ** rng.normal(0, 0.1)))
    start, end, pitch = np.array(rows).T
    x = np.zeros((len(rows), len(describe.NAMES)), np.float32)
    x[:, around.PITCH] = np.log2(pitch)
    return x, start, end


GROUPS = [("a group of dolphins", [(250, 0, 900, 10000, 0.3)], True), ("a few dolphins among dugongs", [(70, 0, 500, 9000, 0.2), (15, 0, 900, 4000, 0.1)], True),
          ("a busy dugong with its harmonics", [(300, 0, 1200, 4000, 0.1), (120, 0, 1200, 8000, 0.1)], False), ("a quiet night with a few high sounds", [(10, 0, 3000, 9000, 0.2), (8, 0, 3000, 4000, 0.2)], False)]

if __name__ == "__main__":
    bad = 0
    for what, lines, trill, want in RULES:
        got = len(calls(lines, trill))
        bad += got != want
        print("ok  " if got == want else "BAD ", what, f"({got})")
    for what, low, high, seconds, want in TONES:
        got = bool(O.flat(np.array([low]), np.array([high]), np.array([0.0]), np.array([seconds]))[0])
        bad += got != want
        print("ok  " if got == want else "BAD ", what, "is left out" if got else "is kept")
    for what, sounds, want in GROUPS:
        got = around.dolphins(*heard(*sounds), np.zeros(sum(q[0] for q in sounds), bool))
        bad += got != want
        print("ok  " if got == want else "BAD ", what, "is noted as dolphins" if got else "is not taken for dolphins")
    x, start, end = heard((250, 0, 900, 10000, 0.3))
    hum = around.dolphins(x, start, end, np.ones(len(x), bool))
    bad += hum
    print("BAD " if hum else "ok  ", "level hums at 10 kHz are not taken for dolphins")
    alone, one = around.surroundings(*heard((1, 5, 6, 4000, 0.1))), around.alone(heard((1, 5, 6, 4000, 0.1))[0])
    bad += not np.allclose(alone, one)
    print("ok  " if np.allclose(alone, one) else "BAD ", "a sound without company has only its own pitch around it")
    raise SystemExit(f"{bad} rules broken" if bad else 0)
