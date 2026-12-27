#!/usr/bin/env python3
"""Copy the parts of old-device recordings that the sync study needs into a local cache (data folders are only read).

For every recording: <cache>/<session>/<stem>.mka  (camera sound, stream copy, container timestamps kept)
                     <cache>/<session>/<stem>.h5   (recorder channels 1-4: first 32 s and last 62 s, resampled to 20 kHz)
Usage: extract.py CACHE local|net      (sessions in SESSIONS below; re-running skips finished recordings)
"""
import os, sys, glob, shutil, subprocess, time, traceback
import numpy as np, h5py, soundfile as sf
from scipy.signal import resample_poly

L = "/media/spin/anas2/data/calf"
N = "/home/spin/Documents/data/beluga/mnt"
C = N + "/data2/Coop/Raw videos"
# (session id, folder, max recordings)
SESSIONS = {
    "local": [
        ("2021-05-18", L + "/old/After foam/5 MALES Coop/mat&videos/1. 18_05_2021/Acoustics", 5),
        ("2021-05-20", L + "/5 MALES Coop/mat&videos/2. 20_05_2021/Acoustics", 5),
        ("2021-05-20b", L + "/old/After foam/5 MALES Coop/mat&videos/2. 20_05_2021/Acoustics", 5),
        ("2021-05-21", L + "/old/After foam/5 MALES Coop/mat&videos/3. 21_05_2021/Acoustic", 5),
    ],
    "net": [
        ("2021-11-18", C + "/Four-way/X-shape/7 females/6. 18_11_2021/Acoustics", 5),
        ("2023-05-11", C + "/Four-way/Quatro-loops/An, Ao, Do, To, Ra/1. 11_05_2023/Acoustics", 5),
        ("2022-07-12", N + "/data2/Altruism/7 females/2022/Step_1/1. 12_07_2022/Acoustics", 5),
        ("2021-04-23", C + "/Two-way/1. Do, Mo, An, Ra - 1 device (downsized)/2. 23_04_2021/Acoustics", 2),
        ("2021-06-02", C + "/Two-way/3. Do, Mo, Ra, Hi - 1 device (downsized)/10. 02_06_2021/Acoustics", 2),
        ("2021-09-16", C + "/Four-way/TT-shape/7 females/4. 16_09_2021/Acoustics", 2),
        ("2021-11-02", C + "/Four-way/X-shape/7 females/1. 02_11_2021/Acoustics", 2),
        ("2021-12-14", C + "/Four-way/X-shape/7 females/11. 14_12_2021/Acoustics", 2),
        ("2022-02-25", C + "/Four-way/Multi-loop/7 females/MMBRC/2. 25_02_2022/Acoustics", 2),
        ("2022-06-02", C + "/Four-way/Quatro-loops/7 females/MMBRC/2. 02_06_2022/Acoustics", 2),
        ("2022-11-16", N + "/data2/Altruism/7 females/2022/Step_2/11. 16_11_2022/Acoustics", 2),
        ("2023-02-21", C + "/Five-way/1. An, Ao, Do, To, Ra/14. 21_02_2023/Acoustics", 2),
        ("2023-05-05", C + "/Four-way/Quatro-loops/Gn, Mo/4. 05_05_2023/Acoustics", 2),
        ("2023-06-29", C + "/Four-way/Quatro-loops/An, Ao, Do, To, Ra/12. 29_06_2023/Acoustics", 2),
        ("2023-09-12", C + "/Two-way/19. Ad, Al, Gi, Gr, Ri/2023/2. 12_09_2023/Acoustics", 2),
        ("2023-11-13", C + "/Five-way v2/MMBRC/7 females/13. 13_11_2023/Acoustics", 2),
        ("2024-01-09", C + "/Ball to Ball/6inch_ball/BRC/6 females with Ginger/2024/7. 09_01_2024/Acoustics", 1),
        ("2024-03-15", C + "/Two-way/23. Do, An, Ra, To/Double/2024/2. 15_03_2024/Acoustics", 2),
        ("2024-09-11", C + "/Ball to Ball/7inch_ball/OT/1. An, Ao, Do, To, Ra/1. 11_09_2024/Acoustics", 2),
        ("2024-11-22", C + "/Ball to Ball/10inch_ball/OT/5 males/9. 22_11_2024/Acoustics ", 1),
        ("2025-03-04", C + "/Ball to Ball/6inch_white ball with handles/OT/1. An, Ao, Do, To, Ra/1.Single/4. 04_03_2025/Acoustics", 1),
        ("2025-07-09", C + "/Ball to Ball/6inch_three-way/OT/10. 09_07_2025/Acoustics/Old_device", 1),
        ("2025-11-12", C + "/Three-way/3. Do, An, To/2025/2. 12_11_2025/Acoustics/Old_device", 1),
        ("2026-01-02", N + "/data/Coop/TT-shape/Do,An,To/3. 02_01_2026/Acoustics/Old_device", 1),
        ("2026-03-31", N + "/data/Altruism/Gn,Gr,Ra,Ao/3. 31_03_2026/Acoustics/Old_device", 1),
        ("2026-08-07", N + "/data/Coop/Two-ways/Double/38. 7 males/1. 07_08_2026/Acoustics/Old_device", 1),
        ("2026-12-16", N + "/data/Coop/TT-shape/7males/03. 16_12_2026/Acoustics/Old_device", 1),
    ],
}
FS = 20000


def pairs(folder):
    names = sorted(n for n in os.listdir(folder) if not n.startswith("._"))
    out = []
    for n in names:
        if not n.endswith(".mkv"):
            continue
        stem = n[:-4]
        mats = [m for m in (stem + "._1.mat", stem + "_1.mat", stem + "..mat", stem + ".mat",
                            stem + "._1.flac", stem + "..flac", stem + ".flac") if m in names]
        if mats:
            parts = [mats[0]]
            second = mats[0].rsplit(".", 1)[0][:-1] + "2.mat"
            if mats[0].endswith(".mat") and mats[0].rsplit(".", 1)[0].endswith("_1") and second in names:
                parts.append(second)
            out.append((stem, os.path.join(folder, n), [os.path.join(folder, p) for p in parts]))
    out.sort(key=lambda p: (len(p[2]) < 2, p[0]))  # full-length recordings first
    return out


class Blocks:
    """File object that reads in 8 MB blocks: h5py's chunk-by-chunk reads are slow over sshfs."""
    B = 8 << 20

    def __init__(self, path):
        self.f, self.pos, self.c = open(path, "rb", buffering=0), 0, {}
        self.size = os.fstat(self.f.fileno()).st_size

    def seek(self, off, whence=0):
        self.pos = off + (0, self.pos, self.size)[whence]
        return self.pos

    def tell(self):
        return self.pos

    def block(self, k):
        if k not in self.c:
            self.f.seek(k * self.B)
            parts, n = [], 0
            while n < self.B:
                b = self.f.read(self.B - n)
                if not b:
                    break
                parts.append(b)
                n += len(b)
            if len(self.c) > 40:
                self.c.pop(next(iter(self.c)))
            self.c[k] = b"".join(parts)
        return self.c[k]

    def read(self, n=-1):
        n = self.size - self.pos if n < 0 else min(n, self.size - self.pos)
        out = bytearray()
        while len(out) < n:
            k, o = divmod(self.pos, self.B)
            b = self.block(k)[o:o + n - len(out)]
            out += b
            self.pos += len(b)
        return bytes(out)

    def readinto(self, buf):
        b = self.read(len(buf))
        buf[:len(b)] = b
        return len(b)


def hopen(path):
    return h5py.File(Blocks(path) if path.startswith(N) else path, "r")


def extract(stem, mkv, mats, out, scratch):
    h5p, mka = os.path.join(out, stem + ".h5"), os.path.join(out, stem + ".mka")
    if os.path.exists(h5p) and os.path.exists(mka):
        return "cached"
    local = mkv
    if mkv.startswith(N):
        local = os.path.join(scratch, "copy.mkv")
        shutil.copyfile(mkv, local)
    try:
        subprocess.run(["ffmpeg", "-v", "error", "-nostdin", "-y", "-copyts", "-i", local, "-map", "0:a:0", "-c", "copy", mka], check=True)
    finally:
        if local != mkv:
            os.remove(local)
    fs, sizes = 500000, []
    for m in mats:
        if m.endswith(".flac"):  # some copies hold the first half as FLAC: read all of it into memory
            info = sf.info(m)
            sizes.append(info.frames)
            fs = info.samplerate
            continue
        with hopen(m) as f:
            sizes.append(f["data"].shape[1])
            if "fs" in f:
                fs = int(round(float(np.ravel(f["fs"][()])[0])))
    total = sum(sizes)

    def read(a, b):
        chunks, before = [], 0
        for m, n in zip(mats, sizes):
            i0, i1 = max(a - before, 0), min(b - before, n)
            if i1 > i0 and m.endswith(".flac"):
                x = sf.read(m, start=i0, stop=i1, dtype="float32", always_2d=True)[0].T
                chunks.append(resample_poly(x, 1, fs // FS, axis=1).astype(np.float32))
            elif i1 > i0:
                with hopen(m) as f:
                    chunks.append(resample_poly(f["data"][:, i0:i1], 1, fs // FS, axis=1).astype(np.float32))
            before += n
        return np.concatenate(chunks, axis=1)

    start = read(0, min(32 * fs, total))
    e0 = max(total - 62 * fs, 0)
    end = read(e0, total)
    with h5py.File(h5p + ".tmp", "w") as f:
        f.create_dataset("start", data=start)
        f.create_dataset("end", data=end)
        f.attrs.update(end_t0=e0 / fs, duration_s=total / fs, fs=fs, mkv=mkv, parts=len(mats))
    os.replace(h5p + ".tmp", h5p)
    return f"ok {total / fs:.0f} s"


def main():
    cache, which = sys.argv[1], sys.argv[2]
    for sid, folder, nmax in SESSIONS[which]:
        out = os.path.join(cache, sid)
        os.makedirs(out, exist_ok=True)
        try:
            ps = pairs(folder)[:nmax]
        except OSError as e:
            print(sid, "LISTING FAILED", e, flush=True)
            continue
        if not ps:
            print(sid, "no pairs in", folder, flush=True)
        for stem, mkv, mats in ps:
            t = time.time()
            try:
                r = extract(stem, mkv, mats, out, cache)
                print(sid, stem, r, f"({time.time() - t:.0f} s)", flush=True)
            except Exception:
                print(sid, stem, "FAILED", traceback.format_exc(limit=2), flush=True)
    print("DONE", which, flush=True)


if __name__ == "__main__":
    main()
