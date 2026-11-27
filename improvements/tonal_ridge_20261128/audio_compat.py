"""Repair unknown decoded frame counts without altering frozen detector code.

Run the experiment script in the same interpreter as a narrowly scoped
SoundFile adapter. The original reader is untouched for ordinary files.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import soundfile as sf

from run_job import log_error

UNKNOWN_FRAMES = (1 << 63) - 1
OriginalSoundFile = sf.SoundFile


class UnknownSampleCount(RuntimeError):
    pass


class VerifiedSoundFile(OriginalSoundFile):
    def __init__(self, file, *args, **kwargs):
        self._decoded_directory = None
        super().__init__(file, *args, **kwargs)
        if self.frames != UNKNOWN_FRAMES:
            return
        path = Path(file)
        temp = tempfile.TemporaryDirectory(prefix="tonal-audio-count-")
        try:
            output = Path(temp.name) / "decoded.wav"
            command = ["ffmpeg", "-v", "error", "-xerror", "-i", str(path),
                       "-map", "0:a:0", "-c:a", "pcm_f32le", "-rf64", "auto", str(output)]
            subprocess.run(command, check=True, capture_output=True)
            with OriginalSoundFile(output) as decoded:
                count = int(decoded.frames)
                if decoded.samplerate != self.samplerate or decoded.channels != self.channels:
                    raise ValueError(f"FFmpeg format mismatch for {path}")
            error = UnknownSampleCount("libsndfile reported the unknown-frame sentinel")
            log_error("verify unknown-length audio", error,
                      audio=str(path), unreported_recorded_duration=True,
                      bytes=path.stat().st_size, frames_decoded=count)
            if count == 0:
                # The read-only original stream retains format and sample-rate
                # metadata. Downstream code sees an ordinary empty stream.
                self._info.frames = 0
            else:
                super().close()
                super().__init__(output,*args,**kwargs)
                self._decoded_directory = temp
                temp = None
        except Exception as error:
            super().close()
            log_error("recover unknown-length audio", error, audio=str(path))
            raise
        finally:
            if temp is not None:
                temp.cleanup()

    def close(self):
        try:
            super().close()
        finally:
            temp = self._decoded_directory
            if temp is not None:
                temp.cleanup()
                self._decoded_directory = None


def install():
    sf.SoundFile = VerifiedSoundFile


def probe(valid, unknown):
    first = OriginalSoundFile(valid)
    second = VerifiedSoundFile(valid)
    with first,second:
        direct = first.read(48000,dtype="float32")
        adapted = second.read(48000,dtype="float32")
        assert (first.frames,first.samplerate,first.channels) == (second.frames,second.samplerate,second.channels)
        assert direct.tobytes() == adapted.tobytes()
        assert second._decoded_directory is None
    with OriginalSoundFile(unknown) as original, VerifiedSoundFile(unknown) as repaired:
        assert original.frames == UNKNOWN_FRAMES and repaired.frames == 0
        details = dict(valid=str(valid),valid_probe_window_frames=len(direct),
                       valid_pcm_sha256=sha256(direct.tobytes()).hexdigest(),
                       exact_sample_parity=True, unknown=str(unknown),
                       unknown_input_bytes=Path(unknown).stat().st_size,
                       unknown_declared_frames=None,unknown_recorded_duration_s=None,
                       unknown_decoded_frames=int(repaired.frames),unknown_analyzed_hours=0.0)
    print(json.dumps(details,indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("script")
    parser.add_argument("script_args",nargs=argparse.REMAINDER)
    args=parser.parse_args()
    if args.script=="probe":
        probe(*args.script_args)
        return
    install()
    sys.argv=[args.script,*args.script_args]
    if args.script=="replay_frozen.py":
        # Preserve the original hash and run every child with the same adapter.
        import replay_frozen
        def run(command):
            print("$", " ".join(map(str,command)),flush=True)
            subprocess.run([sys.executable,str(Path(__file__).resolve()),*map(str,command)],check=True)
        replay_frozen.run=run
        replay_frozen.main()
    else:
        runpy.run_path(args.script,run_name="__main__")


if __name__=="__main__":
    main()
