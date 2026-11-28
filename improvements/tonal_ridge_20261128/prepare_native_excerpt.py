"""Extract the fixed 36 s combined-entry waveform test without changing PCM values."""
from pathlib import Path

import soundfile as sf

from batch import ROOT


def main():
    source=ROOT/"D1_080426"/"20260411_020000.flac"
    out=Path("native_verification/excerpt")/source.name
    out.parent.mkdir(parents=True,exist_ok=True)
    with sf.SoundFile(source) as stream:
        fs=stream.samplerate
        stream.seek(2528*fs)
        audio=stream.read(36*fs,dtype="int32")
        assert len(audio)==36*fs
        sf.write(out,audio,fs,subtype=stream.subtype)


if __name__=="__main__":
    main()
