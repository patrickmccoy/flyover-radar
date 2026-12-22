"""Python port of the MIT coffee can radar processing (MIT OCW RES.LL-003, IAP 2011).

Two modes, matching the MIT experiments:

* Doppler vs. time (Experiment 1, read_data_doppler.m): the radar runs CW, the right
  audio channel carries the mixer output, and each block of samples is turned into a
  speed spectrum.
* Range vs. time (Experiment 2, read_data_RTI.m): the radar chirps, the left channel
  carries the sync square wave, and each up-ramp is turned into a range profile.
  A two-pulse canceller removes stationary clutter before display.

Written from the algorithm in the MIT experiment handouts, because the original .m
files could not be downloaded here. Check it against MIT's sample .wav files.

Only numpy and matplotlib are needed. Run ``python processing.py --help``.
"""

from __future__ import annotations

import argparse
import wave
from dataclasses import dataclass

import numpy as np

C = 299_792_458.0  # speed of light, m/s


# ----------------------------------------------------------------------------- I/O

def read_wav(path: str) -> tuple[np.ndarray, int]:
    """Read a 16- or 32-bit PCM wav file. Returns (samples[n, channels] in -1..1, fs)."""
    with wave.open(path, "rb") as w:
        fs = w.getframerate()
        nch = w.getnchannels()
        width = w.getsampwidth()
        raw = w.readframes(w.getnframes())
    if width == 2:
        data = np.frombuffer(raw, dtype="<i2").astype(np.float64) / 32768.0
    elif width == 4:
        data = np.frombuffer(raw, dtype="<i4").astype(np.float64) / 2147483648.0
    elif width == 1:
        data = (np.frombuffer(raw, dtype=np.uint8).astype(np.float64) - 128.0) / 128.0
    else:
        raise ValueError(f"unsupported sample width: {width} bytes")
    return data.reshape(-1, nch), fs


def db(x: np.ndarray) -> np.ndarray:
    """MIT's dbv.m: 20*log10(|x|), guarded against log(0)."""
    return 20.0 * np.log10(np.maximum(np.abs(x), 1e-12))


# ----------------------------------------------------------------- Doppler vs time

@dataclass
class DopplerResult:
    times_s: np.ndarray       # start time of each block
    speeds_mps: np.ndarray    # speed axis (positive = approaching or receding; CW radar has no sign)
    power_db: np.ndarray      # [blocks, speeds], normalised so the peak is 0 dB


def doppler_vs_time(
    samples: np.ndarray,
    fs: int,
    fc_hz: float = 2.45e9,
    block_s: float = 0.1,
    zero_pad: int = 4,
    channel: int = 1,
    invert: bool = True,
) -> DopplerResult:
    """Doppler-time intensity, as in read_data_doppler.m.

    MIT parses the recording into blocks (4410 samples = 0.1 s at 44.1 kHz), removes the
    mean of each block, and takes the log magnitude of a zero-padded inverse FFT. Only the
    positive half is kept because the mixer output is real (no I/Q), so approaching and
    receding targets fold together.
    """
    x = samples[:, channel]
    if invert:  # the MIT video amplifier inverts; this only flips sign, kept for fidelity
        x = -x
    n = int(round(block_s * fs))
    blocks = len(x) // n
    if blocks == 0:
        raise ValueError("recording is shorter than one block")
    seg = x[: blocks * n].reshape(blocks, n)
    seg = seg - seg.mean(axis=1, keepdims=True)
    nfft = zero_pad * n
    spec = np.fft.ifft(seg, n=nfft, axis=1)[:, : nfft // 2]
    p = db(spec)
    p -= p.max()
    freqs = np.arange(nfft // 2) * fs / nfft
    lam = C / fc_hz
    return DopplerResult(np.arange(blocks) * block_s, freqs * lam / 2.0, p)


# ------------------------------------------------------------------- Range vs time

@dataclass
class RtiResult:
    times_s: np.ndarray      # time of each chirp
    ranges_m: np.ndarray     # range axis
    power_db: np.ndarray     # [chirps, ranges], normalised so the peak is 0 dB
    chirp_count: int


def find_chirps(sync: np.ndarray, fs: int, ramp_s: float, threshold: float = 0.0) -> np.ndarray:
    """Indices where the sync square wave rises (start of each up-ramp).

    MIT thresholds the inverted left channel at zero and looks for rising edges, then
    skips ahead by one ramp so a single edge is not counted twice.
    """
    high = sync > threshold
    edges = np.flatnonzero(~high[:-1] & high[1:]) + 1
    n = int(round(ramp_s * fs))
    keep = []
    last = -n
    for e in edges:
        if e - last >= n and e + n <= len(sync):
            keep.append(e)
            last = e
    return np.asarray(keep, dtype=int)


def range_vs_time(
    samples: np.ndarray,
    fs: int,
    f_start_hz: float = 2.435e9,
    f_stop_hz: float = 2.465e9,
    ramp_s: float = 0.020,
    zero_pad: int = 4,
    cancel: bool = True,
    max_range_m: float | None = None,
    invert: bool = True,
) -> RtiResult:
    """Range-time intensity, as in read_data_RTI.m.

    Left channel = sync, right channel = mixer output. For each rising sync edge, take one
    ramp of samples, optionally subtract the previous ramp (two-pulse canceller, which
    removes anything that does not move), and take a zero-padded inverse FFT.

    Range of a beat frequency f is R = c * f * ramp_s / (2 * bandwidth).
    """
    sign = -1.0 if invert else 1.0
    sync = sign * samples[:, 0]
    sif = sign * samples[:, 1]
    n = int(round(ramp_s * fs))
    starts = find_chirps(sync, fs, ramp_s)
    if len(starts) < 2:
        raise ValueError("found fewer than two chirps; check the sync channel and ramp length")
    profiles = np.stack([sif[s : s + n] for s in starts])
    profiles = profiles - profiles.mean(axis=1, keepdims=True)
    if cancel:
        profiles = profiles[1:] - profiles[:-1]
        starts = starts[1:]
    nfft = zero_pad * n
    spec = np.fft.ifft(profiles, n=nfft, axis=1)[:, : nfft // 2]
    bw = f_stop_hz - f_start_hz
    freqs = np.arange(nfft // 2) * fs / nfft
    ranges = C * freqs * ramp_s / (2.0 * bw)
    p = db(spec)
    if max_range_m is not None:
        keep = ranges <= max_range_m
        ranges, p = ranges[keep], p[:, keep]
    p -= p.max()
    return RtiResult(starts / fs, ranges, p, len(starts))


def range_resolution_m(f_start_hz: float, f_stop_hz: float) -> float:
    return C / (2.0 * (f_stop_hz - f_start_hz))


def range_doppler_shift_m(closing_speed_mps: float, f_start_hz: float, f_stop_hz: float, ramp_s: float) -> float:
    """How far nearer a closing target appears in FMCW mode.

    The Doppler tone adds to the beat tone, so a target closing at v shows up nearer by
    fd * c * ramp / (2 * bandwidth). With the legal 30 MHz chirp and a 20 ms ramp this is
    about 1.6 m per m/s: a departure closing at 70 m/s reads about 114 m short. The
    correlator should apply this before matching radar ranges to ADS-B.
    """
    fc = (f_start_hz + f_stop_hz) / 2.0
    fd = 2.0 * closing_speed_mps * fc / C
    return fd * C * ramp_s / (2.0 * (f_stop_hz - f_start_hz))


def max_unambiguous_range_m(fs: int, f_start_hz: float, f_stop_hz: float, ramp_s: float) -> float:
    """Farthest range whose beat tone still fits below the audio Nyquist frequency."""
    return C * (fs / 2.0) * ramp_s / (2.0 * (f_stop_hz - f_start_hz))


# ---------------------------------------------------------------------- Plotting

def plot(result, title: str, out_png: str, floor_db: float = -35.0) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if isinstance(result, DopplerResult):
        x, xlabel = result.speeds_mps, "Speed (m/s)"
    else:
        x, xlabel = result.ranges_m, "Range (m)"
    t = result.times_s
    fig, ax = plt.subplots(figsize=(8, 6))
    mesh = ax.pcolormesh(x, t, result.power_db, shading="auto", vmin=floor_db, vmax=0, cmap="jet")
    fig.colorbar(mesh, ax=ax, label="dB (relative)")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Time (s)")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)


# --------------------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)

    d = sub.add_parser("doppler", help="Doppler vs. time from a CW recording")
    d.add_argument("wav")
    d.add_argument("--fc", type=float, default=2.45e9, help="CW frequency in Hz (set to the VCO frequency at your bias voltage)")
    d.add_argument("--block", type=float, default=0.1, help="block length in seconds")
    d.add_argument("--max-speed", type=float, default=None, help="crop the plot to this speed (m/s)")
    d.add_argument("-o", "--out", default="doppler.png")

    r = sub.add_parser("rti", help="range vs. time from an FMCW recording")
    r.add_argument("wav")
    r.add_argument("--fstart", type=float, default=2.435e9)
    r.add_argument("--fstop", type=float, default=2.465e9)
    r.add_argument("--ramp", type=float, default=0.020, help="up-ramp length in seconds")
    r.add_argument("--max-range", type=float, default=None)
    r.add_argument("--no-cancel", action="store_true", help="turn off the two-pulse canceller")
    r.add_argument("-o", "--out", default="rti.png")

    a = ap.parse_args(argv)
    samples, fs = read_wav(a.wav)
    if a.mode == "doppler":
        res = doppler_vs_time(samples, fs, fc_hz=a.fc, block_s=a.block)
        if a.max_speed:
            keep = res.speeds_mps <= a.max_speed
            res = DopplerResult(res.times_s, res.speeds_mps[keep], res.power_db[:, keep])
        plot(res, f"Doppler vs. time: {a.wav}", a.out)
    else:
        res = range_vs_time(
            samples, fs, a.fstart, a.fstop, a.ramp, cancel=not a.no_cancel, max_range_m=a.max_range
        )
        print(
            f"{res.chirp_count} chirps; resolution {range_resolution_m(a.fstart, a.fstop):.1f} m; "
            f"max range at this sample rate {max_unambiguous_range_m(fs, a.fstart, a.fstop, a.ramp):.0f} m"
        )
        plot(res, f"Range vs. time: {a.wav}", a.out)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
