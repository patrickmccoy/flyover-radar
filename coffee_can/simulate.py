"""Make synthetic coffee can radar recordings, for testing the processing without hardware.

``doppler``: a CW recording of one target approaching at a steady speed.
``fmcw``: a chirped recording with the sync square wave on the left channel and one
target moving through range on the right channel, plus a fixed clutter return.

Both are written as 16-bit stereo wav files in the same layout the real radar produces.
"""

from __future__ import annotations

import argparse
import wave

import numpy as np

C = 299_792_458.0


def write_wav(path: str, left: np.ndarray, right: np.ndarray, fs: int) -> None:
    stereo = np.stack([left, right], axis=1)
    stereo = np.clip(stereo, -1, 1)
    pcm = (stereo * 32767).astype("<i2")
    with wave.open(path, "wb") as w:
        w.setnchannels(2)
        w.setsampwidth(2)
        w.setframerate(fs)
        w.writeframes(pcm.tobytes())


def doppler_recording(speed_mps: float, fc_hz: float = 2.45e9, seconds: float = 5.0,
                      fs: int = 48_000, noise: float = 0.01, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    t = np.arange(int(seconds * fs)) / fs
    fd = 2 * speed_mps * fc_hz / C
    right = -0.3 * np.cos(2 * np.pi * fd * t) + noise * rng.standard_normal(t.size)
    left = np.zeros_like(t)
    return left, right


def fmcw_recording(r0_m: float, speed_mps: float, f_start_hz: float = 2.435e9, f_stop_hz: float = 2.465e9,
                   ramp_s: float = 0.020, seconds: float = 5.0, fs: int = 48_000,
                   clutter_m: float = 300.0, noise: float = 0.01, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Target at r0 moving at speed (negative = approaching). Triangle-free sawtooth: ramp up for
    ramp_s with sync high, then idle for ramp_s with sync low (as the MIT modulator does)."""
    rng = np.random.default_rng(seed)
    n = int(seconds * fs)
    t = np.arange(n) / fs
    ramp_n = int(round(ramp_s * fs))
    idx = np.arange(n) % (2 * ramp_n)  # integer samples, so every chirp lines up exactly
    phase_t = idx / fs
    up = idx < ramp_n
    slope = (f_stop_hz - f_start_hz) / ramp_s
    right = noise * rng.standard_normal(n)
    for r_of_t, amp in ((r0_m + speed_mps * t, 0.2), (np.full(n, clutter_m), 0.4)):
        tau = 2 * r_of_t / C
        beat = slope * tau
        # beat tone plus the carrier phase term that gives Doppler across chirps
        ph = 2 * np.pi * (beat * phase_t + f_start_hz * tau)
        right += np.where(up, amp * np.cos(ph), 0.0)
    left = np.where(up, -0.5, 0.5)  # inverted, as recorded through the MIT circuit
    return left, -right


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="mode", required=True)
    d = sub.add_parser("doppler")
    d.add_argument("--speed", type=float, default=70.0)
    d.add_argument("-o", "--out", default="sim_doppler.wav")
    f = sub.add_parser("fmcw")
    f.add_argument("--range", type=float, default=1500.0)
    f.add_argument("--speed", type=float, default=-70.0)
    f.add_argument("-o", "--out", default="sim_fmcw.wav")
    a = ap.parse_args()
    fs = 48_000
    if a.mode == "doppler":
        left, right = doppler_recording(a.speed, fs=fs)
    else:
        left, right = fmcw_recording(a.range, a.speed, fs=fs)
    write_wav(a.out, left, right, fs)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
