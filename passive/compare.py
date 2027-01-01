"""Compare two recordings made at the same time by two dongles on ONE antenna, through a splitter.

    python passive/compare.py recordings/splitter-a/NAME.c64 recordings/splitter-b/NAME.c64

Both dongles hear the same echoes, so after lining the recordings up, every echo must have the same
phase in both. If it does, two dongles without a shared clock can measure the direction of an echo
once each has its own antenna. No ADS-B log is needed.

The recordings are lined up with the station's own data, which both hold. Needs numpy, and matplotlib
for the picture.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from dataclasses import dataclass

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import doppler as dop  # noqa: E402
import pilot_scan as ps  # noqa: E402

COARSE_S = 30           # length of the piece used to find the start
SEARCH_S = 2            # after that, follow jumps of up to this much
BLOCK_S = 4             # one timing measurement per block
MIN_QUALITY = 8.0       # correlation peak over its usual level; chance gives about 4 to 5
JUMP_S = 20e-6          # blocks whose timing differs by more than this hold lost samples
WINDOW_S = 0.5
STRONG_DB = 13.0        # echo above the background, in both recordings
GROUP_S, GROUP_HZ = 5.0, 20.0
MIN_CELLS = 5           # cells in a group
MIN_GROUPS = 20
LIMIT_DEG = 10.0


# ------------------------------------------------------------------------- timing

def correlate(a: np.ndarray, b: np.ndarray) -> tuple[int, float]:
    """Where a fits best in b (samples, negative if a starts first), and how clearly."""
    n = 1 << (a.size + b.size - 1).bit_length()
    c = np.fft.irfft(np.fft.rfft(b, n) * np.fft.rfft(a, n).conj(), n)
    k = int(c.argmax())
    return (k if k < b.size else k - n), float(c[k] / (1.4826 * np.median(np.abs(c)) + 1e-30))


def fine_delay(a: np.ndarray, b: np.ndarray, fs: int) -> float:
    """Delay of b after a in seconds, well below one sample, from the slope of phase against frequency."""
    win = np.hanning(a.size)
    cross = np.fft.rfft(b * win) * np.fft.rfft(a * win).conj()
    f = np.fft.rfftfreq(a.size, 1 / fs)
    use = (f > 100) & (f < 0.35 * fs)
    f, cross = f[use], cross[use]
    delay = 0.0
    for _ in range(3):      # the delay is the slope through 0 Hz, since each pilot is at phase 0
        turned = cross * np.exp(2j * np.pi * f * delay)
        delay -= float((f * turned.imag).sum() / (f * f * np.abs(turned)).sum() / (2 * np.pi))
    return delay


@dataclass
class Timing:
    times: np.ndarray       # middle of each block, seconds into recording a
    delay: np.ndarray       # the same moment is this much later in recording b
    good: np.ndarray        # blocks that could be lined up, without lost samples next to them
    rate: float = 0.0       # the steady part of the change, from clocks running at different rates

    def at(self, t: float) -> float | None:
        """None where the timing is not trusted."""
        i = int(np.clip(round((t - self.times[0]) / BLOCK_S), 0, self.times.size - 1))
        if not self.good[i]:
            return None
        return float(self.delay[i] + self.rate * (t - self.times[i]))   # never across a jump

    @property
    def steps(self) -> np.ndarray:
        """Change of the delay from each good block to the next, where both are good."""
        return np.diff(self.delay)[self.good[1:] & self.good[:-1]]


def line_up(a: np.ndarray, b: np.ndarray, fs: int, guess_s: float) -> Timing:
    """a and b are the in-phase parts, which hold the station's data. guess_s is where a's start should
    be in b, from the computer's clock."""
    n, guess = COARSE_S * fs, round(guess_s * fs)
    first = max(0, -guess)                                      # where both have started
    lo = max(0, first + guess - n)
    k, quality = correlate(a[first:first + n], b[lo:lo + 3 * n])
    if quality < MIN_QUALITY:
        raise ps.ScanError("The two recordings do not hold the same signal at the same time. Check that they are "
                           "the same channel and were running together.")
    shift = lo + k - first
    block, m = BLOCK_S * fs, SEARCH_S * fs
    times, delay, good = [], [], []
    for s in range(0, a.size - block + 1, block):
        piece = a[s:s + block]
        lo = max(0, s + shift - m)
        around = b[lo:max(lo, s + shift + block + m)]
        ok = around.size >= block
        if ok:
            k, quality = correlate(piece, around)
            ok = quality >= MIN_QUALITY and 0 <= lo + k and lo + k + block <= b.size
        if ok:
            shift = lo + k - s
            d = shift / fs + fine_delay(piece, b[s + shift:s + shift + block], fs)
        times.append((s + block / 2) / fs)
        delay.append(d if ok else math.nan)
        good.append(ok)
    t, d, g = np.array(times), np.array(delay), np.array(good)
    if g.sum() < 5:
        raise ps.ScanError("The recordings overlap for too short a time to compare.")
    jump = np.abs(np.diff(d)) > JUMP_S                          # NaN compares as False
    clean = g.copy()
    clean[:-1] &= ~jump
    clean[1:] &= ~jump
    if clean.sum() < 5:
        raise ps.ScanError("Too many samples were lost to line the recordings up. Close other programs and "
                           "plug the dongles into separate USB ports.")
    timing = Timing(t, d, clean)
    if timing.steps.size:
        timing.rate = float(np.median(timing.steps)) / BLOCK_S
    return timing


# ------------------------------------------------------------------------- echoes

@dataclass
class Echoes:
    times: np.ndarray       # one entry per group of cells from one echo
    freqs: np.ndarray
    phase_deg: np.ndarray   # recording b minus recording a
    expect_deg: np.ndarray  # scatter that the background noise alone would give


@dataclass
class Spectra:
    """Matching spectra of the quiet part of both recordings: one row per window, one column per frequency."""
    times: np.ndarray
    freqs: np.ndarray       # only positive ones. Approaching and receding echoes look alike here
    a: np.ndarray
    b: np.ndarray
    ratio_a: np.ndarray     # power over the usual background at that frequency
    ratio_b: np.ndarray


def spectra(ya: np.ndarray, yb: np.ndarray, fs: int, timing: Timing, max_hz: float, slip_s: float = 0.0) -> Spectra:
    """ya and yb come from doppler.remove_pilot.

    Only the part a quarter cycle off the pilot is used. The station's data is nearly absent there; it is
    the same in both recordings, so anywhere else it would hide a phase error.
    slip_s deliberately misplaces b, to show what wrong timing gives."""
    n = round(WINDOW_S * fs)
    win = np.hanning(n)
    f = np.fft.rfftfreq(n, 1 / fs)
    keep = (f >= dop.MIN_DOPPLER_HZ) & (f <= max_hz)
    f = f[keep]
    qa, qb, when = [], [], []
    for s in range(0, ya.size - n + 1, n // 2):
        mid = (s + n / 2) / fs
        d = timing.at(mid)
        if d is None:
            continue
        k = round((d + slip_s) * fs)
        if s + k < 0 or s + k + n > yb.size:
            continue
        qa.append(np.fft.rfft(ya[s:s + n].imag * win)[keep])
        # What is left after moving by whole samples is a phase that grows with frequency.
        qb.append(np.fft.rfft(yb[s + k:s + k + n].imag * win)[keep] * np.exp(2j * np.pi * f * (d + slip_s - k / fs)))
        when.append(mid)
    if not when:
        raise ps.ScanError("No part of the recordings could be lined up well enough.")
    qa, qb = np.array(qa), np.array(qb)
    ra, rb = (np.abs(q) ** 2 / (np.median(np.abs(q) ** 2, axis=0) / math.log(2) + 1e-30) for q in (qa, qb))
    return Spectra(np.array(when), f, qa, qb, ra, rb)


def echo_phases(ya: np.ndarray, yb: np.ndarray, fs: int, timing: Timing, max_hz: float,
                slip_s: float = 0.0) -> Echoes:
    """Phase of each strong echo in b against a, whatever it came from."""
    sp = spectra(ya, yb, fs, timing, max_hz, slip_s)
    when, f, qa, qb, ra, rb = sp.times, sp.freqs, sp.a, sp.b, sp.ratio_a, sp.ratio_b
    strong = np.minimum(ra, rb) >= 10 ** (STRONG_DB / 10)
    i, j = np.nonzero(strong)
    group = np.stack([when[i] // GROUP_S, f[j] // GROUP_HZ], axis=1)
    _, which = np.unique(group, axis=0, return_inverse=True)
    which = which.ravel()
    out = []
    for g in range(which.max() + 1 if which.size else 0):
        c = which == g
        if c.sum() < MIN_CELLS:
            continue
        ii, jj = i[c], j[c]
        cross = (qb[ii, jj] * qa[ii, jj].conj()).sum()
        # Each cell's phase scatters by sqrt((1/SNR a + 1/SNR b) / 2). Overlapping windows and
        # neighbouring bins repeat each other, so about a third of the cells are independent.
        snr = 2 / (1 / ra[ii, jj] + 1 / rb[ii, jj])
        expect = math.degrees(math.sqrt(1 / snr.sum() * 3))
        out.append((when[ii].mean(), np.average(f[jj], weights=ra[ii, jj]), math.degrees(np.angle(cross)), expect))
    return Echoes(*(np.array(out).T if out else np.empty((4, 0))))


def spread(phase_deg: np.ndarray) -> tuple[float, float]:
    """Mean direction and root mean square distance from it, in degrees."""
    z = np.exp(1j * np.radians(phase_deg))
    mid = np.angle(z.mean())
    return math.degrees(mid), math.degrees(math.sqrt(np.mean(np.angle(z * np.exp(-1j * mid)) ** 2)))


# ------------------------------------------------------------------------- report

def draw(e: Echoes, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained", facecolor="white")
    ax.axhspan(-LIMIT_DEG, LIMIT_DEG, color="#9ec5f4", alpha=0.35, lw=0)
    ax.plot(e.freqs, e.phase_deg, "o", ms=4, color="#257de0", alpha=0.6, mew=0)
    ax.set(ylim=(-180, 180), yticks=range(-180, 181, 45), xlabel="Doppler shift, either way (Hz)",
           ylabel="Phase, second dongle minus first (degrees)")
    ax.set_title(f"Each dot is one echo over {GROUP_S:g} s. The band is ±{LIMIT_DEG:g}°", loc="left", fontsize=11)
    ax.grid(axis="y", color="#e5e5e5", lw=0.8)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def load(path: str) -> tuple[np.ndarray, dict]:
    with open(dop.meta_path(path)) as f:
        meta = json.load(f)
    fs = meta["fs"]
    x = np.fromfile(path, np.complex64)[fs:]                    # the first second holds start-up noise
    if x.size < (COARSE_S + 10) * fs:
        raise ps.ScanError(f"{path} is too short to compare.")
    return x, meta


def beside_pilot(x: np.ndarray, fs: int) -> np.ndarray:
    return dop.remove_pilot(x, fs, dop.track_pilot(x, fs))


def match(xa: np.ndarray, xb: np.ndarray, fs: int, guess_s: float) -> tuple[np.ndarray, np.ndarray, Timing, int]:
    """Remove the pilot from both and line them up. Also returns how many samples were cut off b's start.

    remove_pilot averages the pilot over fixed steps from the start of a recording. When a close aircraft
    makes the pilot waver, steps at different moments give different answers, up to 25 degrees apart.
    So b is cut to make its steps fall where a's do."""
    ya, yb = beside_pilot(xa, fs), beside_pilot(xb, fs)
    timing = line_up(ya.real, yb.real, fs, guess_s)
    cut = round(float(np.median(timing.delay[timing.good])) * fs) % fs
    if cut:
        yb = beside_pilot(xb[cut:], fs)
        timing = line_up(ya.real, yb.real, fs, guess_s - cut / fs)
    return ya, yb, timing, cut


def compare(a: argparse.Namespace) -> int:
    (xa, ma), (xb, mb) = load(a.first), load(a.second)
    if (ma["channel"], ma["fs"]) != (mb["channel"], mb["fs"]):
        raise ps.ScanError("The recordings are of different channels or sample rates.")
    fs = ma["fs"]
    ya, yb, timing, cut = match(xa, xb, fs, ma["start_utc"] - mb["start_utc"])
    t, d, g = timing.times, timing.delay, timing.good
    steps, rate = timing.steps, timing.rate
    offset = d[g][0] - t[g][0] * rate + cut / fs
    print(f"Lined up {g.sum() * BLOCK_S / 60:.1f} of {t.size * BLOCK_S / 60:.1f} minutes. The {'second' if offset >= 0 else 'first'} "
          f"recording started {abs(offset):.3f} s earlier.")
    print(f"The dongles' clocks differ by {abs(rate) * 1e6:.2f} parts per million. Timing repeats to "
          f"{1e6 * 1.4826 * np.median(np.abs(steps - np.median(steps))) / math.sqrt(2):.1f} microseconds from block to block.")
    lost = int((np.abs(np.diff(d)) > JUMP_S).sum())
    if lost:
        print(f"Lost samples found in {lost} place{'s' * (lost > 1)}, left out.")

    e = echo_phases(ya, yb, fs, timing, a.max_hz)
    if e.times.size < MIN_GROUPS:
        print(f"\nOnly {e.times.size} strong echoes, which is too few to judge. Record again in busier traffic.")
        return 2
    mid, rms = spread(e.phase_deg)
    off = np.abs(np.angle(np.exp(1j * np.radians(e.phase_deg - mid)), deg=True))
    print(f"\n{e.times.size} strong echoes, each averaged over {GROUP_S:g} s.")
    print(f"{'Doppler':>12}{'echoes':>8}{'mean phase':>12}{'spread':>8}")
    edges = [15, 50, 100, 150, 200, 300, 500, 700]
    for lo, hi in zip(edges, edges[1:]):
        c = (e.freqs >= lo) & (e.freqs < hi)
        if c.sum() >= 3:
            m, s = spread(e.phase_deg[c])
            print(f"{lo:>5}-{hi:<3} Hz{c.sum():>8}{m:>11.1f}°{s:>7.1f}°")
    print(f"All: mean {mid:.1f}° (0 is ideal on one antenna), spread {rms:.1f}°. Background noise can explain up to about "
          f"{math.sqrt(np.mean(e.expect_deg ** 2)):.1f}°.")
    print(f"{100 * np.mean(off <= LIMIT_DEG):.0f}% of echoes are within {LIMIT_DEG:g}° of the mean.")
    wrong = echo_phases(ya, yb, fs, timing, a.max_hz, slip_s=0.005)
    if wrong.times.size >= MIN_GROUPS:
        print(f"Check: with the timing made wrong by 5 ms on purpose, the spread is {spread(wrong.phase_deg)[1]:.0f}°.")
    passed = rms <= LIMIT_DEG
    print(f"\n{'PASS' if passed else 'FAIL'}: the spread is {'within' if passed else 'more than'} {LIMIT_DEG:g}°."
          + (" Two dongles without a shared clock agree on phase." if passed else ""))
    path = os.path.splitext(a.first)[0] + "-phase.png"
    draw(e, path)
    print(f"Saved {path}")
    return 0 if passed else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("first", help="the first dongle's .c64 file")
    ap.add_argument("second", help="the second dongle's .c64 file")
    ap.add_argument("--max-hz", type=float, default=300.0, help="largest Doppler shift used (default: 300)")
    a = ap.parse_args(argv)
    if not 50 <= a.max_hz <= 700:
        ap.error("--max-hz must be 50 to 700")
    try:
        return compare(a)
    except (ps.ScanError, OSError) as e:
        print(f"\n{e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
