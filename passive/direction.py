"""Find the direction of aircraft echoes with two panels side by side, and check it against ADS-B.

    python passive/direction.py recordings/left/NAME.c64 recordings/right/NAME.c64 \\
        --config adsb/config.toml --positions adsb_log/positions-DATE.csv

Left and right are as seen from behind the panels, looking the way they face. config.toml needs a
[panels] section, as in config.example.toml.

An echo from the right reaches the right panel first. That shows as a phase difference, which gives the
angle from straight ahead. ADS-B says which echo to look at, and is the answer key. A constant phase
and small errors in spacing and heading are fitted, always to other aircraft than the one being scored.
"""

from __future__ import annotations

import argparse
import math
import os
import sys
import tomllib
from dataclasses import dataclass
from datetime import datetime

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare as cmp  # noqa: E402
import doppler as dop  # noqa: E402
import pilot_scan as ps  # noqa: E402

GROUP_S = 5.0           # one direction per this many seconds
STRONG_DB = 10.0        # echo above the background, in both recordings
NEAR_BINS = 2           # how far from the predicted Doppler to look, in steps of 2 Hz
MIN_WINDOWS = 5         # half-second windows with a strong echo, for one direction
MIN_PASSES = 10
LIMIT_DEG = 10.0
CHANCE = 0.01
HEADING_ERR_DEG, SPACING_ERR = 5.0, 0.05        # how wrong the measured heading and spacing may well be
PHASE_ERR_RAD = math.radians(20)                # typical error of one direction's phase, reflections included


# ------------------------------------------------------------------------ measure

@dataclass
class Pass:
    track: dop.Track
    times: np.ndarray       # one entry per group
    phase: np.ndarray       # right minus left, radians
    az: np.ndarray          # from ADS-B, radians from north
    cos_el: np.ndarray


def measure(sp: cmp.Spectra, tracks: list[dop.Track], matched: list[bool], max_range_m: float) -> list[Pass]:
    """Phase difference along each aircraft's predicted Doppler curve, where its echo is strong.

    Give it only the aircraft to measure in `matched`. Something strong lies near almost any curve for a few
    seconds, so a curve that does not match as a whole would bring in echoes of something else."""
    strong = np.minimum(sp.ratio_a, sp.ratio_b) >= 10 ** (STRONG_DB / 10)
    df = sp.freqs[1] - sp.freqs[0]
    curves = [np.interp(sp.times, t.times, t.doppler, left=np.nan, right=np.nan) for t in tracks]
    out = []
    for tr, want, match in zip(tracks, curves, matched):
        if not match or tr.range_m.min() > max_range_m:
            continue
        ok = np.abs(want) >= dop.MIN_DOPPLER_HZ
        ok &= (np.abs(want) <= sp.freqs[-1]) & (np.interp(sp.times, tr.times, tr.range_m) <= max_range_m)
        for other, curve in zip(tracks, curves):
            if other.hex != tr.hex:         # the sign is unknown, so mirror images overlap too
                ok &= ~(np.abs(np.abs(curve) - np.abs(want)) <= dop.OVERLAP_HZ)
        rows = np.nonzero(ok)[0]
        if not rows.size:
            continue
        mid = np.rint((np.abs(want[rows]) - sp.freqs[0]) / df).astype(int)
        cols = np.clip(mid[:, None] + np.arange(-NEAR_BINS, NEAR_BINS + 1), 0, sp.freqs.size - 1)
        r = rows[:, None]
        cross = np.where(strong[r, cols], sp.b[r, cols] * sp.a[r, cols].conj(), 0)
        # In the quiet part, a receding echo's phase runs backwards, so turn its difference round.
        cross = np.where(want[rows, None] < 0, cross.conj(), cross)
        # Divide by the power, so that the few strongest cells do not decide alone.
        cross = (cross / (np.abs(cross) + 1e-30)).sum(axis=1)
        count = strong[r, cols].sum(axis=1)
        east, north = (np.interp(sp.times[rows], tr.times, fn(np.radians(tr.az_deg))) for fn in (np.sin, np.cos))
        cos_el = np.interp(sp.times[rows], tr.times,
                           np.sqrt(1 - np.clip(tr.height_m / tr.range_m, -1, 1) ** 2))
        groups = []
        slot = sp.times[rows] // GROUP_S
        for g in np.unique(slot):
            c = (slot == g) & (count > 0)
            if c.sum() >= MIN_WINDOWS:
                w = count[c]
                groups.append((np.average(sp.times[rows][c], weights=w), np.angle(cross[c].sum()),
                               math.atan2(np.average(east[c], weights=w), np.average(north[c], weights=w)),
                               np.average(cos_el[c], weights=w)))
        if groups:
            out.append(Pass(tr, *np.array(groups).T))
    return out


# ---------------------------------------------------------------------- calibrate

@dataclass
class Setup:
    face: float             # radians from north
    turns: float            # spacing in wavelengths
    offset: float = 0.0     # constant phase, radians

    def sine(self, p: Pass, face: float | None = None) -> np.ndarray:
        """Sine of the angle from straight ahead toward the right, height included."""
        return p.cos_el * np.sin(p.az - (self.face if face is None else face))

    def measured(self, p: Pass) -> np.ndarray:
        """The same, from the phase. Limited to -1..1, where noise can push it out."""
        turned = np.angle(np.exp(1j * (p.phase - self.offset)))
        return np.clip(turned / (2 * np.pi * self.turns), -1, 1)


def calibrate(passes: list[Pass], start: Setup, sign: int = 1) -> tuple[Setup, float]:
    """Best constant phase, heading and spacing. Heading and spacing are held near their measured values.
    Every pass counts the same, however long. Returns the setup and how well it fits (higher is better)."""
    weight = np.concatenate([np.full(p.phase.size, 1 / p.phase.size) for p in passes]) / PHASE_ERR_RAD ** 2
    phase = np.concatenate([p.phase for p in passes])
    best, best_fit = start, -math.inf
    for turn in np.radians(np.arange(-15, 15.1, 1)):
        sine = np.concatenate([start.sine(p, start.face + turn) for p in passes])
        for scale in np.arange(0.85, 1.151, 0.025):
            z = (weight * np.exp(1j * (phase - sign * 2 * np.pi * start.turns * scale * sine))).sum()
            fit = abs(z) - 0.5 * (math.degrees(turn) / HEADING_ERR_DEG) ** 2 - 0.5 * ((scale - 1) / SPACING_ERR) ** 2
            if fit > best_fit:
                best, best_fit = Setup(start.face + turn, start.turns * scale, float(np.angle(z))), fit
    return best, float(best_fit)


# -------------------------------------------------------------------------- score

@dataclass
class Result:
    true_deg: list[np.ndarray]      # one array per pass
    found_deg: list[np.ndarray]
    error_deg: np.ndarray           # median for each pass
    other_deg: np.ndarray           # [pass, other]: the same against another aircraft's directions
    chance: float                   # share of random pairings that do at least as well


def score(passes: list[Pass], start: Setup) -> Result:
    """Every pass is scored with a calibration from the other half of the aircraft."""
    half = {h: i % 2 for i, h in enumerate(dict.fromkeys(p.track.hex for p in passes))}
    setups = [calibrate([p for p in passes if half[p.track.hex] != k], start)[0] for k in (0, 1)]
    true, found = [], []
    for p in passes:
        s = setups[half[p.track.hex]]
        true.append(np.degrees(np.arcsin(np.clip(s.sine(p), -1, 1))))
        found.append(np.degrees(np.arcsin(s.measured(p))))
    typical = np.array([np.median(t) for t in true])
    other = np.array([[np.median(np.abs(f - (t if i == j else typical[j]))) for j in range(len(passes))]
                      for i, (f, t) in enumerate(zip(found, true))])
    error = np.diag(other).copy()
    rng = np.random.default_rng(0)
    n = len(passes)
    hits = sum(np.median(other[np.arange(n), rng.permutation(n)]) <= np.median(error) for _ in range(2000))
    return Result(true, found, error, other, (hits + 1) / 2001)


# ------------------------------------------------------------------------- report

def draw(r: Result, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 7), layout="constrained", facecolor="white")
    line = np.array([-90, 90])
    ax.fill_between(line, line - LIMIT_DEG, line + LIMIT_DEG, color="#9ec5f4", alpha=0.35, lw=0)
    for t, f in zip(r.true_deg, r.found_deg):
        ax.plot(t, f, "-o", ms=4, lw=0.8, color="#257de0", alpha=0.6, mew=0)
    ax.set(xlim=(-90, 90), ylim=(-90, 90), xticks=range(-90, 91, 30), yticks=range(-90, 91, 30),
           xlabel="Direction from ADS-B (degrees, right is positive)", ylabel="Direction from the two panels (degrees)")
    ax.set_title(f"Each line is one pass. The band is ±{LIMIT_DEG:g}°", loc="left", fontsize=11)
    ax.grid(color="#e5e5e5", lw=0.8)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def load_setup(config: str, pilot_hz: float) -> Setup:
    panels = dop.dl.load_config(config).get("panels", {})
    try:
        return Setup(math.radians(panels["face_az_deg"]), panels["spacing_cm"] / 100 * pilot_hz / dop.dl.C)
    except KeyError as e:
        raise ps.ScanError(f"{config} has no {e} under [panels]. See config.example.toml.")


def run(a: argparse.Namespace) -> int:
    (xl, ml), (xr, mr) = cmp.load(a.left), cmp.load(a.right)
    if (ml["channel"], ml["fs"]) != (mr["channel"], mr["fs"]):
        raise ps.ScanError("The recordings are of different channels or sample rates.")
    fs, start = ml["fs"], ml["start_utc"] + 1.0         # load drops the first second
    setup = load_setup(a.config, ml["pilot_hz"])
    if setup.turns > 0.55:
        print(f"The panels are {setup.turns:.2f} wavelengths apart. Beyond half a wavelength, directions far to one "
              "side also fit the other.")
    house, tower = dop.load_sites(a.config, ml["channel"], ml["pilot_hz"])
    tracks = dop.read_tracks(a.positions, house, tower, start, xl.size / fs, math.inf, dop.aircraft_types.load())
    if not tracks:
        raise ps.ScanError("The ADS-B log has no aircraft during the recording. File names use the UTC date.")
    yl, yr, timing, _ = cmp.match(xl, xr, fs, ml["start_utc"] - mr["start_utc"])
    print(f"Lined up {timing.good.sum() * cmp.BLOCK_S / 60:.1f} of {xl.size / fs / 60:.1f} minutes.")
    maps, _ = dop.doppler_maps(xl, fs, cmp.WINDOW_S, a.max_hz)
    scorers = [dop.Scorer(m, tracks) for m in maps]
    near = [t.range_m.min() <= a.max_range_km * 1000 for t in tracks]
    scores = [dop.best_score(scorers, t) if ok else None for t, ok in zip(tracks, near)]
    matched = [bool(s and s[1] >= dop.MATCH_SCORE) for s in scores]
    passes = measure(cmp.spectra(yl, yr, fs, timing, a.max_hz), tracks, matched, a.max_range_km * 1000)
    aircraft = len({p.track.hex for p in passes})
    print(f"{sum(matched)} of {sum(near)} passes within {a.max_range_km:g} km match in the left recording. {len(passes)} are strong "
          "enough to measure in both.")
    if aircraft < 4:
        print(f"Only {aircraft} aircraft gave a clear echo in both recordings. Record for longer in busy traffic.")
        return 2

    found, fit = calibrate(passes, setup)
    swapped = calibrate(passes, setup, -1)[1]
    r = score(passes, setup)
    print(f"Fitted: constant phase {math.degrees(found.offset):.0f}°, heading {math.degrees(found.face - setup.face):+.0f}° and "
          f"spacing {100 * (found.turns / setup.turns - 1):+.0f}% from what you measured.\n")
    print(f"Directions are from straight ahead, right is positive, in the middle of each pass. Error is the median over the pass.\n{'time':<10}{'aircraft':<16}{'range':>8}{'ADS-B':>8}{'panels':>8}{'error':>8}")
    for p, t, f, e in zip(passes, r.true_deg, r.found_deg, r.error_deg):
        i = t.size // 2
        when = datetime.fromtimestamp(start + p.times[i]).strftime("%H:%M:%S")
        rng = np.interp(p.times[i], p.track.times, p.track.range_m) / 1000
        print(f"{when:<10}{p.track.label:<16}{rng:>5.1f} km{t[i]:>7.0f}°{f[i]:>7.0f}°{e:>7.0f}°")
    n = len(passes)
    error = float(np.median(r.error_deg))
    wrong = float(np.median(r.other_deg[~np.eye(n, dtype=bool)]))
    print(f"\n{n} passes by {aircraft} aircraft. Median error {error:.0f}°, against {wrong:.0f}° when paired with the wrong "
          f"aircraft.\nRandom pairings do as well {100 * r.chance:.1f}% of the time.")
    path = os.path.splitext(a.left)[0] + "-direction.png"
    draw(r, path)
    print(f"Saved {path}")
    if swapped > fit + 5:
        print("\nLeft and right look swapped. Run it again with the two recordings the other way round.")
        return 1
    if n < MIN_PASSES:
        print(f"\nToo few passes to judge: {MIN_PASSES} are needed. Record for longer.")
        return 2
    passed = error < LIMIT_DEG and r.chance < CHANCE
    print(f"\n{'PASS: the panels measure direction.' if passed else 'FAIL: '}"
          + ("" if passed else f"the median error is {LIMIT_DEG:g}° or more." if error >= LIMIT_DEG else
             "the small error may be luck, because the aircraft were all in similar directions."))
    return 0 if passed else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("left", help="the left panel's .c64 file")
    ap.add_argument("right", help="the right panel's .c64 file")
    ap.add_argument("--config", required=True, help="config.toml with [site], [tv.CHANNEL] and [panels]")
    ap.add_argument("--positions", nargs="+", required=True, help="positions-*.csv files from departure_logger.py")
    ap.add_argument("--max-range-km", type=float, default=15.0, help="ignore aircraft farther than this (default: 15)")
    ap.add_argument("--max-hz", type=float, default=300.0, help="largest Doppler shift used (default: 300)")
    a = ap.parse_args(argv)
    if not 50 <= a.max_hz <= 700:
        ap.error("--max-hz must be 50 to 700")
    try:
        return run(a)
    except (ps.ScanError, OSError, tomllib.TOMLDecodeError) as e:
        print(f"\n{e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
