"""Record a TV pilot carrier and look for the Doppler-shifted echoes of aircraft beside it.

Two steps:

    python passive/doppler.py record --channel 29 --minutes 30
    python passive/doppler.py plot recordings/NAME.c64 --config adsb/config.toml \\
        --positions adsb_log/positions-2026-01-01.csv

``record`` keeps only a 4 kHz slice around the pilot (about 115 MB an hour), so long recordings are
fine. ``plot`` removes the station's direct signal and draws Doppler against time. Given the ADS-B
log, it also draws where each aircraft's echo should be and measures whether anything is there.

Receive only. Needs numpy, matplotlib (for ``plot``) and the ``rtl_sdr`` program.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import queue
import shutil
import subprocess
import sys
import threading
import time
import tomllib
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "adsb"))

import aircraft_types  # noqa: E402
import departure_logger as dl  # noqa: E402
import pilot_scan as ps  # noqa: E402

STAGES = (64, 4)                            # decimation: 1.024 MHz -> 16 kHz -> 4 kHz
FS_OUT = ps.FS // (STAGES[0] * STAGES[1])   # 4000 Hz
USABLE = 0.4                                # the filter passes up to this fraction of the sample rate
PILOT_LOST_DB = 20.0                        # the pilot normally stands 50 dB or more above the median
MIN_DOPPLER_HZ = 15.0                       # closer to the pilot than this, its own noise dominates
OVERLAP_HZ = 20.0                           # two aircraft predicted this close cannot be told apart
CELL_CAP = 8.0                              # no single cell counts for more than this times the background
QUIET_GAIN_DB = 3.0                         # worth leaving out the station's data if it lowers the noise this much
MATCH_SCORE = 5.0                           # an aircraft scoring at least this counts as a match


# -------------------------------------------------------------------------- record

class Decimator:
    """ps.decimate for a continuous stream: carries the filter's tail from chunk to chunk."""

    def __init__(self, factor: int, blocks: int = 16) -> None:
        self.factor, self.blocks = factor, blocks
        self.tail = np.zeros((blocks - 1) * factor, np.complex64)

    def __call__(self, x: np.ndarray) -> np.ndarray:
        x = np.concatenate([self.tail, x])
        self.tail = x[-self.tail.size:]
        return ps.decimate(x, self.factor, self.blocks).astype(np.complex64)


class PilotFilter:
    """Turns one-second blocks of raw dongle samples into 4 kHz samples centred on the pilot."""

    def __init__(self, offset_hz: float) -> None:
        # A whole number of Hz, so the shift repeats exactly every second.
        f = ps.TUNE_OFFSET_HZ - round(offset_hz)
        self.osc = np.exp(2j * np.pi * ((f * np.arange(ps.FS)) % ps.FS) / ps.FS).astype(np.complex64)
        self.stages = [Decimator(n) for n in STAGES]

    def __call__(self, raw: np.ndarray) -> np.ndarray:
        x = ((raw.astype(np.float32) - 127.5) / 127.5).view(np.complex64) * self.osc
        for stage in self.stages:
            x = stage(x)
        return x


def read_blocks(pipe, out: queue.Queue) -> None:
    """Move one-second blocks from the dongle to the queue, so that slow processing never stalls it."""
    while True:
        data = pipe.read(2 * ps.FS)
        out.put((time.time(), data))
        if len(data) < 2 * ps.FS:
            return


def record(a: argparse.Namespace) -> int:
    tool = shutil.which(a.rtl_sdr)
    if not tool:
        raise ps.ScanError("The rtl_sdr program is not installed. The README has the driver steps.")
    device, name = ps.choose_device(ps.list_devices(tool), a.device)

    print(f"Using device {device}: {name}. Checking channel {a.channel}.")
    raw, gain = ps.capture_without_overload(
        lambda g: ps.capture(tool, device, name, a.channel, 4, g, a.ppm), a.max_gain)
    probe = ps.analyse(raw, a.channel, gain)
    if probe.tone_db < ps.DETECT_DB:
        raise ps.ScanError(f"No pilot found on channel {a.channel}. Run pilot_scan.py to find one.")
    # One step below the scan's choice, so the signal can rise without clipping.
    gain = next((g for g in ps.GAINS if g < gain), gain)
    print(f"Pilot found {probe.offset_hz:+.0f} Hz from nominal, headroom {probe.headroom_db:.0f} dB. "
          f"Recording {a.minutes:g} minutes at {gain} dB gain. Ctrl-C stops early and keeps the data.")

    os.makedirs(a.dir, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    path = os.path.join(a.dir, f"ch{a.channel}-{stamp}.c64")
    pilot_hz = ps.pilot_hz(a.channel) + round(probe.offset_hz)
    meta = {"channel": a.channel, "pilot_hz": pilot_hz, "fs": FS_OUT, "gain_db": gain, "start_utc": None}

    cmd = [tool, "-d", str(device), "-f", str(round(ps.pilot_hz(a.channel) + ps.TUNE_OFFSET_HZ)),
           "-s", str(ps.FS), "-g", str(gain), "-p", str(a.ppm), "-"]
    filt = PilotFilter(probe.offset_hz)
    blocks: queue.Queue = queue.Queue()
    clipped, seconds, start, lag = 0.0, 0, math.inf, 0.0
    status = 0
    with open(path + ".log", "w+b") as log, open(path, "wb") as out:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log)
        threading.Thread(target=read_blocks, args=(proc.stdout, blocks), daemon=True).start()
        try:
            while seconds < a.minutes * 60:
                arrived, data = blocks.get(timeout=20)
                if len(data) < 2 * ps.FS:
                    raise queue.Empty
                block = np.frombuffer(data, np.uint8)
                filt(block).tofile(out)
                clipped += ps.clip_fraction(block)
                seconds += 1
                # The least delayed block gives the best estimate of when the first sample was taken.
                start = min(start, arrived - seconds)
                lag = arrived - seconds - start
                meta["start_utc"] = start
                if seconds == 1 or seconds % 60 == 0:
                    write_meta(path, meta)      # so that a crash leaves a usable recording
                    out.flush()
                    print(f"  {seconds / 60:.0f} min recorded", file=sys.stderr)
        except KeyboardInterrupt:
            print("\nStopped early.", file=sys.stderr)
        except queue.Empty:
            status = 1
            log.seek(0)
            print(f"\nThe dongle stopped after {seconds} s. rtl_sdr said:\n"
                  f"{log.read().decode(errors='replace').strip()}", file=sys.stderr)
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
    if not seconds:
        for f in (path, path + ".log"):
            os.remove(f)
        return 1
    write_meta(path, meta)
    if clipped / seconds > ps.CLIP_LIMIT:
        print("The signal overloaded the dongle. Record again with a lower --max-gain.")
    if lag > 0.5:
        print(f"About {lag:.1f} s of samples went missing, so later times are off by up to that much. "
              "Close other programs and record again.")
    print(f"Saved {seconds} s to {path}")
    return status


def meta_path(path: str) -> str:
    return os.path.splitext(path)[0] + ".json"


def write_meta(path: str, meta: dict) -> None:
    with open(meta_path(path), "w") as f:
        json.dump(meta, f, indent=1)


# ------------------------------------------------------------------------- process

def track_pilot(x: np.ndarray, fs: int) -> np.ndarray:
    """The pilot's frequency in each second. It moves with the temperature of the dongle: 0.5 ppm,
    or 300 Hz, is normal in the first half hour outdoors.

    No echo comes near the pilot's strength, so it is simply the strongest tone."""
    n = x.size // fs
    spec = np.abs(np.fft.fft(x[:n * fs].reshape(n, fs) * np.hanning(fs), axis=1))
    f = np.fft.fftfreq(fs, 1 / fs)
    spec[:, np.abs(f) > USABLE * fs] = 0
    k = spec.argmax(axis=1)
    i = np.arange(n)
    left, mid, right = spec[i, k - 1], spec[i, k], spec[i, (k + 1) % fs]
    lost = 20 * np.log10(mid / (np.median(spec, axis=1) + 1e-30) + 1e-30) < PILOT_LOST_DB
    if lost.any():
        raise ps.ScanError(f"The pilot disappeared for {lost.sum()} of {n} s, first at {lost.argmax()} s. "
                           "Check the antenna connection, or that the dongle did not drift too far.")
    return f[k] + 0.5 * (left - right) / np.minimum(left - 2 * mid + right, -1e-30)


def remove_pilot(x: np.ndarray, fs: int, freq: np.ndarray) -> np.ndarray:
    """Return what is left beside the pilot, relative to it. freq comes from track_pilot.

    The result is 0 where only the pilot exists; an echo 50 dB below the pilot has power -50 dB.
    Dividing by the pilot also cancels the dongle's frequency drift, which the echo shares."""
    n = freq.size
    t = np.arange(n * fs) / fs
    phase = 2 * np.pi * np.cumsum(np.interp(t, np.arange(n) + 0.5, freq)) / fs
    y = x[:n * fs] * np.exp(-1j * phase)
    step = fs // 10     # what remains varies slowly, so average it over 0.1 s
    ref = y.reshape(-1, step).mean(axis=1)
    tr = (np.arange(ref.size) + 0.5) * step / fs
    ref = np.interp(t, tr, ref.real) + 1j * np.interp(t, tr, ref.imag)
    level = np.median(np.abs(ref))
    return y * ref.conj() / np.maximum(np.abs(ref) ** 2, (0.1 * level) ** 2) - 1


@dataclass
class DopplerMap:
    times: np.ndarray       # seconds from the start of the recording, middle of each window
    freqs: np.ndarray       # Hz from the pilot; positive = path getting shorter
    ratio: np.ndarray       # [times, freqs] power over the usual background at that frequency
    floor_db: float         # background in one bin, relative to the pilot
    mirrored: bool = False  # an echo at +f also shows at -f


def doppler_maps(x: np.ndarray, fs: int, window_s: float, max_hz: float) -> tuple[list[DopplerMap], np.ndarray]:
    """Spectrum against time beside the pilot. Returns the maps and the pilot's frequency in each second.

    The first map is the plain spectrum. The second, if there is one, leaves out the station's own data.
    A station's data changes the strength of its pilot but hardly its phase, so nearly all of it is in
    phase with the pilot, while an echo is equally strong in phase and a quarter cycle off. Weighting
    each part by its own noise removes most of the data. The price is that approaching and receding
    look the same, because telling them apart takes both parts."""
    drift = track_pilot(x, fs)
    y = remove_pilot(x, fs, drift)
    nwin = int(round(window_s * fs))
    hop = nwin // 2
    win = np.hanning(nwin)
    starts = np.arange(0, y.size - nwin + 1, hop)
    f = np.fft.rfftfreq(nwin, 1 / fs)
    f = f[f <= max_hz]
    inph, quad = (np.empty((starts.size, f.size), np.complex64) for _ in range(2))
    for i, s in enumerate(starts):
        part = y[s:s + nwin]
        inph[i] = np.fft.rfft(part.real * win)[:f.size] / win.sum()
        quad[i] = np.fft.rfft(part.imag * win)[:f.size] / win.sum()
    times = (starts + nwin / 2) / fs
    freqs = np.concatenate([-f[:0:-1], f])
    side = np.abs(freqs) > MIN_DOPPLER_HZ
    span = max(int(round(10.0 / (hop / fs))), 1)        # average over 10 s

    def weigh(wi: np.ndarray, wq: np.ndarray) -> tuple[np.ndarray, float]:
        neg, pos = (np.abs((wi * inph + sign * 1j * wq * quad) * 2 / (wi + wq)) ** 2 for sign in (-1, 1))
        power = np.concatenate([neg[:, :0:-1], pos], axis=1)
        # Median to mean for noise power is ln 2.
        background = np.median(power, axis=0) / math.log(2) + 1e-30
        ratio = power / background
        # The noise level also changes over minutes, so level it out in time. An echo covers only a few
        # of the frequencies, which does not move the median.
        level = np.median(ratio[:, side], axis=1) / math.log(2)
        pad = np.pad(level, (span // 2, span - 1 - span // 2), mode="edge")
        ratio /= np.convolve(pad, np.ones(span) / span, mode="valid")[:, None]
        return ratio, 10 * math.log10(float(np.median(background[side])))

    same = np.ones(f.size)
    maps = [DopplerMap(times, freqs, *weigh(same, same))]
    quiet = weigh(*(1 / (np.median(np.abs(z) ** 2, axis=0) + 1e-30) for z in (inph, quad)))
    if maps[0].floor_db - quiet[1] >= QUIET_GAIN_DB:
        maps.append(DopplerMap(times, freqs, *quiet, mirrored=True))
    return maps, drift


# --------------------------------------------------------------------------- ADS-B

@dataclass
class Track:
    label: str
    times: np.ndarray       # seconds from the start of the recording
    doppler: np.ndarray     # predicted, Hz
    range_m: np.ndarray     # aircraft to receiver
    height_m: np.ndarray
    az_deg: np.ndarray      # true bearing of the aircraft from the receiver
    hex: str = ""


def read_tracks(paths: list[str], house: dl.Site, tower: dl.Site, start_utc: float,
                duration_s: float, max_range_m: float, types: dict[str, str] | None = None) -> list[Track]:
    """Predict the Doppler shift of every logged aircraft for the path tower -> aircraft -> house."""
    points = defaultdict(list)
    names: dict[str, str] = {}
    for path in paths:
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                # The log drops fractions of a second, so add the average loss.
                t = datetime.fromisoformat(row["utc"]).timestamp() + 0.5 - start_utc
                if not 0 <= t <= duration_s or not row["gs_kt"] or not row["track_deg"]:
                    continue
                args = (float(row["lat"]), float(row["lon"]), float(row["alt_ft"]) * dl.FT,
                        float(row["gs_kt"]), float(row["track_deg"]), float(row["vrate_fpm"] or 0))
                rx, tx = dl.geometry(house, *args), dl.geometry(tower, *args)
                if rx.range_m > max_range_m:
                    continue
                shift = -(rx.range_rate_mps + tx.range_rate_mps) * house.fc_hz / dl.C
                points[row["hex"]].append((t, shift, rx.range_m, rx.height_m, rx.az_deg))
                actype = row["type"] or (types or {}).get(row["hex"].lower(), "")
                names[row["hex"]] = f"{row['flight'] or row['hex']} {actype}".strip()
    tracks = []
    for hexid, pts in points.items():
        pts.sort()
        arr = np.array(pts)
        # A gap of more than 15 s is a separate pass.
        for part in np.split(arr, np.nonzero(np.diff(arr[:, 0]) > 15)[0] + 1):
            _, first = np.unique(part[:, 0], return_index=True)
            part = part[first]
            if part[-1, 0] - part[0, 0] >= 5:
                tracks.append(Track(names[hexid], *part.T, hexid))
    return sorted(tracks, key=lambda tr: tr.times[0])


class Scorer:
    """Measures whether a map holds an echo where a track says it should be. tracks is every logged
    aircraft, including those too far away to be of interest."""

    def __init__(self, m: DopplerMap, tracks: list[Track]) -> None:
        self.m, self.tracks = m, tracks
        # Strongest cell within +-2 bins, to allow for timing and position errors.
        # Capped, so that a few strong cells from something else cannot make a match by themselves.
        padded = np.pad(np.minimum(m.ratio, CELL_CAP), ((0, 0), (2, 2)))
        self.near = np.max([padded[:, i:i + m.freqs.size] for i in range(5)], axis=0)
        self.taken = np.zeros(m.ratio.shape, bool)      # where some logged aircraft's echo may be
        for tr in tracks:
            rows = np.nonzero((m.times >= tr.times[0]) & (m.times <= tr.times[-1]))[0]
            for f in self._images(np.interp(m.times[rows], tr.times, tr.doppler)):
                self.taken[rows] |= np.abs(m.freqs[None] - f[:, None]) <= OVERLAP_HZ

    def _images(self, f: np.ndarray) -> list[np.ndarray]:
        return [f, -f] if self.m.mirrored else [f]

    def score(self, tr: Track) -> tuple[float, float] | None:
        """Average power along the predicted curve, and how unusual that is.

        Uses only the part within twice the closest range, because an echo fades quickly beyond it,
        and only where none of the other aircraft should have nearly the same Doppler shift.

        The same curve is moved to other times and frequencies in the recording, away from the logged
        aircraft, to learn what chance gives. Returns (dB above that, score in standard deviations),
        or None if too little is left."""
        m, n = self.m, self.m.times.size
        sel = np.nonzero((m.times >= tr.times[0]) & (m.times <= tr.times[-1]))[0]
        sel = sel[np.interp(m.times[sel], tr.times, tr.range_m) <= 2 * tr.range_m.min()]
        want = np.interp(m.times[sel], tr.times, tr.doppler)
        alone = np.ones(sel.size, bool)
        for o in self.tracks:
            if o.hex != tr.hex:
                for f in self._images(np.interp(m.times[sel], o.times, o.doppler, left=np.inf, right=np.inf)):
                    alone &= np.abs(f - want) > OVERLAP_HZ
        sel, want = sel[alone], want[alone]
        df = m.freqs[1] - m.freqs[0]

        def cells(dt: int, shift_hz: float) -> tuple[np.ndarray, np.ndarray]:
            f = want + shift_hz
            ok = (np.abs(f) >= MIN_DOPPLER_HZ) & (np.abs(f) <= m.freqs[-1])
            return (sel[ok] + dt) % n, np.rint((f[ok] - m.freqs[0]) / df).astype(int)

        curve = self.near[cells(0, 0.0)]
        if curve.size < 10:
            return None
        step = max(int(sel[-1] - sel[0]) // 2, 1)
        means, sizes = [], []
        for dt in range(0, n, max(step, n // 60)):
            for shift in (-90, -60, -30, 0, 30, 60, 90):
                if shift or step <= dt <= n - step:
                    at = cells(dt, shift)
                    free = self.near[at][~self.taken[at]]
                    if free.size >= max(10, curve.size / 2):
                        means.append(free.mean())
                        sizes.append(free.size)
        if len(means) < 20:
            return None
        mid = float(np.median(means))
        # A shorter average scatters more, so scale each one to the length of the real curve.
        off = np.abs(np.array(means) - mid) * np.sqrt(np.minimum(np.array(sizes) / curve.size, 1))
        value = float(curve.mean())
        return 10 * math.log10(value / mid), (value - mid) / (1.4826 * float(np.median(off)) + 1e-12)


def best_score(scorers: list[Scorer], tr: Track) -> tuple[float, float] | None:
    """The plain map suits strong echoes and crowded skies, the quiet one faint echoes. Take the better."""
    return max((s for s in (sc.score(tr) for sc in scorers) if s), key=lambda s: s[1], default=None)


# ---------------------------------------------------------------------------- plot

INK, MUTED = "#191919", "#666666"
RAMP = ("#ffffff", "#9ec5f4", "#257de0", "#0d366b")      # one hue, light to dark


def draw(maps: list[DopplerMap], tracks: list[Track], channel: int, start_utc: float,
         t0: float, t1: float, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.ticker import FuncFormatter

    rows = len(maps) + bool(tracks)
    fig, axes = plt.subplots(rows, 1, figsize=(13, 4.2 * rows), sharex=True, sharey=True, squeeze=False,
                             layout="constrained", facecolor="white")
    axes = axes[:, 0]
    for ax, m in zip(axes, maps):
        sel = (m.times >= t0) & (m.times <= t1)
        db = 10 * np.log10(np.maximum(m.ratio[sel], 1e-3))
        df = m.freqs[1] - m.freqs[0]
        im = ax.imshow(db.T, origin="lower", aspect="auto", vmin=3, vmax=18,
                       cmap=LinearSegmentedColormap.from_list("echo", RAMP),
                       extent=(m.times[sel][0], m.times[sel][-1], m.freqs[0] - df / 2, m.freqs[-1] + df / 2))
        ax.set_title("The same without the station's own data (each echo also shows mirrored)" if m.mirrored
                     else f"Received beside the channel {channel} pilot", loc="left", color=INK, fontsize=11)
    bar = fig.colorbar(im, ax=axes[:len(maps)], pad=0.01, aspect=30 * len(maps))
    bar.set_label("dB above background", color=MUTED)
    bar.outline.set_visible(False)
    bar.ax.tick_params(colors=MUTED)
    if tracks:
        ax = axes[-1]
        ax.set_title("Where ADS-B says echoes should be", loc="left", color=INK, fontsize=11)
        for tr in tracks:
            if tr.times[-1] < t0 or tr.times[0] > t1:
                continue
            ax.plot(tr.times, tr.doppler, color=RAMP[2], lw=2)
            i = int(tr.range_m.argmin())
            if t0 <= tr.times[i] <= t1:
                ax.plot(tr.times[i], tr.doppler[i], "o", ms=8, color=RAMP[2], mec="white", mew=2)
                ax.annotate(f"{tr.label}\n{tr.range_m[i] / 1000:.1f} km away", (tr.times[i], tr.doppler[i]),
                            xytext=(8, 6), textcoords="offset points", color=INK, fontsize=8, annotation_clip=True)
    for ax in axes:
        ax.set_ylabel("Doppler shift (Hz)", color=MUTED)
        ax.tick_params(colors=MUTED, length=0)
        ax.grid(axis="y", color="#e5e5e5", lw=0.8)
        ax.set_axisbelow(True)
        for s in ax.spines.values():
            s.set_visible(False)
    axes[0].set_xlim(t0, t1)
    axes[0].set_ylim(m.freqs[0], m.freqs[-1])
    axes[-1].xaxis.set_major_formatter(FuncFormatter(
        lambda t, _: datetime.fromtimestamp(start_utc + t).strftime("%H:%M:%S")))
    axes[-1].set_xlabel("Local time", color=MUTED)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def load_sites(config: str, channel: int, pilot_hz: float) -> tuple[dl.Site, dl.Site]:
    cfg = dl.load_config(config)
    try:
        h, t = cfg["site"], cfg["tv"][str(channel)]
        house = dl.Site(h["lat"], h["lon"], h["alt_hae_m"], 0, 0, 0, pilot_hz)
        tower = dl.Site(t["lat"], t["lon"], t["alt_hae_m"], 0, 0, 0, pilot_hz)
    except KeyError as e:
        raise ps.ScanError(f"{config} has no {e} entry. It needs [site] and [tv.{channel}] sections, "
                           "as in config.example.toml.")
    return house, tower


def plot(a: argparse.Namespace) -> int:
    if bool(a.config) != bool(a.positions):
        raise ps.ScanError("--config and --positions go together.")
    with open(meta_path(a.recording)) as f:
        meta = json.load(f)
    x = np.fromfile(a.recording, np.complex64)[meta["fs"]:]     # the first second holds start-up noise
    start = meta["start_utc"] + 1.0
    duration = x.size / meta["fs"]
    if duration < 10:
        raise ps.ScanError("The recording is too short to plot.")
    maps, drift = doppler_maps(x, meta["fs"], a.window, a.max_hz)
    print(f"{duration / 60:.1f} minutes. Background in one {a.window:g} s window: "
          f"{maps[0].floor_db:.0f} dB relative to the pilot.")
    if len(maps) > 1:
        print(f"Leaving out the station's own data lowers that to {maps[1].floor_db:.0f} dB.")
    print(f"The dongle's frequency drifted over a {np.ptp(drift):.0f} Hz range, which has been corrected.")
    room = USABLE * meta["fs"] - float(np.abs(drift).max())
    if room < a.max_hz:
        print(f"That leaves Doppler shifts beyond {max(room, 0):.0f} Hz partly outside the recording. Let the "
              "dongle run for 20 minutes before the next one.")

    tracks: list[Track] = []
    if a.config:
        house, tower = load_sites(a.config, meta["channel"], meta["pilot_hz"])
        logged = read_tracks(a.positions, house, tower, start, duration, math.inf, aircraft_types.load())
        tracks = [t for t in logged if t.range_m.min() <= a.max_range_km * 1000]
        print(f"\n{len(tracks)} aircraft passes within {a.max_range_km:g} km in the ADS-B log.")
        if tracks:
            print(f"{'closest at':<11}{'aircraft':<16}{'range':>8}{'bearing':>9}{'height':>9}{'echo':>9}{'score':>7}")
        matches = 0
        scorers = [Scorer(m, logged) for m in maps] if tracks else []
        for tr in tracks:
            i = int(tr.range_m.argmin())
            s = best_score(scorers, tr)
            when = datetime.fromtimestamp(start + tr.times[i]).strftime("%H:%M:%S")
            text = f"{s[0]:>+6.1f} dB{s[1]:>7.1f}" if s else f"{'-':>9}{'-':>7}"
            hit = bool(s and s[1] >= MATCH_SCORE)
            matches += hit
            print(f"{when:<11}{tr.label:<16}{tr.range_m[i] / 1000:>5.1f} km{tr.az_deg[i]:>8.0f}°{tr.height_m[i]:>7.0f} m{text}"
                  f"{'  MATCH' if hit else ''}")
        if tracks:
            print(f"\n{matches} of {len(tracks)} passes match. Echo is the average along the predicted curve, "
                  "above what the same curve finds elsewhere\nin the recording. Score is that in "
                  f"standard deviations; {MATCH_SCORE:g} or more is unlikely to be chance.\n"
                  "Moments when another aircraft should have the same Doppler are left out; - means too few remain.")

    base = os.path.splitext(a.recording)[0]
    page = a.page_minutes * 60
    pages = max(1, math.ceil((duration - 5) / page))
    for i in range(pages):
        path = f"{base}-{i + 1:02d}.png"
        draw(maps, tracks, meta["channel"], start, i * page, min((i + 1) * page, duration), path)
        print(f"Saved {path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    r = sub.add_parser("record", help="record a pilot with the dongle")
    r.add_argument("--channel", type=int, required=True, choices=range(2, 37), metavar="2-36", help="RF channel")
    r.add_argument("--minutes", type=float, default=30.0, help="default: 30")
    r.add_argument("--device", type=int, help="dongle index from pilot_scan.py --list")
    r.add_argument("--max-gain", type=float, default=40.2, help="gain to start from, in dB (default: 40.2)")
    r.add_argument("--ppm", type=int, default=0, help="frequency correction (default: 0)")
    r.add_argument("--dir", default="recordings", help="output folder (default: recordings)")
    r.add_argument("--rtl-sdr", default="rtl_sdr", help="path of the rtl_sdr program")
    p = sub.add_parser("plot", help="draw a recording and compare it with ADS-B")
    p.add_argument("recording", help="the .c64 file")
    p.add_argument("--config", help="config.toml with [site] and [tv.CHANNEL] positions")
    p.add_argument("--positions", nargs="+", help="positions-*.csv files from departure_logger.py")
    p.add_argument("--window", type=float, default=0.5, help="seconds per spectrum (default: 0.5)")
    p.add_argument("--max-hz", type=float, default=300.0, help="largest Doppler shift shown (default: 300)")
    p.add_argument("--max-range-km", type=float, default=10.0, help="ignore aircraft farther than this (default: 10)")
    p.add_argument("--page-minutes", type=float, default=10.0, help="minutes per picture (default: 10)")
    a = ap.parse_args(argv)
    if a.mode == "record" and a.minutes <= 0:
        ap.error("--minutes must be more than 0")
    if a.mode == "plot" and not (0.1 <= a.window <= 4 and 50 <= a.max_hz <= 700 and a.page_minutes > 0):
        ap.error("--window must be 0.1 to 4, --max-hz 50 to 700, and --page-minutes more than 0")
    try:
        return record(a) if a.mode == "record" else plot(a)
    except (ps.ScanError, OSError, tomllib.TOMLDecodeError) as e:
        print(f"\n{e}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        return 130


if __name__ == "__main__":
    sys.exit(main())
