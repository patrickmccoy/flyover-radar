"""Scan the US TV band with an RTL-SDR for ATSC 1.0 pilot carriers.

First step of a possible passive radar: an ATSC 1.0 (8VSB) station sends a steady pilot tone
near the bottom of its channel, and aircraft echoes appear beside it, shifted by Doppler.
ATSC 3.0 stations have no such tone. This script reports which channels have a pilot and how
far the noise beside it lies below it, which limits how faint an echo could be seen.

It only receives. It runs the ``rtl_sdr`` program that comes with the driver, so it needs just
Python 3.11+ and numpy. It works with an RTL-SDR Blog V3 or V4; a V4 needs a driver with V4
support (see the README).

    python passive/pilot_scan.py --list
    python passive/pilot_scan.py
    python passive/pilot_scan.py --channels 14-36 --seconds 20 --csv pilot_scan.csv
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass

import numpy as np

FS = 1_024_000              # sample rate; the capture covers the lowest ~0.65 MHz of a channel
TUNE_OFFSET_HZ = 150_000    # tune this far above the pilot, so the dongle's DC spike misses it
PILOT_OFFSET_HZ = 309_440.559   # nominal pilot position above the lower channel edge (ATSC A/54A)
SETTLE_S = 0.25             # discarded at the start of each capture while the tuner settles

DECIM = 8
FS_NARROW = FS // DECIM     # 128 kHz, for the 1 Hz spectrum around the pilot
SEARCH_HZ = 50_000          # wide enough for the 19.4 and 22.7 kHz offsets some stations use
NOMINAL_HZ = 5_000          # allowed error (station + dongle crystal) for an on-nominal pilot
DOPPLER_HZ = (20, 300)      # where aircraft echoes would fall, either side of the pilot

DETECT_DB = 15.0            # tone must stand this far above the median 1 Hz bin. Pure noise reaches
                            # 11.6 dB on average in a 3 s capture (std 0.5) and 10.3 dB in 5 s.
OCCUPIED_DB = 6.0           # channel power above the quietest channels in the same band
STRONG_DB = 45.0            # headroom that shows a real station even if its band has no empty channel
OFFSETS_HZ = (19_403, 22_697)   # the pilot offsets that some stations use
CLIP_LIMIT = 0.001          # fraction of samples at full scale that counts as overload
GAINS = (49.6, 40.2, 33.8, 28.0, 20.7, 14.4, 7.7, 2.7, 0.9)  # 0 would mean automatic gain


class ScanError(Exception):
    """A problem the user has to fix; the message says how."""


# ------------------------------------------------------------------------- channels

def channel_edge_hz(ch: int) -> float:
    """Lower edge of a US TV channel (RF channel, not the number the TV shows)."""
    if 2 <= ch <= 4:
        mhz = 54 + 6 * (ch - 2)
    elif 5 <= ch <= 6:
        mhz = 76 + 6 * (ch - 5)
    elif 7 <= ch <= 13:
        mhz = 174 + 6 * (ch - 7)
    elif 14 <= ch <= 36:
        mhz = 470 + 6 * (ch - 14)
    else:
        raise ValueError(f"channel {ch} is not a US TV channel (2 to 36)")
    return mhz * 1e6


def pilot_hz(ch: int) -> float:
    return channel_edge_hz(ch) + PILOT_OFFSET_HZ


def band(ch: int) -> str:
    return "VHF-low" if ch <= 6 else "VHF-high" if ch <= 13 else "UHF"


def parse_channels(text: str) -> list[int]:
    """'7,9,14-36' -> sorted channel numbers."""
    out: set[int] = set()
    for part in text.split(","):
        m = re.fullmatch(r"\s*(\d+)(?:\s*-\s*(\d+))?\s*", part)
        if not m:
            raise ValueError(f"cannot read channel list {text!r}")
        lo, hi = int(m[1]), int(m[2] or m[1])
        if lo > hi:
            raise ValueError(f"channel range {part.strip()!r} runs backwards")
        out.update(range(lo, hi + 1))
    for ch in out:
        channel_edge_hz(ch)  # raises for channels that do not exist
    return sorted(out)


# ------------------------------------------------------------------------- analysis

@dataclass
class Result:
    channel: int
    pilot_mhz: float        # nominal pilot frequency
    station: str = ""
    verdict: str = ""
    offset_hz: float = math.nan     # strongest tone relative to nominal, dongle error included
    tone_db: float = math.nan       # tone above the median 1 Hz bin around it
    headroom_db: float = math.nan   # tone above the noise in 1 Hz at aircraft Doppler offsets
    level_db: float = math.nan      # channel power density, relative, with the gain removed
    gain_db: float = math.nan
    clipped: float = 0.0


def clip_fraction(raw: np.ndarray) -> float:
    return float(np.mean((raw == 0) | (raw == 255)))


def averaged_spectrum(x: np.ndarray, nfft: int) -> np.ndarray:
    """Power per bin, Hann window, half-overlapped, DC in the middle. White noise of power P
    gives P/nfft in each bin."""
    win = np.hanning(nfft).astype(np.float32)
    norm = nfft * float(np.sum(win ** 2))
    total = np.zeros(nfft)
    starts = range(0, x.size - nfft + 1, nfft // 2)
    for s in starts:
        total += np.abs(np.fft.fft(x[s:s + nfft] * win)) ** 2
    return np.fft.fftshift(total) / (norm * len(starts))


def decimate(x: np.ndarray, factor: int, blocks: int = 16) -> np.ndarray:
    """Low-pass and keep every factor-th sample."""
    n = factor * blocks
    t = np.arange(n) - (n - 1) / 2
    h = np.sinc(0.8 * t / factor) * np.hamming(n)
    h = (h / h.sum()).astype(np.float32).reshape(blocks, factor)
    rows = x[:x.size - x.size % factor].reshape(-1, factor)
    keep = rows.shape[0] - blocks + 1
    return sum(rows[b:b + keep] @ h[b] for b in range(blocks))


def analyse(raw: np.ndarray, ch: int, gain_db: float) -> Result:
    """Measure one capture: interleaved unsigned 8-bit I/Q, tuned TUNE_OFFSET_HZ above the pilot."""
    res = Result(ch, pilot_hz(ch) / 1e6, gain_db=gain_db, clipped=clip_fraction(raw))
    iq = (raw[:raw.size - raw.size % 2].astype(np.float32) - 127.5) / 127.5
    x = iq.view(np.complex64)
    x = x[int(SETTLE_S * FS):]
    if x.size < 1.2 * FS:
        raise ScanError(f"channel {ch}: capture too short to analyse")

    # Channel power: inside the channel, above both the pilot and the DC spike.
    psd = averaged_spectrum(x[:FS], 4096)
    f = np.fft.fftshift(np.fft.fftfreq(4096, 1 / FS)) + TUNE_OFFSET_HZ
    res.level_db = 10 * math.log10(np.median(psd[(f > 200e3) & (f < 550e3)]) + 1e-20) - gain_db

    # Shift the nominal pilot to 0 Hz. The shift repeats exactly every `period` samples.
    period = FS // math.gcd(FS, TUNE_OFFSET_HZ)
    osc = np.exp(2j * np.pi * TUNE_OFFSET_HZ / FS * np.arange(period)).astype(np.complex64)
    x = x * np.resize(osc, x.size)
    spec = averaged_spectrum(decimate(x, DECIM), FS_NARROW)     # 1 Hz bins
    mid = FS_NARROW // 2
    win = spec[mid - SEARCH_HZ:mid + SEARCH_HZ + 1]
    peak = int(win.argmax())
    tone = float(win[max(peak - 2, 0):peak + 3].sum())
    res.offset_hz = float(peak - SEARCH_HZ)
    res.tone_db = 10 * math.log10(tone / (np.median(win) + 1e-30))
    lo, hi = DOPPLER_HZ
    centre = mid - SEARCH_HZ + peak
    beside = np.concatenate([spec[centre - hi:centre - lo + 1], spec[centre + lo:centre + hi + 1]])
    res.headroom_db = 10 * math.log10(tone / (np.median(beside) + 1e-30))
    return res


def classify(results: list[Result]) -> None:
    """Fill in verdicts. Occupied channels are judged against the quietest ones in their band."""
    for name in {band(r.channel) for r in results}:
        group = [r for r in results if band(r.channel) == name]
        floor = float(np.percentile([r.level_db for r in group], 10))
        for r in group:
            occupied = r.level_db - floor > OCCUPIED_DB
            tone = r.tone_db >= DETECT_DB
            nominal = abs(r.offset_hz) <= NOMINAL_HZ
            known_offset = any(abs(r.offset_hz - o) <= NOMINAL_HZ for o in OFFSETS_HZ)
            if tone and nominal:
                r.verdict = "PILOT" if occupied or r.headroom_db >= STRONG_DB else "weak pilot"
            elif tone and occupied and known_offset:
                r.verdict = "offset pilot?"
            elif occupied:      # ATSC 3.0 has weak tones of its own, away from the pilot's place
                r.verdict = "signal, no pilot"
            elif tone:
                r.verdict = "stray tone"
            else:
                r.verdict = "empty"


# ------------------------------------------------------------------------- receiver

def parse_devices(text: str) -> list[tuple[int, str, str]]:
    """Read (index, name, serial) from the device list that the rtl_sdr tools print."""
    rows = re.findall(r"^\s+(\d+):\s+(.*), SN:[ \t]*(.*?)\s*$", text, re.M)
    return [(int(i), name.strip(), sn) for i, name, sn in rows]


def list_devices(tool: str) -> list[tuple[int, str, str]]:
    # A serial that cannot match makes rtl_sdr print the list and quit without opening a dongle.
    p = subprocess.run([tool, "-d", "no-such-dongle", "-f", "100M", "-n", "1", "-"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=20)
    return parse_devices(p.stderr.decode(errors="replace"))


def choose_device(devices: list[tuple[int, str, str]], wanted: int | None) -> tuple[int, str]:
    """Pick the dongle: the only V4, or else a V3 if it is the only dongle connected.

    A V3 reports the same name as many generic dongles, so it is not picked from among several,
    nor if its serial marks it as an ADS-B receiver's (1090 or 978 MHz)."""
    if not devices:
        raise ScanError("No RTL-SDR found. Check that it is plugged in, and that this user may use it.")
    if wanted is not None:
        for index, name, _ in devices:
            if index == wanted:
                return index, name
        raise ScanError(f"There is no device {wanted}. Run with --list to see them.")
    v4 = [d for d in devices if re.search(r"Blog V4\b", d[1])]
    if len(v4) == 1:
        return v4[0][0], v4[0][1]
    if len(devices) == 1:
        index, name, serial = devices[0]
        if re.search(r"Blog V3\b|RTL2838UHIDIR", name) and not re.fullmatch(r"0*(1090|978)", serial):
            return index, name
    raise ScanError("Cannot tell which dongle to use, so choose one with --device "
                    "(run --list to see them). Do not pick one that ADS-B uses.")


def capture(tool: str, device: int, name: str, ch: int, seconds: float, gain: float, ppm: int) -> np.ndarray:
    samples = int((seconds + SETTLE_S) * FS)
    cmd = [tool, "-d", str(device), "-f", str(round(pilot_hz(ch) + TUNE_OFFSET_HZ)), "-s", str(FS),
           "-g", str(gain), "-p", str(ppm), "-n", str(samples), "-"]
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=seconds + 20)
    except subprocess.TimeoutExpired:
        raise ScanError("The dongle stopped sending samples. Unplug it, plug it in again and rerun.")
    log = p.stderr.decode(errors="replace")
    if "usb_claim_interface error" in log:
        raise ScanError(f"Device {device} is in use by another program (ADS-B?). Nothing was changed.")
    if "usb_open error" in log:
        raise ScanError("No permission to open the dongle. Install the driver's udev rules, then replug it.")
    if re.search(r"Blog V4\b", name) and "Blog V4 Detected" not in log:
        raise ScanError("The installed RTL-SDR driver does not support the Blog V4, so frequencies would "
                        "be wrong. Install the driver as described in the README.")
    # On a V3 the driver first tunes while the tuner is in standby, which never locks, then restarts
    # the tuner and tunes again. Only what follows that restart counts.
    if "PLL not locked" in log.rpartition("Disabled direct sampling mode")[2]:
        print(f"  channel {ch}: tuner reported 'PLL not locked', treat this row with care", file=sys.stderr)
    raw = np.frombuffer(p.stdout, dtype=np.uint8)
    if raw.size < 2 * samples:
        raise ScanError(f"Only {raw.size // 2} of {samples} samples arrived. rtl_sdr said:\n{log.strip()}")
    return raw


def capture_without_overload(grab, max_gain: float) -> tuple[np.ndarray, float]:
    """Call grab(gain) at falling gains until the samples no longer clip."""
    steps = [g for g in GAINS if g <= max_gain] or [GAINS[-1]]
    for gain in steps:
        raw = grab(gain)
        if clip_fraction(raw) <= CLIP_LIMIT:
            break
    return raw, gain


# --------------------------------------------------------------------------- output

def read_stations(path: str) -> dict[int, str]:
    """CSV with the columns channel,station (RF channel number)."""
    out: dict[int, str] = {}
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            ch, name = int(row["channel"]), row["station"].strip()
            out[ch] = f"{out[ch]}; {name}" if ch in out else name
    return out


def print_table(results: list[Result]) -> None:
    print(f"\n{'RF ch':>5} {'pilot MHz':>10}  {'verdict':<17}{'headroom':>9}{'offset':>10}{'gain':>7}{'level':>8}  station")
    for r in sorted(results, key=lambda r: ("pilot" not in r.verdict.lower() or "no" in r.verdict,
                                            -r.headroom_db)):
        tone = r.tone_db >= DETECT_DB
        head = f"{r.headroom_db:.0f} dB" if tone else "-"
        off = f"{r.offset_hz:+.0f} Hz" if tone else "-"
        clip = "  OVERLOADED" if r.clipped > CLIP_LIMIT else ""
        print(f"{r.channel:>5} {r.pilot_mhz:>10.4f}  {r.verdict:<17}{head:>9}{off:>10}{r.gain_db:>7.1f}{r.level_db:>8.0f}  "
              f"{r.station}{clip}")
    good = [r for r in results if r.verdict == "PILOT"]
    print(f"\n{len(good)} of {len(results)} channels have a clear ATSC 1.0 pilot.")
    print("Headroom is how far the noise beside the pilot lies below it, in 1 Hz. The station's own "
          "data limits it to about 59 dB.\n"
          "Level is the station's strength at the antenna. Among stations with good headroom, a weaker one "
          "hides fewer echoes.")
    if good:
        med = float(np.median([r.offset_hz / r.pilot_mhz for r in good]))
        print(f"Median offset of those pilots: {med:+.1f} ppm (mostly the dongle's own frequency error).")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true", help="show the connected dongles and quit")
    ap.add_argument("--device", type=int, help="dongle index from --list (default: the only V4, or a lone V3)")
    ap.add_argument("--channels", default="2-36", help="RF channels, such as 7,9,14-36 (default: 2-36)")
    ap.add_argument("--seconds", type=float, default=5.0, help="listening time per channel (default: 5)")
    ap.add_argument("--max-gain", type=float, default=40.2, help="gain to start from, in dB (default: 40.2)")
    ap.add_argument("--ppm", type=int, default=0, help="frequency correction (default: 0)")
    ap.add_argument("--stations", help="CSV of channel,station names to show in the table")
    ap.add_argument("--csv", help="also save the results to this file")
    ap.add_argument("--rtl-sdr", default="rtl_sdr", help="path of the rtl_sdr program")
    a = ap.parse_args(argv)
    if not 3 <= a.seconds <= 120:
        ap.error("--seconds must be between 3 and 120")
    try:
        channels = parse_channels(a.channels)
        stations = read_stations(a.stations) if a.stations else {}
    except (ValueError, KeyError, OSError) as e:
        ap.error(str(e))

    results: list[Result] = []
    status = 0
    try:
        tool = shutil.which(a.rtl_sdr)
        if not tool:
            raise ScanError("The rtl_sdr program is not installed. The README has the driver steps.")
        devices = list_devices(tool)
        if a.list:
            for index, name, serial in devices:
                print(f"{index}: {name} (serial {serial})")
            if not devices:
                print("No RTL-SDR found.")
            return 0
        device, name = choose_device(devices, a.device)
        print(f"Using device {device}: {name}. Scanning {len(channels)} channels.")
        for i, ch in enumerate(channels, 1):
            print(f"  [{i}/{len(channels)}] channel {ch}", file=sys.stderr)
            raw, gain = capture_without_overload(
                lambda g: capture(tool, device, name, ch, a.seconds, g, a.ppm), a.max_gain)
            r = analyse(raw, ch, gain)
            r.station = stations.get(ch, "")
            results.append(r)
    except ScanError as e:
        print(f"\n{e}", file=sys.stderr)
        status = 1
    except KeyboardInterrupt:
        print("\nStopped early.", file=sys.stderr)
        status = 130

    if results:     # keep what was measured, also after an error
        classify(results)
        print_table(results)
        if a.csv:
            with open(a.csv, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(asdict(results[0])))
                w.writeheader()
                w.writerows(asdict(r) for r in results)
            print(f"Saved {a.csv}")
    return status


if __name__ == "__main__":
    sys.exit(main())
