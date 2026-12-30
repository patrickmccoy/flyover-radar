"""Log aircraft passing the house from a readsb / ultrafeeder (ADSB.im) feed, and predict
what the coffee can radar should see for each one.

For every position update it works out, relative to the radar on the roof:
range, azimuth, elevation, angle off the beam centre, range rate (closing speed) and the
Doppler frequency the radar would measure. It writes two daily CSV files:

* ``positions-YYYY-MM-DD.csv``: every update within ``max_range_km`` of the house.
* ``passes-YYYY-MM-DD.csv``: one row per aircraft pass, with closest approach, height,
  time spent in the beam and peak Doppler. This is the table the radar detections will
  be matched against.

Feeds supported (standard library only, no installs needed):

* ``json-stream``: readsb's JSON position output, one object per line (ultrafeeder port 30047).
* ``poll``: tar1090's ``/data/aircraft.json``, fetched every ``poll_s`` seconds.

Run ``python departure_logger.py --config config.toml``. See ``config.example.toml``.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import socket
import sys
import time
import tomllib
import urllib.request
from dataclasses import dataclass, field
from datetime import datetime, timezone

import aircraft_types

C = 299_792_458.0
FT = 0.3048
KT = 1852.0 / 3600.0

# WGS84
_A = 6378137.0
_E2 = 6.69437999014e-3


# ----------------------------------------------------------------- Geometry

def geodetic_to_ecef(lat_deg: float, lon_deg: float, h_m: float) -> tuple[float, float, float]:
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    n = _A / math.sqrt(1 - _E2 * math.sin(lat) ** 2)
    x = (n + h_m) * math.cos(lat) * math.cos(lon)
    y = (n + h_m) * math.cos(lat) * math.sin(lon)
    z = (n * (1 - _E2) + h_m) * math.sin(lat)
    return x, y, z


def ecef_to_enu(dx: float, dy: float, dz: float, lat_deg: float, lon_deg: float) -> tuple[float, float, float]:
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    sl, cl = math.sin(lat), math.cos(lat)
    so, co = math.sin(lon), math.cos(lon)
    e = -so * dx + co * dy
    n = -sl * co * dx - sl * so * dy + cl * dz
    u = cl * co * dx + cl * so * dy + sl * dz
    return e, n, u


def unit_from_az_el(az_deg: float, el_deg: float) -> tuple[float, float, float]:
    az, el = math.radians(az_deg), math.radians(el_deg)
    return math.cos(el) * math.sin(az), math.cos(el) * math.cos(az), math.sin(el)


@dataclass
class Site:
    lat: float
    lon: float
    alt_hae_m: float
    beam_az_deg: float
    beam_el_deg: float
    beam_half_width_deg: float
    fc_hz: float

    def __post_init__(self) -> None:
        self.ecef = geodetic_to_ecef(self.lat, self.lon, self.alt_hae_m)
        self.beam = unit_from_az_el(self.beam_az_deg, self.beam_el_deg)


@dataclass
class Geometry:
    range_m: float
    ground_m: float
    az_deg: float
    el_deg: float
    off_beam_deg: float
    range_rate_mps: float  # negative = closing
    doppler_hz: float      # positive = closing
    height_m: float        # above the radar


def geometry(site: Site, lat: float, lon: float, alt_hae_m: float,
             gs_kt: float | None, track_deg: float | None, vrate_fpm: float | None) -> Geometry:
    x, y, z = geodetic_to_ecef(lat, lon, alt_hae_m)
    e, n, u = ecef_to_enu(x - site.ecef[0], y - site.ecef[1], z - site.ecef[2], site.lat, site.lon)
    rng = math.sqrt(e * e + n * n + u * u)
    ground = math.hypot(e, n)
    az = math.degrees(math.atan2(e, n)) % 360.0
    el = math.degrees(math.atan2(u, ground))
    bx, by, bz = site.beam
    cos_off = (e * bx + n * by + u * bz) / max(rng, 1e-9)
    off = math.degrees(math.acos(max(-1.0, min(1.0, cos_off))))
    rr = float("nan")
    if gs_kt is not None and track_deg is not None:
        v = gs_kt * KT
        trk = math.radians(track_deg)
        ve, vn = v * math.sin(trk), v * math.cos(trk)
        vu = (vrate_fpm or 0.0) * FT / 60.0
        rr = (e * ve + n * vn + u * vu) / max(rng, 1e-9)
    lam = C / site.fc_hz
    dop = -2.0 * rr / lam if not math.isnan(rr) else float("nan")
    return Geometry(rng, ground, az, el, off, rr, dop, u)


# ------------------------------------------------------------------- Feeds

def stream_json_lines(host: str, port: int):
    """Yield dicts from a line-delimited JSON TCP feed, reconnecting on errors."""
    while True:
        try:
            with socket.create_connection((host, port), timeout=30) as s:
                buf = b""
                while True:
                    chunk = s.recv(65536)
                    if not chunk:
                        raise ConnectionError("feed closed")
                    buf += chunk
                    *lines, buf = buf.split(b"\n")
                    for line in lines:
                        line = line.strip()
                        if line:
                            try:
                                yield json.loads(line)
                            except json.JSONDecodeError:
                                continue
        except (OSError, ConnectionError) as exc:
            print(f"feed error: {exc}; retrying in 5 s", file=sys.stderr)
            time.sleep(5)


def poll_aircraft_json(url: str, poll_s: float):
    """Yield one dict per aircraft from tar1090's aircraft.json, every poll_s seconds."""
    while True:
        try:
            with urllib.request.urlopen(url, timeout=10) as r:
                doc = json.load(r)
            now = doc.get("now", time.time())
            for ac in doc.get("aircraft", []):
                ac = dict(ac)
                # seen_pos is seconds since the last position; skip stale positions
                if ac.get("seen_pos", 0) > poll_s + 1:
                    continue
                ac.setdefault("now", now - ac.get("seen_pos", 0))
                yield ac
        except (OSError, ValueError) as exc:
            print(f"poll error: {exc}", file=sys.stderr)
        time.sleep(poll_s)


# ------------------------------------------------------------------- Logging

POS_FIELDS = ["utc", "hex", "flight", "type", "alt_ft", "gs_kt", "track_deg", "vrate_fpm", "lat", "lon",
              "range_m", "ground_m", "height_m", "az_deg", "el_deg", "off_beam_deg", "range_rate_mps",
              "doppler_hz", "in_beam"]
PASS_FIELDS = ["hex", "flight", "type", "first_utc", "last_utc", "closest_utc", "min_range_m",
               "height_at_closest_m", "seconds_in_beam", "peak_doppler_in_beam_hz", "min_range_in_beam_m"]


@dataclass
class Pass:
    hex: str
    flight: str = ""
    type: str = ""
    first: float = 0.0
    last: float = 0.0
    closest: float = 0.0
    min_range: float = math.inf
    height_at_closest: float = float("nan")
    in_beam_s: float = 0.0
    last_in_beam: float | None = None
    peak_doppler: float = float("nan")
    min_range_in_beam: float = math.inf


@dataclass
class DailyCsv:
    out_dir: str
    stem: str
    fields: list[str]
    _day: str = ""
    _fh: object = None
    _w: csv.DictWriter | None = None

    def write(self, ts: float, row: dict) -> None:
        day = datetime.fromtimestamp(ts, timezone.utc).strftime("%Y-%m-%d")
        if day != self._day:
            if self._fh:
                self._fh.close()
            path = os.path.join(self.out_dir, f"{self.stem}-{day}.csv")
            new = not os.path.exists(path)
            self._fh = open(path, "a", newline="")
            self._w = csv.DictWriter(self._fh, fieldnames=self.fields)
            if new:
                self._w.writeheader()
            self._day = day
        self._w.writerow(row)
        self._fh.flush()

    def close(self) -> None:
        if self._fh:
            self._fh.close()
            self._fh, self._day = None, ""


def iso(ts: float) -> str:
    return datetime.fromtimestamp(ts, timezone.utc).isoformat(timespec="seconds")


@dataclass
class Logger:
    site: Site
    out_dir: str
    max_range_m: float
    pass_timeout_s: float = 60.0
    geoid_offset_m: float = 0.0  # added to alt_baro when alt_geom is missing
    passes: dict[str, Pass] = field(default_factory=dict)
    types: dict[str, str] = field(default_factory=dict)  # by hex, for feeds that leave the type out

    def __post_init__(self) -> None:
        os.makedirs(self.out_dir, exist_ok=True)
        self.pos_csv = DailyCsv(self.out_dir, "positions", POS_FIELDS)
        self.pass_csv = DailyCsv(self.out_dir, "passes", PASS_FIELDS)

    def handle(self, ac: dict) -> Geometry | None:
        lat, lon = ac.get("lat"), ac.get("lon")
        hexid = ac.get("hex")
        if lat is None or lon is None or not hexid:
            return None
        alt_ft = ac.get("alt_geom")
        offset = 0.0
        if not isinstance(alt_ft, (int, float)):
            alt_ft = ac.get("alt_baro")
            offset = self.geoid_offset_m
        if not isinstance(alt_ft, (int, float)):  # "ground" or missing
            return None
        ts = float(ac.get("now", time.time()))
        vrate = ac.get("geom_rate", ac.get("baro_rate"))
        g = geometry(self.site, lat, lon, alt_ft * FT + offset, ac.get("gs"), ac.get("track"), vrate)
        self.expire(ts)
        if g.range_m > self.max_range_m:
            return g
        in_beam = g.off_beam_deg <= self.site.beam_half_width_deg
        flight = (ac.get("flight") or "").strip()
        actype = ac.get("t") or self.types.get(hexid.lower(), "")
        self.pos_csv.write(ts, {
            "utc": iso(ts), "hex": hexid, "flight": flight, "type": actype, "alt_ft": alt_ft,
            "gs_kt": ac.get("gs"), "track_deg": ac.get("track"), "vrate_fpm": vrate, "lat": lat, "lon": lon,
            "range_m": round(g.range_m), "ground_m": round(g.ground_m), "height_m": round(g.height_m),
            "az_deg": round(g.az_deg, 1), "el_deg": round(g.el_deg, 1), "off_beam_deg": round(g.off_beam_deg, 1),
            # unknown when the update has no ground speed or track
            "range_rate_mps": "" if math.isnan(g.range_rate_mps) else round(g.range_rate_mps, 1),
            "doppler_hz": "" if math.isnan(g.doppler_hz) else round(g.doppler_hz),
            "in_beam": int(in_beam),
        })
        p = self.passes.get(hexid)
        if p is None:
            p = self.passes[hexid] = Pass(hexid, first=ts)
        p.flight = flight or p.flight
        p.type = actype or p.type
        p.last = ts
        if g.range_m < p.min_range:
            p.min_range, p.closest, p.height_at_closest = g.range_m, ts, g.height_m
        if in_beam:
            if p.last_in_beam is not None:
                p.in_beam_s += min(ts - p.last_in_beam, 5.0)
            p.last_in_beam = ts
            if math.isnan(p.peak_doppler) or abs(g.doppler_hz) > abs(p.peak_doppler):
                p.peak_doppler = g.doppler_hz
            p.min_range_in_beam = min(p.min_range_in_beam, g.range_m)
        else:
            p.last_in_beam = None
        return g

    def close(self) -> None:
        self.pos_csv.close()
        self.pass_csv.close()

    def expire(self, now: float, force: bool = False) -> None:
        for hexid in list(self.passes):
            p = self.passes[hexid]
            if force or now - p.last > self.pass_timeout_s:
                self.pass_csv.write(p.last, {
                    "hex": p.hex, "flight": p.flight, "type": p.type, "first_utc": iso(p.first),
                    "last_utc": iso(p.last), "closest_utc": iso(p.closest), "min_range_m": round(p.min_range),
                    "height_at_closest_m": round(p.height_at_closest), "seconds_in_beam": round(p.in_beam_s, 1),
                    "peak_doppler_in_beam_hz": "" if math.isnan(p.peak_doppler) else round(p.peak_doppler),
                    "min_range_in_beam_m": "" if math.isinf(p.min_range_in_beam) else round(p.min_range_in_beam),
                })
                del self.passes[hexid]


def load_config(path: str) -> dict:
    with open(path, "rb") as f:
        return tomllib.load(f)


def build(cfg: dict) -> tuple[Logger, object]:
    s, r, feed, out = cfg["site"], cfg["radar"], cfg["feed"], cfg.get("output", {})
    site = Site(s["lat"], s["lon"], s["alt_hae_m"], r["beam_az_deg"], r["beam_el_deg"],
                r["beam_half_width_deg"], r.get("fc_hz", 2.45e9))
    logger = Logger(site, out.get("dir", "adsb_log"), out.get("max_range_km", 15) * 1000.0,
                    out.get("pass_timeout_s", 60), s.get("geoid_offset_m", 0.0))
    if feed["mode"] == "json-stream":
        src = stream_json_lines(feed["host"], feed.get("port", 30047))
    elif feed["mode"] == "poll":
        src = poll_aircraft_json(feed["url"], feed.get("poll_s", 1.0))
    else:
        raise ValueError(f"unknown feed mode {feed['mode']!r}")
    return logger, src


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    a = ap.parse_args(argv)
    logger, src = build(load_config(a.config))
    logger.types = aircraft_types.load()
    if not logger.types:
        print("no aircraft database, so types may be blank: run python adsb/aircraft_types.py", file=sys.stderr)
    print(f"logging to {logger.out_dir}", file=sys.stderr)
    try:
        for ac in src:
            logger.handle(ac)
    except KeyboardInterrupt:
        print("\nstopped", file=sys.stderr)
    finally:
        # Also after an error: save the passes still in progress.
        try:
            logger.expire(time.time(), force=True)
        finally:
            logger.close()


if __name__ == "__main__":
    main()
