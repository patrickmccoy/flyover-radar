"""Checks for finding direction with two panels, on simulated aircraft."""

import contextlib
import io
import json
import math
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("../passive", "../adsb", "."):
    sys.path.insert(0, os.path.join(HERE, sub))

import numpy as np  # noqa: E402

import departure_logger as dl  # noqa: E402
import direction as dr  # noqa: E402
import doppler as dop  # noqa: E402
from test_doppler import FC, HOUSE, SECONDS, T0, TOWER, flight, path_m, write_log  # noqa: E402

FS = dop.FS_OUT
FACE = 75.0             # degrees true
SPACING_M = 0.27
# Start time, metres east, speed in knots. Northbound, so they cross from one side to the other.
FLIGHTS = [(5, 900, 100), (45, 1500, 120), (90, 600, 80), (135, 1200, 150), (180, 700, 110)]


def two_panels(rng):
    """What the left and right panel receive, from the exact distance to each."""
    t = np.arange(SECONDS * FS) / FS
    across = np.array([math.cos(math.radians(FACE)), -math.sin(math.radians(FACE))])     # east, north
    echo, flights = np.zeros((2, t.size), complex), []
    for start, east, knots in FLIGHTS:
        msgs = list(flight(start, 50, east, speed_kt=knots))
        flights.append(msgs)
        sec = np.array([m["now"] for m in msgs], float)
        on = (t >= sec[0]) & (t <= sec[-1])
        path = np.polynomial.Polynomial.fit(sec, [path_m(m) for m in msgs], 12)(t[on])
        pos = np.stack([np.full(on.sum(), float(east)), (t[on] - start - 25) * knots * dl.KT, np.full(on.sum(), 700.0)])
        for k, side in enumerate((-0.5, 0.5)):
            panel = np.append(side * SPACING_M * across, 0.0)
            extra = np.linalg.norm(pos - panel[:, None], axis=0) - np.linalg.norm(pos, axis=0)
            echo[k, on] += 10 ** (-48 / 20) * np.exp(-2j * np.pi * FC / dl.C * (path + extra))
    data = rng.standard_normal(t.size) * np.sqrt(10 ** -5.9 * FS)
    out = []
    for k in (0, 1):
        noise = np.sqrt(10 ** -7.5 * FS / 2) * (rng.standard_normal((t.size, 2)) @ [1, 1j])
        out.append((1 + data + noise + echo[k] * np.exp(0.9j * k)) * np.exp(2j * np.pi * (20 - 50 * k) * t))
    return out, flights


class DirectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.TemporaryDirectory()
        (left, right), flights = two_panels(np.random.default_rng(2))
        d = cls.dir.name
        for name, x, cut in (("left", left, 0), ("right", right, 1234)):
            x[cut:].astype(np.complex64).tofile(os.path.join(d, name + ".c64"))
            with open(os.path.join(d, name + ".json"), "w") as f:
                json.dump({"channel": 29, "fs": FS, "pilot_hz": FC, "start_utc": T0 + cut / FS}, f)
        write_log(d, *flights, list(flight(60, 50, -2500)))     # the last one sends no echo
        with open(os.path.join(d, "config.toml"), "w") as f:
            for name, p in (("site", HOUSE), ("tv.29", TOWER)):
                f.write(f"[{name}]\nlat = {p[0]}\nlon = {p[1]}\nalt_hae_m = {p[2]}\n")
            f.write(f"[panels]\nface_az_deg = {FACE - 3}\nspacing_cm = {SPACING_M * 100}\n")      # 3 degrees wrong
        cls.limits = dr.MIN_PASSES, dr.CHANCE
        dr.MIN_PASSES, dr.CHANCE = 5, 0.05      # five aircraft can be paired in only 120 ways

    @classmethod
    def tearDownClass(cls):
        dr.MIN_PASSES, dr.CHANCE = cls.limits
        cls.dir.cleanup()

    def run_main(self, first, second):
        d = self.dir.name
        logs = [os.path.join(d, f) for f in os.listdir(d) if f.startswith("positions")]
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = dr.main([os.path.join(d, first + ".c64"), os.path.join(d, second + ".c64"),
                            "--config", os.path.join(d, "config.toml"), "--positions", *logs])
        return code, out.getvalue()

    def test_full_run(self):
        code, text = self.run_main("left", "right")
        self.assertIn("5 of 6 passes", text)
        self.assertIn("5 passes by 5 aircraft", text)
        self.assertLess(float(text.split("Median error ")[1].split("°")[0]), 6)
        self.assertEqual(code, 0, text)
        self.assertIn("PASS", text)
        self.assertTrue(os.path.exists(os.path.join(self.dir.name, "left-direction.png")))

    def test_swapped_recordings_are_noticed(self):
        code, text = self.run_main("right", "left")
        self.assertEqual(code, 1)
        self.assertIn("swapped", text)


class ScoreTests(unittest.TestCase):
    def passes(self, rng, turns, spread_deg=60.0, n=14):
        out = []
        for i in range(n):
            az = np.radians(100 + rng.uniform(-spread_deg, spread_deg) + np.arange(4.0))
            tr = dop.Track(f"T{i}", *np.zeros((5, 2)), hex=str(i))
            p = dr.Pass(tr, np.arange(4.0), np.zeros(4), az, np.full(4, 0.9))
            p.phase = np.angle(np.exp(1j * (2 * np.pi * turns * 0.9 * np.sin(az - np.radians(104)) + 2
                                            + rng.normal(0, 0.2, 4))))
            out.append(p)
        return out

    def test_calibration(self):
        ps_ = self.passes(np.random.default_rng(1), 0.5)
        found, _ = dr.calibrate(ps_, dr.Setup(math.radians(100), 0.5))
        # A small turn and a constant phase look nearly alike, so only their sum is well known.
        straight = found.offset + 2 * math.pi * found.turns * 0.9 * math.sin(math.radians(104) - found.face)
        self.assertAlmostEqual(straight, 2, delta=0.15)
        r = dr.score(ps_, dr.Setup(math.radians(100), 0.5))
        self.assertLess(np.median(r.error_deg), 5)
        self.assertLess(r.chance, 0.001)

    def test_phase_without_direction_fails(self):
        r = dr.score(self.passes(np.random.default_rng(1), 0.0), dr.Setup(math.radians(100), 0.5))
        self.assertGreater(r.chance, dr.CHANCE)
        self.assertGreater(np.median(r.error_deg), dr.LIMIT_DEG)

    def test_aircraft_all_in_one_direction_prove_nothing(self):
        r = dr.score(self.passes(np.random.default_rng(3), 0.0, spread_deg=3), dr.Setup(math.radians(100), 0.5))
        self.assertGreater(r.chance, dr.CHANCE)


if __name__ == "__main__":
    unittest.main()
