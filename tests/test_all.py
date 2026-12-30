"""Self-checks for the radar code. Run: python -m unittest discover -s tests (from the repository root)."""

import contextlib
import csv
import gzip
import io
import math
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "coffee_can"))
sys.path.insert(0, os.path.join(HERE, "..", "adsb"))

import numpy as np  # noqa: E402

import departure_logger as dl  # noqa: E402
import processing as proc  # noqa: E402
import simulate as sim  # noqa: E402

# An arbitrary round-number reference point, not the house.
REF = (40.0, -105.0, 1700.0)


class DopplerTests(unittest.TestCase):
    def test_peak_matches_speed(self):
        fs, speed = 48_000, 70.0
        left, right = sim.doppler_recording(speed, fs=fs)
        res = proc.doppler_vs_time(np.stack([left, right], 1), fs)
        peaks = res.speeds_mps[res.power_db.argmax(axis=1)]
        self.assertAlmostEqual(float(np.median(peaks)), speed, delta=0.5)

    def test_wav_round_trip(self):
        fs = 48_000
        left, right = sim.doppler_recording(30.0, fs=fs, seconds=1.0)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "x.wav")
            sim.write_wav(path, left, right, fs)
            data, fs2 = proc.read_wav(path)
        self.assertEqual(fs2, fs)
        self.assertEqual(data.shape, (fs, 2))


class RtiTests(unittest.TestCase):
    def test_canceller_tracks_mover_and_removes_clutter(self):
        fs = 48_000
        left, right = sim.fmcw_recording(1500.0, -70.0, fs=fs, seconds=3.0, clutter_m=300.0)
        res = proc.range_vs_time(np.stack([left, right], 1), fs, cancel=True)
        self.assertGreater(res.chirp_count, 60)  # 3 s / 40 ms period
        peaks = res.ranges_m[res.power_db.argmax(axis=1)]
        # FMCW range-Doppler coupling: a closing target's Doppler shifts its apparent range
        # nearer by fd * c * ramp / (2 * bandwidth), about 114 m at 70 m/s with this chirp.
        fd = 2 * 70.0 * 2.435e9 / proc.C
        shift = fd * proc.C * 0.020 / (2 * 30e6)
        expected = 1500.0 - 70.0 * res.times_s - shift
        # within two range cells (5 m each) for most chirps
        self.assertGreater(np.mean(np.abs(peaks - expected) < 12.0), 0.9)

    def test_without_canceller_clutter_dominates(self):
        fs = 48_000
        left, right = sim.fmcw_recording(1500.0, -70.0, fs=fs, seconds=1.0, clutter_m=300.0)
        res = proc.range_vs_time(np.stack([left, right], 1), fs, cancel=False)
        peaks = res.ranges_m[res.power_db.argmax(axis=1)]
        self.assertAlmostEqual(float(np.median(peaks)), 300.0, delta=12.0)

    def test_range_limits(self):
        self.assertAlmostEqual(proc.range_resolution_m(2.435e9, 2.465e9), 5.0, delta=0.01)
        self.assertAlmostEqual(proc.max_unambiguous_range_m(48_000, 2.435e9, 2.465e9, 0.02), 2398, delta=2)


class GeometryTests(unittest.TestCase):
    def site(self, az=180.0, el=15.0):
        return dl.Site(REF[0], REF[1], REF[2], az, el, 7.0, 2.45e9)

    def test_overhead(self):
        g = dl.geometry(self.site(), REF[0], REF[1], REF[2] + 1000, 0, 0, 0)
        self.assertAlmostEqual(g.range_m, 1000, delta=1)
        self.assertAlmostEqual(g.el_deg, 90, delta=0.1)

    def test_closing_doppler(self):
        # aircraft 5 km due south at the same height, flying north at 140 kt
        lat = REF[0] - 5000 / 111_000
        g = dl.geometry(self.site(), lat, REF[1], REF[2], 140, 0, 0)
        self.assertAlmostEqual(g.az_deg, 180, delta=0.5)
        v = 140 * dl.KT
        self.assertAlmostEqual(g.range_rate_mps, -v, delta=0.5)
        self.assertAlmostEqual(g.doppler_hz, 2 * v * 2.45e9 / dl.C, delta=5)

    def test_beam_membership(self):
        site = self.site(az=180.0, el=10.0)
        # 3 km south, at the beam elevation
        lat = REF[0] - 3000 / 111_000
        h = 3000 * math.tan(math.radians(10))
        g = dl.geometry(site, lat, REF[1], REF[2] + h, None, None, None)
        self.assertLess(g.off_beam_deg, 0.5)
        self.assertTrue(math.isnan(g.doppler_hz))


class LoggerTests(unittest.TestCase):
    def test_pass_summary(self):
        site = dl.Site(REF[0], REF[1], REF[2], 180.0, 10.0, 7.0, 2.45e9)
        with tempfile.TemporaryDirectory() as d:
            log = dl.Logger(site, d, 15_000, pass_timeout_s=10)
            t0 = 1_766_400_000.0
            # fly north along the beam's azimuth, climbing, toward and past the site
            for i in range(120):
                north_m = -6000 + i * 72  # ~140 kt
                alt_ft = (REF[2] + 300 + i * 4) / dl.FT
                log.handle({"hex": "abc123", "flight": "TEST1 ", "t": "C172", "now": t0 + i,
                            "lat": REF[0] + north_m / 111_000, "lon": REF[1], "alt_geom": alt_ft,
                            "gs": 140, "track": 0, "geom_rate": 240})
            log.expire(t0 + 1000)
            log.close()
            files = sorted(os.listdir(d))
            self.assertEqual(len(files), 2)
            with open(os.path.join(d, [f for f in files if f.startswith("passes")][0]) ) as f:
                rows = f.read().strip().splitlines()
            self.assertEqual(len(rows), 2)
            self.assertIn("abc123", rows[1])
            self.assertIn("C172", rows[1])

    def test_type_from_database(self):
        site = dl.Site(REF[0], REF[1], REF[2], 180.0, 10.0, 7.0, 2.45e9)
        with tempfile.TemporaryDirectory() as d:
            db = os.path.join(d, "db.csv.gz")
            with gzip.open(db, "wt") as f:
                f.write("ABC123;N1;C172;00;CESSNA;;\nABC124;N2;;00;;;\n")
            types = dl.aircraft_types.load(db)
            self.assertEqual(types, {"abc123": "C172"})
            self.assertEqual(dl.aircraft_types.load(os.path.join(d, "missing")), {})
            log = dl.Logger(site, d, 15_000, types=types)
            msg = {"now": 1_766_400_000.0, "lat": REF[0], "lon": REF[1], "alt_geom": 8000}
            for extra in ({"hex": "abc123"}, {"hex": "abc123", "t": "B738"}, {"hex": "abc124"}):
                log.handle(msg | extra)
            log.close()
            self.assertEqual([r["type"] for r in self.read(d, "positions")], ["C172", "B738", ""])

    def run_main(self, folder, error):
        """Run main() on two updates, the first without speed or track, then raise error."""
        site = dl.Site(REF[0], REF[1], REF[2], 180.0, 10.0, 90.0, 2.45e9)
        msg = {"hex": "abc123", "now": 1_766_400_000.0, "lat": REF[0] - 0.01, "lon": REF[1],
               "alt_geom": (REF[2] + 500) / dl.FT}

        def feed():
            yield msg
            yield msg | {"now": msg["now"] + 1, "gs": 140, "track": 0}
            raise error

        built = (dl.Logger(site, folder, 15_000), feed())
        with mock.patch.object(dl, "load_config"), mock.patch.object(dl, "build", return_value=built), \
                contextlib.redirect_stderr(io.StringIO()):
            dl.main(["--config", "unused"])

    def read(self, folder, stem):
        name, = (n for n in os.listdir(folder) if n.startswith(stem))
        with open(os.path.join(folder, name), newline="") as f:
            return list(csv.DictReader(f))

    def test_missing_speed_and_ctrl_c(self):
        with tempfile.TemporaryDirectory() as d:
            self.run_main(d, KeyboardInterrupt())   # must not raise
            first, second = self.read(d, "positions")
            self.assertEqual((first["range_rate_mps"], first["doppler_hz"]), ("", ""))
            self.assertGreater(int(second["doppler_hz"]), 0)
            row, = self.read(d, "passes")
            self.assertEqual(row["peak_doppler_in_beam_hz"], second["doppler_hz"])

    def test_error_still_saves_passes(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(RuntimeError):
                self.run_main(d, RuntimeError("boom"))
            self.assertEqual(len(self.read(d, "passes")), 1)


if __name__ == "__main__":
    unittest.main()
