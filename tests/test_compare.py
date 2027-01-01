"""Checks for comparing two dongles on one antenna, on a simulated station and aircraft."""

import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("../passive", "."):
    sys.path.insert(0, os.path.join(HERE, sub))

import numpy as np  # noqa: E402

import compare as cmp  # noqa: E402
import doppler as dop  # noqa: E402
import pilot_scan as ps  # noqa: E402
from test_doppler import make_recording  # noqa: E402

FS = dop.FS_OUT
LATE = 3001.3 / FS      # the second dongle starts this much later


def second_dongle(x, seed=1):
    """The same antenna signal from a dongle with its own start time, tuning error and noise."""
    f = np.fft.fftfreq(x.size, 1 / FS)
    y = np.fft.ifft(np.fft.fft(x) * np.exp(2j * np.pi * f * 0.3 / FS))[3001:]
    t = np.arange(y.size) / FS
    noise = np.random.default_rng(seed).standard_normal((y.size, 2)) @ [1, 1j]
    return y * np.exp(2j * np.pi * (-37 * t) + 2j) + 0.05 * np.sqrt(10 ** -7.9 * FS / 2) * noise


def beside_pilot(x):
    x = x.astype(np.complex64)
    return dop.remove_pilot(x, FS, dop.track_pilot(x, FS))


class CompareTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x, _ = make_recording(-45, quiet_db=20)
        cls.x2 = second_dongle(cls.x)
        cls.a, cls.b = beside_pilot(cls.x), beside_pilot(cls.x2)

    def test_timing_and_phase(self):
        timing = cmp.line_up(self.a.real, self.b.real, FS, -LATE + 0.4)     # the computer's clock is off
        self.assertLess(np.abs(timing.delay[timing.good] + LATE).max(), 3e-6)
        e = cmp.echo_phases(self.a, self.b, FS, timing, 300)
        self.assertGreater(e.times.size, 8)
        mid, rms = cmp.spread(e.phase_deg)
        self.assertLess(abs(mid), 3)
        self.assertLess(rms, 6)
        slipped = cmp.echo_phases(self.a, self.b, FS, timing, 300, slip_s=0.005)
        self.assertGreater(cmp.spread(slipped.phase_deg)[1], 30)

    def test_lost_samples_are_followed(self):
        b = np.delete(self.b, slice(100 * FS, 100 * FS + 50))
        timing = cmp.line_up(self.a.real, b.real, FS, -LATE)
        self.assertLess(timing.good.sum(), timing.good.size - 1)
        self.assertAlmostEqual(timing.at(200.0), -LATE - 50 / FS, delta=5e-6)
        self.assertLess(cmp.spread(cmp.echo_phases(self.a, b, FS, timing, 300).phase_deg)[1], 6)

    def test_wavering_pilot(self):
        """A strong slow echo makes the pilot waver. Both recordings must treat that alike."""
        t = np.arange(self.x.size) / FS
        x = self.x * (1 + 0.4 * ((t > 70) & (t < 110)) * np.exp(2j * np.pi * 4.3 * t))
        x2 = second_dongle(x)
        ya, yb, timing, cut = cmp.match(x.astype(np.complex64), x2.astype(np.complex64), FS, -LATE)
        self.assertEqual(cut, 999)
        aligned = cmp.spread(cmp.echo_phases(ya, yb, FS, timing, 300).phase_deg)[1]
        yb = beside_pilot(x2)
        apart = cmp.spread(cmp.echo_phases(ya, yb, FS, cmp.line_up(ya.real, yb.real, FS, -LATE), 300).phase_deg)[1]
        self.assertLess(aligned, apart / 2)

    def test_unrelated_recordings_are_refused(self):
        other = beside_pilot(make_recording(-45, seed=9, quiet_db=20)[0])
        with self.assertRaises(ps.ScanError):
            cmp.line_up(self.a.real, other.real, FS, 0.0)

    def test_full_run(self):
        with tempfile.TemporaryDirectory() as d:
            paths = []
            for name, x, start in (("a", self.x, 1000.0), ("b", self.x2, 1000.0 + LATE)):
                paths.append(os.path.join(d, name + ".c64"))
                x.astype(np.complex64).tofile(paths[-1])
                with open(dop.meta_path(paths[-1]), "w") as f:
                    json.dump({"channel": 29, "fs": FS, "start_utc": start}, f)
            out = io.StringIO()
            old, cmp.MIN_GROUPS = cmp.MIN_GROUPS, 8     # one aircraft is enough here
            try:
                with contextlib.redirect_stdout(out):
                    self.assertEqual(cmp.main(paths), 0)
            finally:
                cmp.MIN_GROUPS = old
            self.assertIn("PASS", out.getvalue())
            self.assertIn("first recording started 0.750 s earlier", out.getvalue())
            self.assertTrue(os.path.exists(os.path.join(d, "a-phase.png")))


if __name__ == "__main__":
    unittest.main()
