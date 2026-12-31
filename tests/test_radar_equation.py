"""Checks for the passive radar range estimates."""

import contextlib
import io
import os
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "passive"))

import radar_equation as re_  # noqa: E402


class RadarEquation(unittest.TestCase):
    def test_echo_by_hand(self):
        # 1 m^2 at 1 km: 1 / (4 pi 1e6) = -71.0 dB. The tower's distance hardly matters.
        self.assertAlmostEqual(re_.echo_dbc(1, 1000, 0), -71.0, delta=0.05)
        self.assertAlmostEqual(re_.echo_dbc(1, 1000, 0, 15_000), re_.echo_dbc(1, 1000, 0, 60_000), delta=0.05)

    def test_floor_matches_recordings(self):
        self.assertAlmostEqual(re_.floor_dbc(), -54, delta=1)   # a clean recording measured -54 dB

    def test_range_and_size_agree(self):
        for needed in (re_.needed_aided_dbc, re_.needed_blind_dbc):
            r = re_.max_range_m(5, needed)
            self.assertAlmostEqual(re_.min_rcs_m2(r, needed), 5, delta=0.01)

    def test_dipole(self):
        self.assertAlmostEqual(re_.dipole_db(90), 0)
        with mock.patch.object(re_, "PANEL_M", (re_.C / re_.PILOT_HZ / 2, 0.2)):
            self.assertAlmostEqual(re_.beamwidth_deg(), 78, delta=0.5)      # textbook half-wave dipole
        self.assertLess(re_.dipole_db(0), -100)

    def test_tables_print(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            re_.main([])
        self.assertIn("Small single-engine aircraft", out.getvalue())


if __name__ == "__main__":
    unittest.main()
