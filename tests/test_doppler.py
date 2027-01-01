"""Checks for the TV pilot Doppler recorder, on simulated aircraft and a stand-in for rtl_sdr."""

import contextlib
import io
import json
import os
import stat
import sys
import tempfile
import unittest
from dataclasses import replace

HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("../passive", "../adsb", "."):
    sys.path.insert(0, os.path.join(HERE, sub))

import numpy as np  # noqa: E402

import departure_logger as dl  # noqa: E402
import doppler as dop  # noqa: E402
import pilot_scan as ps  # noqa: E402
from test_pilot_scan import tv_capture  # noqa: E402

# Arbitrary round-number positions, not the house or a real transmitter.
HOUSE = (40.0, -105.0, 1700.0)
TOWER = (40.0, -104.7, 1900.0)
FC = 560e6
T0 = 1_766_400_000.0
SECONDS = 240
FLOOR_DB_HZ = -58.0     # noise density relative to the pilot, as real stations showed


def site(p):
    return dl.Site(*p, 0, 0, 0, FC)


def flight(start_s, seconds, east_m, height_m=700.0, speed_kt=100.0):
    """Northbound at constant speed, abeam the house halfway through. Yields logger messages."""
    v = speed_kt * dl.KT
    for i in range(seconds):
        north = (i - seconds / 2) * v
        yield {"now": start_s + i, "lat": HOUSE[0] + north / 111_035, "lon": HOUSE[1] + east_m / 85_394,
               "alt_geom": (HOUSE[2] + height_m) / dl.FT, "gs": speed_kt, "track": 0, "geom_rate": 0}


def path_m(msg):
    args = (msg["lat"], msg["lon"], msg["alt_geom"] * dl.FT, None, None, None)
    return dl.geometry(site(HOUSE), *args).range_m + dl.geometry(site(TOWER), *args).range_m


def make_recording(echo_db, seed=0, drift_hz=0.0, quiet_db=0.0):
    """Pilot with drifting frequency, noise, and one aircraft's echo. Returns the samples and the
    predicted tracks of that aircraft and of one that sent no echo. quiet_db makes the noise a quarter
    cycle off the pilot that much weaker than the noise in phase with it, as a station's data does."""
    rng = np.random.default_rng(seed)
    fs = dop.FS_OUT
    t = np.arange(SECONDS * fs) / fs
    drift = np.cumsum(5 + 15 * np.sin(2 * np.pi * t / 300) + drift_hz * t / SECONDS) / fs
    real = list(flight(60, 60, 300))
    ghost = list(flight(150, 60, -400))
    times = np.array([m["now"] for m in real], float)
    path = np.array([path_m(m) for m in real])
    fit = np.polynomial.Polynomial.fit(times, path, 12)     # smooth phase between the 1 s positions
    echo = np.where((t >= times[0]) & (t <= times[-1]),
                    10 ** (echo_db / 20) * np.exp(-2j * np.pi * FC / dl.C * fit(t)), 0)
    noise = np.sqrt(10 ** (FLOOR_DB_HZ / 10) * fs / 2) * (rng.standard_normal((t.size, 2)) @ [1, 1j * 10 ** (-quiet_db / 20)])
    x = 0.05 * ((1 + echo + noise) * np.exp(2j * np.pi * drift))
    with tempfile.TemporaryDirectory() as d:
        write_log(d, real, ghost)
        tracks = dop.read_tracks([os.path.join(d, f) for f in os.listdir(d) if f.startswith("positions")],
                                 site(HOUSE), site(TOWER), T0, SECONDS, 5000)
    return x.astype(np.complex64), tracks


def write_log(folder, *flights):
    log = dl.Logger(site(HOUSE), folder, 15_000)
    for i, msgs in enumerate(flights):
        for m in msgs:
            log.handle(m | {"now": m["now"] + T0, "hex": f"abc00{i}", "flight": f"TEST{i}", "t": "C172"})
    log.close()


class ProcessingTests(unittest.TestCase):
    def test_echo_matches_its_aircraft_only(self):
        x, tracks = make_recording(-50)
        self.assertEqual([t.label for t in tracks], ["TEST0 C172", "TEST1 C172"])
        (m, *_), drift = dop.doppler_maps(x, dop.FS_OUT, 0.5, 300)
        real, ghost = (dop.Scorer(m, tracks).score(t) for t in tracks)
        self.assertGreater(real[1], 2 * dop.MATCH_SCORE)
        self.assertLess(ghost[1], dop.MATCH_SCORE)
        # The trace itself has the predicted frequency, sign included (closing first, so positive).
        i = np.searchsorted(m.times, 65.0)
        side = np.abs(m.freqs) > dop.MIN_DOPPLER_HZ
        peak = m.freqs[side][m.ratio[i - 4:i + 4][:, side].mean(axis=0).argmax()]
        want = np.interp(65.0, tracks[0].times, tracks[0].doppler)
        self.assertGreater(want, 50)
        self.assertAlmostEqual(peak, want, delta=6)

    def test_station_data_is_left_out(self):
        """An echo far below the station's data shows once the data is left out."""
        x, tracks = make_recording(-62, quiet_db=20)
        maps, _ = dop.doppler_maps(x, dop.FS_OUT, 0.5, 300)
        self.assertEqual([m.mirrored for m in maps], [False, True])
        self.assertAlmostEqual(maps[0].floor_db - maps[1].floor_db, 14, delta=1.5)
        scorers = [dop.Scorer(m, tracks) for m in maps]
        self.assertLess(scorers[0].score(tracks[0])[1], dop.MATCH_SCORE)
        self.assertGreater(dop.best_score(scorers, tracks[0])[1], dop.MATCH_SCORE)
        self.assertLess(dop.best_score(scorers, tracks[1])[1], dop.MATCH_SCORE)
        # An aircraft predicted at the mirror image must not claim the echo.
        mirror = replace(tracks[0], doppler=-tracks[0].doppler, hex="other")
        self.assertIsNone(dop.Scorer(maps[1], [*tracks, mirror]).score(mirror))

    def test_overlapping_aircraft_get_no_credit(self):
        """A second aircraft predicted on the same curve must not claim the first one's echo."""
        x, tracks = make_recording(-50)
        (m, *_), drift = dop.doppler_maps(x, dop.FS_OUT, 0.5, 300)
        real, ghost = tracks
        twin = replace(real, hex="other")
        self.assertIsNone(dop.Scorer(m, [*tracks, twin]).score(twin))
        self.assertGreater(dop.Scorer(m, tracks).score(real)[1], 2 * dop.MATCH_SCORE)

    def test_pilot_is_removed(self):
        x, _ = make_recording(-200)
        left = dop.remove_pilot(x, dop.FS_OUT, dop.track_pilot(x, dop.FS_OUT))
        noise = 10 ** (FLOOR_DB_HZ / 10) * dop.FS_OUT
        self.assertAlmostEqual(float(np.mean(np.abs(left) ** 2)) / noise, 1.0, delta=0.1)

    def test_large_drift(self):
        """A real 30-minute recording outdoors drifted by 340 Hz."""
        x, tracks = make_recording(-50, drift_hz=-600)
        (m, *_), drift = dop.doppler_maps(x, dop.FS_OUT, 0.5, 300)
        self.assertLess(m.floor_db, -52)
        self.assertGreater(np.ptp(drift), 550)
        self.assertGreater(dop.Scorer(m, tracks).score(tracks[0])[1], 2 * dop.MATCH_SCORE)

    def test_changing_noise_level(self):
        """Noise that rises partway through must not hide echoes or look like one."""
        x, tracks = make_recording(-50)
        rng = np.random.default_rng(2)
        late = x.size * 5 // 8      # starts with the aircraft that sends no echo
        extra = 2 * 0.05 * np.sqrt(10 ** (FLOOR_DB_HZ / 10) * dop.FS_OUT / 2)
        x[late:] += (extra * (rng.standard_normal((x.size - late, 2)) @ [1, 1j])).astype(np.complex64)
        (m, *_), drift = dop.doppler_maps(x, dop.FS_OUT, 0.5, 300)
        half = m.times < 150
        self.assertAlmostEqual(float(np.median(m.ratio[half]) / np.median(m.ratio[~half])), 1.0, delta=0.1)
        real, ghost = (dop.Scorer(m, tracks).score(t) for t in tracks)
        self.assertGreater(real[1], 2 * dop.MATCH_SCORE)
        self.assertLess(ghost[1], dop.MATCH_SCORE)

    def test_lost_pilot_is_reported(self):
        x, _ = make_recording(-50)
        rng = np.random.default_rng(1)
        x[100 * dop.FS_OUT:] = 1e-4 * (rng.standard_normal((x.size - 100 * dop.FS_OUT, 2)) @ [1, 1j])
        with self.assertRaisesRegex(ps.ScanError, "first at 100 s"):
            dop.doppler_maps(x, dop.FS_OUT, 0.5, 300)

    def test_filter_is_continuous_and_centred(self):
        """Block-by-block filtering keeps a tone 40 Hz above the pilot at 40 Hz, with no block edges."""
        offset = -49
        t = np.arange(3 * ps.FS) / ps.FS
        tone = 0.5 * np.exp(2j * np.pi * (offset + 40 - ps.TUNE_OFFSET_HZ) * t)
        raw = np.round(np.stack([tone.real, tone.imag], 1).ravel() * 127.5 + 127.5).astype(np.uint8)
        f = dop.PilotFilter(offset)
        y = np.concatenate([f(b) for b in raw.reshape(3, -1)])
        self.assertEqual(y.size, 3 * dop.FS_OUT)
        flat = y[200:] * np.exp(-2j * np.pi * 40 * np.arange(200, y.size) / dop.FS_OUT)
        self.assertLess(np.max(np.abs(flat - flat.mean())), 0.01)
        self.assertAlmostEqual(abs(flat.mean()), 0.5, delta=0.01)


@unittest.skipIf(os.name == "nt", "the stand-in is a script with a shebang line")
class CommandTests(unittest.TestCase):
    def test_record_stops_cleanly_when_the_dongle_goes_away(self):
        with tempfile.TemporaryDirectory() as d:
            tv_capture("vsb", offset_hz=-49, seconds=4.5).tofile(os.path.join(d, "x.bin"))
            tool = os.path.join(d, "rtl_sdr")
            with open(tool, "w") as f:
                f.write(f"""#!{sys.executable}
import sys
a = sys.argv
print("Found 1 device(s):\\n  0:  Realtek, RTL2838UHIDIR, SN: 00000001\\n", file=sys.stderr)
if a[a.index("-d") + 1] != "0":
    sys.exit("No matching devices found.")
data = open({d!r} + "/x.bin", "rb").read()
n = 2 * int(a[a.index("-n") + 1]) if "-n" in a else len(data)
sys.stdout.buffer.write(data[:n])
""")
            os.chmod(tool, os.stat(tool).st_mode | stat.S_IXUSR)
            out, err = io.StringIO(), io.StringIO()
            rec = os.path.join(d, "rec")
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                code = dop.main(["record", "--channel", "29", "--minutes", "1", "--dir", rec, "--rtl-sdr", tool])
            self.assertEqual(code, 1)
            self.assertIn("-49 Hz from nominal", out.getvalue())
            self.assertIn("stopped after 4 s", err.getvalue())
            name = next(f for f in os.listdir(rec) if f.endswith(".c64"))
            x = np.fromfile(os.path.join(rec, name), np.complex64)
            self.assertEqual(x.size, 4 * dop.FS_OUT)
            # the pilot sits at 0 Hz
            spec = np.abs(np.fft.fft(x[-2 * dop.FS_OUT:]))
            self.assertEqual(int(spec.argmax()), 0)
            with open(os.path.join(rec, name[:-4] + ".json")) as f:
                self.assertEqual(json.load(f)["channel"], 29)

    def test_plot(self):
        with tempfile.TemporaryDirectory() as d:
            x, _ = make_recording(-50)
            rec = os.path.join(d, "r.c64")
            x.tofile(rec)
            dop.write_meta(rec, {"channel": 29, "pilot_hz": FC, "fs": dop.FS_OUT, "start_utc": T0})
            write_log(d, flight(60, 60, 300))
            config = os.path.join(d, "config.toml")
            with open(config, "w") as f:
                for name, p in (("site", HOUSE), ("tv.29", TOWER)):
                    f.write("[{}]\nlat = {}\nlon = {}\nalt_hae_m = {}\n".format(name, *p))
            positions = [os.path.join(d, f) for f in os.listdir(d) if f.startswith("positions")]
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = dop.main(["plot", rec, "--config", config, "--positions", *positions])
            self.assertEqual(code, 0)
            self.assertRegex(out.getvalue(), r"TEST0 C172 .*MATCH")
            self.assertIn("1 of 1 passes match", out.getvalue())
            self.assertTrue(os.path.getsize(os.path.join(d, "r-01.png")) > 10_000)
            if os.environ.get("KEEP_PLOT"):
                os.replace(os.path.join(d, "r-01.png"), os.environ["KEEP_PLOT"])


if __name__ == "__main__":
    unittest.main()
