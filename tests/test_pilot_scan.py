"""Checks for the TV pilot scanner, on simulated signals and a stand-in for the rtl_sdr program."""

import contextlib
import io
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "passive"))

import numpy as np  # noqa: E402

import pilot_scan as ps  # noqa: E402

DATA_BW = 5.381e6       # 8VSB noise bandwidth
PILOT_DB = -11.3        # pilot relative to the data power
NOISE = 1e-9            # receiver noise density, per Hz


def tv_capture(kind, density=1e-7, offset_hz=0.0, seconds=3.25, seed=0, scale=0.25):
    """8-bit capture of the bottom of a channel. kind: 'vsb', 'ofdm' (no pilot), 'empty', 'tone'."""
    rng = np.random.default_rng(seed)
    n = int(seconds * ps.FS)
    f = np.fft.fftfreq(n, 1 / ps.FS) + ps.TUNE_OFFSET_HZ - offset_hz    # relative to the pilot
    psd = np.full(n, NOISE)
    if kind == "vsb":       # raised-cosine edge, half power at the pilot
        edge = np.clip(f / 309_440.0, -1, 1)
        psd += density * (1 + np.sin(np.pi / 2 * edge)) / 2
    elif kind == "ofdm":    # flat from about 84 kHz above the channel edge
        psd += np.where(f > -225_000, density, 0)
    spec = (rng.standard_normal(n) + 1j * rng.standard_normal(n)) * np.sqrt(psd / 2 * n * ps.FS)
    x = np.fft.ifft(spec)
    if kind in ("vsb", "tone"):
        t = np.arange(n) / ps.FS
        amp = np.sqrt(density * DATA_BW * 10 ** (PILOT_DB / 10))
        x += amp * np.exp(2j * np.pi * (offset_hz - ps.TUNE_OFFSET_HZ) * t)
    x = x * scale
    raw = np.empty(2 * n)
    raw[0::2], raw[1::2] = x.real, x.imag
    return np.clip(np.round(raw * 127.5 + 127.5), 0, 255).astype(np.uint8)


class ChannelTests(unittest.TestCase):
    def test_pilot_frequencies(self):
        for ch, mhz in ((2, 54.30944), (5, 76.30944), (7, 174.30944), (14, 470.30944), (36, 602.30944)):
            self.assertAlmostEqual(ps.pilot_hz(ch) / 1e6, mhz, places=4)

    def test_channel_lists(self):
        self.assertEqual(ps.parse_channels("9, 7,14-16"), [7, 9, 14, 15, 16])
        for bad in ("1", "37", "16-14", "x", ""):
            with self.assertRaises(ValueError):
                ps.parse_channels(bad)


class AnalysisTests(unittest.TestCase):
    def test_verdicts(self):
        cases = {
            14: ("empty", {}, "empty"),
            15: ("vsb", {"offset_hz": 620.0}, "PILOT"),
            16: ("ofdm", {}, "signal, no pilot"),
            17: ("vsb", {"density": 1e-11, "scale": 1.0}, "weak pilot"),
            18: ("vsb", {"offset_hz": 19_403.0}, "offset pilot?"),
            19: ("tone", {"density": 1e-10, "offset_hz": -30_000.0}, "stray tone"),
            20: ("empty", {}, "empty"),
        }
        results = []
        for ch, (kind, kw, _) in cases.items():
            # quiet channels need gain, or 8-bit rounding hides them
            kw = {"scale": 1.0 if kind in ("empty", "tone") else 0.25} | kw
            raw = tv_capture(kind, seed=ch, **kw)
            results.append(ps.analyse(raw, ch, gain_db=20 * np.log10(kw["scale"])))
        ps.classify(results)
        self.assertEqual({r.channel: r.verdict for r in results}, {c: v[2] for c, v in cases.items()})
        self.assertAlmostEqual(results[1].offset_hz, 620, delta=1)
        # ideal strong station: pilot -11.3 dB, data half-power there and spread over 5.38 MHz
        ideal = PILOT_DB + 10 * np.log10(DATA_BW) + 3.0
        self.assertAlmostEqual(results[1].headroom_db, ideal, delta=1.0)

    def test_verdicts_when_few_channels_are_empty(self):
        """Readings like a real scan's: a crowded band, and an ATSC 3.0 station with a tone of its own."""
        def reading(ch, offset, headroom, level):
            return ps.Result(ch, ps.pilot_hz(ch) / 1e6, offset_hz=offset, tone_db=headroom,
                             headroom_db=headroom, level_db=level)
        results = [reading(20, -148, 58, -98), reading(21, 80, 52, -98), reading(22, -71, 38, -97),
                   reading(23, 33_000, 36, -61), reading(24, 22_000, 19, -98)]
        ps.classify(results)
        self.assertEqual([r.verdict for r in results],
                         ["PILOT", "PILOT", "weak pilot", "signal, no pilot", "stray tone"])

    def test_gain_backs_off_when_clipping(self):
        tried = []

        def grab(gain):
            tried.append(gain)
            return np.full(1000, 255 if gain > 15 else 128, np.uint8)

        _, gain = ps.capture_without_overload(grab, 28.0)
        self.assertEqual((gain, tried), (14.4, [28.0, 20.7, 14.4]))


class DeviceTests(unittest.TestCase):
    ADSB = (0, "Realtek, RTL2838UHIDIR", "00001090")
    V4 = (1, "RTLSDRBlog, Blog V4", "00000001")

    def test_choice(self):
        self.assertEqual(ps.choose_device([self.ADSB, self.V4], None)[0], 1)
        self.assertEqual(ps.choose_device([self.ADSB, self.V4], 0)[0], 0)
        v3 = (0, "Realtek, RTL2838UHIDIR", "00000001")
        self.assertEqual(ps.choose_device([v3], None)[0], 0)
        self.assertEqual(ps.choose_device([v3, self.V4], None)[0], 1)
        two = (2, "RTLSDRBlog, Blog V4", "00000002")
        v4l = (0, "RTLSDRBlog, Blog V4L", "00000003")
        for devices, wanted in (([], None), ([self.ADSB], None), ([v4l], None), ([self.ADSB, (1, *v3[1:])], None),
                                ([self.V4, two], None), ([self.V4], 5)):
            with self.assertRaises(ps.ScanError):
                ps.choose_device(devices, wanted)


class PllWarningTests(unittest.TestCase):
    def warning(self, log):
        done = subprocess.CompletedProcess([], 0, bytes(2 * int(3.25 * ps.FS)), log.encode())
        err = io.StringIO()
        with mock.patch.object(ps.subprocess, "run", return_value=done), contextlib.redirect_stderr(err):
            ps.capture("rtl_sdr", 0, "Realtek, RTL2838UHIDIR", 7, 3, 20.7, 0)
        return err.getvalue()

    def test_only_the_final_tune_counts(self):
        unlocked = "[R82XX] PLL not locked!\n"
        restart = "Enabled direct sampling mode, input 2\n" + unlocked + "Disabled direct sampling mode\n"
        self.assertEqual(self.warning(restart), "")
        self.assertIn("channel 7", self.warning(restart + unlocked))
        self.assertIn("channel 7", self.warning(unlocked))


@unittest.skipIf(os.name == "nt", "the stand-in is a script with a shebang line")
class EndToEndTests(unittest.TestCase):
    """Runs the whole scan against a fake rtl_sdr that prints what the real one prints."""

    def scan(self, d, detected="RTL-SDR Blog V4 Detected", extra=""):
        tv_capture("vsb", seconds=3.5, seed=1).tofile(os.path.join(d, "15.bin"))
        tv_capture("empty", seconds=3.5, seed=2, scale=1.0).tofile(os.path.join(d, "14.bin"))
        tool = os.path.join(d, "rtl_sdr")
        with open(tool, "w") as f:
            f.write(f"""#!{sys.executable}
import sys
a = sys.argv
opt = lambda k: a[a.index(k) + 1]
print("Found 2 device(s):\\n  0:  Realtek, RTL2838UHIDIR, SN: 00001090\\n"
      "  1:  RTLSDRBlog, Blog V4, SN: 00000001\\n", file=sys.stderr)
if opt("-d") not in ("0", "1"):
    sys.exit("No matching devices found.")
assert opt("-d") == "1", "opened the wrong dongle"
print({detected!r}, {extra!r}, file=sys.stderr)
ch = 14 + int((int(opt("-f")) - 470_000_000) // 6_000_000)
data = open({d!r} + f"/{{ch}}.bin", "rb").read()
sys.stdout.buffer.write(data[:2 * int(opt("-n"))])
""")
        os.chmod(tool, os.stat(tool).st_mode | stat.S_IXUSR)
        names = os.path.join(d, "stations.csv")
        with open(names, "w") as f:
            f.write("channel,station\n15,KTEST\n")
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = ps.main(["--rtl-sdr", tool, "--channels", "14,15", "--seconds", "3",
                            "--stations", names, "--csv", os.path.join(d, "out.csv")])
        return code, out.getvalue(), err.getvalue()

    def test_scan(self):
        with tempfile.TemporaryDirectory() as d:
            code, out, err = self.scan(d)
            self.assertEqual(code, 0, err)
            self.assertRegex(out, r"15 +476\.3094 +PILOT .*KTEST")
            self.assertRegex(out, r"14 +470\.3094 +empty")
            self.assertIn("1 of 2 channels", out)
            with open(os.path.join(d, "out.csv")) as f:
                self.assertEqual(len(f.readlines()), 3)

    def test_wrong_driver_and_busy_dongle_stop_the_scan(self):
        with tempfile.TemporaryDirectory() as d:
            code, _, err = self.scan(d, detected="")
            self.assertEqual(code, 1)
            self.assertIn("does not support the Blog V4", err)
            code, _, err = self.scan(d, extra="usb_claim_interface error -6")
            self.assertEqual(code, 1)
            self.assertIn("in use by another program", err)


if __name__ == "__main__":
    unittest.main()
