# flyover-radar
Homebuilt 2.4 GHz FMCW/Doppler radar for detecting aircraft overhead, with ADS-B used to verify detections. Based on MIT's coffee can radar course.

Python 3.11+ with numpy and
matplotlib for the radar processing; the ADS-B logger needs only the standard library.

## Coffee can radar processing (`coffee_can/`)

`processing.py` is a Python port of the MIT course's two processing scripts:

| Mode | MIT script | Command |
| --- | --- | --- |
| Doppler vs. time | `read_data_doppler.m` | `python coffee_can/processing.py doppler recording.wav --max-speed 120` |
| Range vs. time | `read_data_RTI.m` | `python coffee_can/processing.py rti recording.wav` |

Defaults are set for the legal band (2435 to 2465 MHz chirp, 20 ms ramp): 5 m range resolution,
and about 2.4 km maximum range with 48 kHz audio. Override with `--fstart`, `--fstop`, `--ramp`.

It was written from the algorithm in the MIT handouts, because the original `.m` files and
sample recordings could not be downloaded here. **First check:** download MIT's
`doppler_files.zip` and `ranging_files.zip` from the course page and run both modes on the
sample `.wav` files (for the ranging sample, pass MIT's chirp limits with `--fstart`/`--fstop`).
The plots should match the ones in the MIT handouts.

`simulate.py` makes synthetic recordings (a 70 m/s Doppler target, and an FMCW target closing
from 1.5 km behind fixed clutter). `examples/` holds the plots they produce.

Range-Doppler coupling: with a 30 MHz chirp, a target closing at 70 m/s appears about 114 m
nearer than it is (`range_doppler_shift_m()`). The correlator must correct for this.

## ADS-B departure logger (`adsb/`)

`departure_logger.py` reads the stage 2 ultrafeeder feed (JSON position stream on port 30047,
or `aircraft.json`), and for each aircraft near the house computes range, azimuth, elevation,
angle off the radar beam, closing speed and predicted Doppler. It writes daily CSVs:

- `positions-YYYY-MM-DD.csv`: every update within `max_range_km`
- `passes-YYYY-MM-DD.csv`: one row per pass: closest approach, height, seconds in the beam,
  peak Doppler. This is what radar detections will be matched against.

Setup:
1. Copy `adsb/config.example.toml` to `adsb/config.toml` and fill in the house position
   and beam direction. Git ignores `config.toml` and the `adsb_log/` output, because both reveal
   where the house is. Keep them out of the repository.
2. Make sure the stage 2 container publishes port 30047 (or use poll mode with the tar1090 URL).
3. `python adsb/departure_logger.py --config adsb/config.toml`

## Passive radar documentation (`docs/`)

The passive radar listens to a TV station and transmits nothing.
[docs/passive-radar.md](docs/passive-radar.md) covers the setup, results so far, range and target size from
the radar equation, and beam width. [docs/passive-radar-roadmap.md](docs/passive-radar-roadmap.md) covers
improvements and the steps to a live radar display. `python passive/radar_equation.py` recalculates the numbers.

## TV pilot scan (`passive/`)

A possible receive-only experiment: listen to a TV station's steady pilot tone and look for the
Doppler-shifted echoes of aircraft beside it. Only ATSC 1.0 stations send a pilot, ATSC 3.0
stations do not. `pilot_scan.py` checks whether any usable pilot can be received, before
anything else is built. It needs an RTL-SDR Blog V3 or V4 and a TV antenna. A TV antenna's F connector
needs an adapter to the dongle's SMA socket.

1. **Driver.** A V3 works with any `librtlsdr` that provides `rtl_sdr`. An RTL-SDR Blog V4 needs a
   driver that supports it. Follow the
   [V4 guide](https://www.rtl-sdr.com/V4). Its first step removes the existing `librtlsdr`, so on a
   machine that already runs ADS-B or other SDR software, check what depends on it first, or use
   a different computer. The scan stops with a message if the driver does not recognise the V4.
2. **Check the dongle:** `python passive/pilot_scan.py --list`
3. **Scan:** `python passive/pilot_scan.py --csv pilot_scan.csv` (RF channels 2 to 36, about 5 to 10 minutes)

The scan uses the V4 if there is exactly one, or a V3 if it is the only dongle connected. Otherwise,
or if a lone V3's serial is 1090 or 978, it asks for `--device`, so it does not take a dongle that
ADS-B needs. `--stations stations.csv` (columns `channel,station`) adds names
to the table. Channels are RF channels, which often differ from the number a TV shows. Git ignores `pilot_scan*.csv` and `stations*.csv`,
because a list of receivable stations hints at where the receiver is.

| Verdict | Meaning |
| --- | --- |
| `PILOT` | ATSC 1.0 station with a clear pilot: a candidate |
| `weak pilot` | Tone in the right place, but the rest of the channel is hidden in noise: a distant station, or possibly interference |
| `offset pilot?` | Occupied channel with a tone away from the nominal place; some stations are offset by 19.4 kHz |
| `signal, no pilot` | Occupied without a pilot: probably ATSC 3.0 |
| `stray tone` | Probably interference |
| `empty` | Nothing received |

**Headroom** is how far the noise beside the pilot (20 to 300 Hz away, where echoes fall) lies
below it, in a 1 Hz bandwidth. The station's own data limits it to about 59 dB. An echo weaker
than that needs longer averaging, or an antenna that rejects the station's direct signal. A good
pilot is therefore necessary for detecting aircraft, but does not prove it will work.

## Tests

`python -m unittest discover -s tests` (17 tests. Radar and ADS-B: Doppler speed, wav I/O, FMCW range tracking and
clutter cancellation, range limits, beam geometry, Doppler prediction, pass summaries. Pilot scan: channel
plan, verdicts on simulated signals, gain control, dongle choice, and a full run against a stand-in for `rtl_sdr`).
