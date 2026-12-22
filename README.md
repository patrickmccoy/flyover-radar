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

## Tests

`python -m unittest discover -s tests` (9 tests: Doppler speed, wav I/O, FMCW range tracking and
clutter cancellation, range limits, beam geometry, Doppler prediction, pass summaries).
