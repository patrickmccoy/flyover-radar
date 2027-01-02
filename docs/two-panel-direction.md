# Two-panel direction test

**Question:** can two flat TV panels side by side, each with its own cheap receiver, tell which direction an
aircraft's echo comes from?

**Answer so far:** probably. Two real receivers without a shared clock agree on an echo's phase to about 2.4° on one
antenna ([result](#splitter-test-result)). Two panels have not been tried yet.

This is a [roadmap](passive-radar-roadmap.md) step between "something is passing" and "it is over there". It gives a
direction, not a distance. For the single-panel radar, see [setup and performance](passive-radar.md).

## How it works

An echo from the left reaches the left panel slightly before the right one. That shows as a phase difference
between the two receivers:

> phase difference = 360° × (spacing ÷ wavelength) × sin(direction) + a constant

Direction is measured from straight ahead, toward the line joining the panels. The constant is unknown but
fixed while nothing moves, and is found by [calibration](#calibration).

## Why no shared clock is needed

Two separate receivers differ in three ways, and each can be removed using the TV signal that both hear.

| Difference | Removed by |
| --- | --- |
| Frequency and phase of the tuners | Dividing by the pilot, which `doppler.py` already does. Only the echo's offset from the pilot remains |
| Start time and clock rate | Lining up the station's data in the two recordings |
| Cable length and gain | Dividing by the pilot. Cables need not match |

**Timing matters.** The phase error is 360° × Doppler × timing error: 3.6° for 0.1 ms at 100 Hz. The computer's clock is not
good enough for that. The station's signal is: its data is random, and identical in both recordings.

The simulation used the station signal from a real recording, copied to two pretend receivers with different start
times, clock rates (1 part per million apart), drift and noise.

| Echo, relative to the pilot | Timing error | Direction error, averaged over 5 s |
| --- | --- | --- |
| −55 dB | 0.3 µs | 2° |
| −60 dB | 0.3 µs | 4° |
| −65 dB | 0.2 µs | 8° |
| −70 dB | 0.3 µs | 14° |

One simulated pass each, near straight ahead. Real errors will be larger, because reflections and the panels'
effect on each other are not included.

A shared clock would remove the clock-rate difference, but the receivers would still start at different moments and lock at random
phases, so the pilot and the line-up would still be needed. It would add one thing: a way to watch whether the pilot's own phase
wanders between the panels.

## Use only the quiet half of the signal

The station's data changes the pilot's strength but hardly its phase. An echo changes both. So the part of the signal a
quarter cycle away from the pilot (the *quadrature*) holds echoes and little of the station.

In real recordings, 150 to 300 Hz from the pilot, the quadrature was 20 dB quieter on the current station and 26 dB
quieter on a much stronger one. On a third it was only 2 to 5 dB quieter, so another noise source dominates there.

This matters for direction. The station's data is the same in both receivers, so if it is left in, it pulls every
direction toward the station.

The cost is that the quadrature alone cannot tell approaching from receding, and guessing wrong swaps left and right.
ADS-B settles that in this test. Without ADS-B, a strong echo's in-phase half can settle it.

## Building it

**Spacing: half a wavelength between centres.** Then each phase fits only one direction.

| Pilot frequency | Half a wavelength |
| --- | --- |
| 500 MHz | 30 cm |
| 550 MHz | 27 cm |
| 600 MHz | 25 cm |

The panels bought for this test are 25 cm wide and 22 cm tall, so near 500 MHz they sit 30 cm apart between centres with a gap of about
5 cm. Spacing is not critical, but it must be measured and must not change.

- Use two identical panels, the same model bought together, on one rigid flat board, both wide side level, both cables at the bottom.
  If the current panel is no longer sold, buy two new ones rather than mix models. Different panels shift the phase by an amount that
  changes with direction, and calibration only removes a constant.
- Choose panels without an amplifier, or with one that can be removed, and no wider than the spacing above.
- New panels may not match the current one. Record with one of them alone first, and compare it with earlier runs.
  One of the smaller panels, in the same place and aim, received the station about 6 dB weaker than the first panel, and
  echoes perhaps 5 dB weaker, with 2 dB less noise. Traffic differed, so this is rough. It still gave about 14 usable passes in 30 minutes.
- Panels this close affect each other. Calibration absorbs the constant part of that.
- Keep everything else as in the [mount guidance](passive-radar.md#mount), including the edge toward the tower.

**Receivers.** Any two RTL-SDR types can be mixed.

| Receiver | Tuner | Oscillator | Clock access | Role |
| --- | --- | --- | --- | --- |
| RTL-SDR Blog V3 | R820T2 or R860 | 1 ppm | [Pads for clock in or out](https://www.rtl-sdr.com/rtl-sdr-blog-v-3-dongles-user-guide/) | First: every result so far comes from it |
| [NESDR SMArt v5](https://www.nooelec.com/store/sdr/nesdr-smart-sdr.html) | R820T2 or R860 | 0.5 ppm | None documented | Second: same tuner family, standard driver |
| [RTL-SDR Blog V4](https://www.rtl-sdr.com/wp-content/uploads/2024/12/RTLSDR_V4_Datasheet_V_1_0.pdf) | R828D | 1 ppm | None documented | Spare: works too, but needs a recent driver |

**Reflector, to block the back.** Foil or metal mesh behind the panels, parallel to them:

- **About a quarter wavelength behind the panels:** 15 cm near 500 MHz. Foil right behind a panel nearly shorts it
  out, so do not stick it to the panel's own backing board.
- **At least 60 × 60 cm for one panel, 90 × 60 cm for two.** A smaller sheet lets signals bend around the edge.
- **Not connected to anything.** It works by reflecting, so grounding it to the coax shield does not help, and may let the
  cable act as part of the antenna.
- Ordinary kitchen foil is thick enough. Mesh holes should be under 3 cm. Glue foil to foam board so that it stays flat, and allow
  for wind.

Expect up to about 3 to 5 dB more signal in front and roughly 10 to 20 dB less behind (textbook estimates, not measured). It matters
for direction because two panels cannot tell front from back: an aircraft behind looks like one in front.

## Test plan

Stop at the first step that fails.

1. **Reflector alone, one panel.** 30 minutes without, then 30 with, same station and aim. *Keep it if* passes in front score at least as
   well and the station's level does not rise.
2. **Both receivers on one panel, through a TV splitter.** Every echo must then show the same phase difference, whatever its
   direction. *Passes if* the difference stays within 10° for strong echoes. This tests the no-clock idea with no second panel.
3. **Two panels.** Record at least an hour in busy traffic without touching anything.

Record with the existing script, in two terminals started within a few seconds of each other. `pilot_scan.py --list` shows
the device numbers.

```
python passive/doppler.py record --channel N --minutes 30 --device 0 --dir recordings/splitter-a
python passive/doppler.py record --channel N --minutes 30 --device 1 --dir recordings/splitter-b
```

For step 2, `compare.py` lines the two recordings up, compares the phase of every strong echo, and prints PASS or FAIL:

```
python passive/compare.py recordings/splitter-a/NAME.c64 recordings/splitter-b/NAME.c64
```

On one antenna the phase difference should be close to 0°, not just constant.

#### Splitter test result

**Passed** in January 2027, with the RTL-SDR Blog V3 and the NESDR SMArt on one panel for 30 minutes, at the same gain.

![Coax from the antenna into a two-way splitter, with one short adapter from each output to an RTL-SDR Blog V3 and a NESDR SMArt](images/splitter-test.jpg)

The splitter's label gives a loss of 3.5 dB to each output, so leave it out of normal recordings.

| | Result |
| --- | --- |
| Lined up | All 30 minutes, with no lost samples |
| Clock difference | 1.9 parts per million |
| Timing, block to block | 0.7 µs, which is under 0.1° at 300 Hz |
| Strong echoes | 187, each averaged over 5 s |
| Mean phase difference | −0.1° |
| Spread | 2.4°, and no echo off by more than 8° |
| Spread with the timing made wrong by 5 ms | about 80° |

With panels half a wavelength apart, 2.4° of phase is about 0.8° of direction straight ahead. So the receivers will not limit
the two-panel test. Reflections and the panels' effect on each other probably will, and this test says nothing about those.

The first analysis gave a spread of 3.4°, rising to 7.3° above 200 Hz. That came from the script, not the receivers: a close aircraft
made the pilot waver, and the two recordings averaged the pilot at slightly different moments. The script now averages both at the same moments.

For step 3, record the same way into `recordings/left` and `recordings/right`, for 90 minutes. Left and right are as seen from
behind the panels, looking the way they face. Add a `[panels]` section to your private `config.toml` with the direction they face
(true, not magnetic) and the spacing between their centres, then run:

```
python passive/direction.py recordings/left/NAME.c64 recordings/right/NAME.c64 \
    --config adsb/config.toml --positions adsb_log/positions-DATE.csv
```

Only aircraft whose whole Doppler curve matches, as in `doppler.py plot`, are used. It prints each aircraft's direction from ADS-B and from the panels, draws one against the other, and prints PASS or FAIL. It also
notices when left and right are swapped. Measure the facing direction to within about 5° and the spacing to 1 cm.

If a dongle drops samples, the script finds the gap and lines the recordings up again after it. Cutting 0.7 s out of the splitter
recordings did not change their result. Plug each dongle into its own USB port to avoid gaps.

### Calibration

The script fits the constant phase, and small corrections to the spacing and the panels' heading. It splits the aircraft into
two halves and scores each half with the calibration from the other, so no aircraft helps to score itself. Record again after
anything moves.

### Scoring against ADS-B

Two panels measure the angle from the line joining them, not a compass bearing. An aircraft high overhead and one low and
straight ahead look the same. So convert each ADS-B position to that angle, height included, and compare angles.

*The test succeeds if*, on at least 10 passes, the median error is under 10° and pairing aircraft with each other's directions at
random does as well less than 1% of the time.

The script was tried on simulated echoes along the paths of real traffic:

| Recording | Passes | Median error | Against the wrong aircraft |
| --- | --- | --- | --- |
| 75 minutes, with a reflection 40% as strong as the echo at one panel | 11 | 5° | 20° |
| The real splitter recordings, which hold no direction | 10 | 17°, so it fails as it should | 14° |

## Main risks

- **The pilot is the phase reference, and the panels are aimed to receive it weakly.** Reflections may then dominate it, so the
  constant could wander with wind or passing cars. Check it across passes. If it wanders, turn the panels a little toward the station.
- **Aircraft that fly straight over, square to the line of the panels, barely change angle.** They test the constant but not the
  direction. Passes well to the left or right are the useful ones.
- **Two aircraft with the same Doppler** cannot be separated. Leave those moments out, as `doppler.py` does, and leave out
  mirror-image overlaps too.

## After this

If it works, two more panels above these give elevation. Low aircraft will be less accurate there, because of ground reflections.
Direction plus a distance measurement, or directions with several stations' Doppler curves, gives position.
