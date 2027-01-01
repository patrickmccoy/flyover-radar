# Passive radar: improvements and roadmap

Read [setup and performance](passive-radar.md) first. The TV station's direct signal hides the echoes, so
nearly every useful change either rejects the station or watches the echo for longer. With an ADS-B track to
follow, 10 dB of improvement multiplies range by about 4.6. For the radar alone it is about 3.2.

## Part 1: get the best from the current hardware

In this order, because each step makes the next one measurable.

| Step | Why | Likely gain |
| --- | --- | --- |
| 1. Use a rigid [mount](passive-radar.md#mount) away from metal (built), and mark and lock the aim (to do) | Runs can be compared, and reflections no longer fill the blind spot | Unknown until tested |
| 2. Record two candidate stations back to back, 30 minutes each, without touching the panel | Finds the better station fairly | A few dB |
| 3. Measure the [beam pattern](passive-radar.md#measuring-it) | Replaces the largest assumption in the range estimate | Shows where to aim |
| 4. Re-aim for the lowest station level | Deepens the null | 24 dB rejection at 5° from the null, against 18 dB at 10° |
| 5. Put something solid between the antenna and the tower | A building or grounded metal mesh blocks the station but not the sky | Perhaps 5 to 15 dB, test it |
| 6. Try 1 s windows for distant aircraft (`--window 1`) | Beyond about 5 km the Doppler changes slowly enough | Up to 1.5 dB with ADS-B, 3 dB alone |
| 7. Use `--max-hz 600` when jets are about | An airliner can exceed 300 Hz | Fewer missed jets |

**"Optimal" means:** the station level is as low as aiming can make it, the background still reads
about −54 dB in 0.5 s, and two one-hour runs on different days give similar match rates.

**What will not help:** an amplifier, more gain, or a stronger station.

## Part 2: worthwhile purchases

Prices were checked in December 2026.

| Upgrade | What it adds | Cost |
| --- | --- | --- |
| UHF Yagi antenna | A real front and back, and more gain. The beam is narrower, so it watches less sky | About $20 to $50 (estimate) |
| Second RTL-SDR on another station | A second, independent Doppler measurement. The dongles need not be synchronised, because each echo is measured against its own station's pilot | About $30 to $50 (estimate) |
| Two-channel receiver, such as the [SDRplay RSPduo](https://sdrplay.com/product/rspduo/) | A reference antenna aimed at the station, whose copy is subtracted from the other channel. Also makes distance measurable. Confirm that both tuners can run phase-coherently before buying | About $270 |
| [KrakenSDR](https://www.krakenrf.com/product-page/krakensdr) | Five coherent channels: a reference, plus four that can measure direction. The maker has [passive radar software](https://github.com/krakenrf/krakensdr_docs/wiki/08.-Passive-Radar/191d28c9f2a665558d40f99d526fbfe0e13d2361) | $749 |

Subtracting the station is the largest single step. With an 8-bit receiver the next limit is its own rounding
noise, roughly 30 dB lower by our estimate. Real systems recover only part of that.

## Part 3: from a recording to a real radar

Today `doppler.py` asks "is there an echo where ADS-B says there should be?" A radar must ask "is anything there?" and
answer it live. ADS-B then only marks the work, and must never feed the detector.

```mermaid
flowchart LR
    A[Live samples] --> B[Remove the station] --> C[Doppler picture] --> D[Detector] --> E[Tracker] --> F[Display]
    G[ADS-B] --> H[Scoring]
    E --> H
```

### Stages 1 to 4: current hardware

**1. Live Doppler display.** Process the stream as it arrives, and show a scrolling picture of the last few
minutes in a browser. *Done when* a close pass appears on screen within 2 seconds.

**2. Automatic detection.** Compare each cell with its neighbours, and flag it when it stands out by a set
amount (a constant false alarm rate, or CFAR, detector). Then join faint cells that line up along a plausible curve over
5 to 10 seconds, which recovers part of the gap between the "alone" and "with ADS-B" ranges.
*Done when* there are fewer than about 2 false alarms an hour with no aircraft near.

**3. Tracking.** Link detections into tracks with a Kalman filter on Doppler and its rate of change. Give each
track a number, and let it coast through the blind spot at 0 Hz. *Done when* one close pass makes one track.

**4. Scoring.** Match tracks to ADS-B afterwards, and report the share detected and false alarms by distance, direction and
aircraft type. This is also where the detection profiles come from. *Done when* one command produces the report
for a day.

At this point it is a real detector: it says "an aircraft is passing", without ADS-B. It cannot say where. One
station gives one number, Doppler, which many positions share. For a straight, steady pass the shape of the curve does give a
rough speed and closest distance.

### Stages 5 to 7: more hardware

**5. Position from several stations.** Each extra station and dongle adds another Doppler curve for the same aircraft, and
a position and velocity can be fitted to several curves over time. Researchers have
[tracked aircraft this way](https://open.uct.ac.za/items/232421d9-8e8d-4de8-9311-4adbc8112df8) with FM radio stations.
Plan for three or more stations, in different directions. *Done when* the position is within about 1 km of ADS-B.

**Side step: direction from two panels.** Two panels side by side, each with its own receiver, can compare an echo's phase
to measure its direction. In simulation this needs no shared clock, so it costs one more panel and dongle. See the
[two-panel test](two-panel-direction.md). *Done when* the median error against ADS-B is under 10°.

**6. Distance.** With a coherent reference channel, compare the echo with the whole TV signal instead of only the pilot. A
2.4 MHz slice separates echoes whose total paths differ by 125 m. The picture becomes distance against speed, the classic
radar display. Several stations, or a direction-finding array, then give position.

**7. Radar screen.** Plot tracks on a round, north-up display centred on the antenna, with a fading trail, speed, and
ADS-B symbols beside them for comparison. Keep the live page private, since it shows where the antenna is.

### Which way to go

Do stages 1 to 4 first: they cost nothing and every later stage needs them. Then choose:

- **Second and third dongles (stage 5)** are cheap, and mostly a software problem.
- **A coherent receiver (stage 6)** costs more, but attacks the direct signal, which is the limit on everything else.

The 2.4 GHz coffee can radar in this repository is a third route. It has its own transmitter, so it measures distance
directly, and stages 2, 3, 4 and 7 can be shared with it.
