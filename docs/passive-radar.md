# Passive radar: setup and performance

This radar transmits nothing. It listens to the steady pilot tone of a TV station with a TV antenna and a
cheap USB receiver. Aircraft reflect a little of that signal, and their motion shifts the reflection's
frequency by up to a few hundred hertz. The software looks for those shifted echoes beside the pilot, and
uses ADS-B as the answer key.

**In short**

| Question | Answer today |
| --- | --- |
| Does it detect aircraft? | Yes. 10 of 14 passes within 1.5 km matched |
| How far, when ADS-B says where to look? | About 1.3 km for a small single-engine aircraft, 13 km for an airliner (calculated, in the antenna's good directions) |
| How far, as a radar on its own? | About 300 m and 2 km (calculated) |
| Beam width | About 75° left to right, and at least that up and down, both front and back (calculated from the panel's size, not measured) |
| What limits it? | The TV station's direct signal, not receiver sensitivity |
| What can it measure? | Doppler shift only: no distance, direction or height |

Next steps are in the [roadmap](passive-radar-roadmap.md).

## Setup

```mermaid
flowchart LR
    TV[TV station] -- direct signal --> ANT[Flat panel TV antenna]
    TV --> AC[Aircraft] -- echo, Doppler shifted --> ANT
    ANT -- coax, F to SMA adapter --> SDR[RTL-SDR dongle]
    SDR -- USB --> PC[Computer running doppler.py]
    AC -- ADS-B 1090 MHz --> LOG[ADS-B receiver and departure_logger.py]
    LOG -- predicted Doppler --> PC
```

| Part | What we use | Notes |
| --- | --- | --- |
| Antenna | Indoor flat panel TV antenna, 11.5 × 9 inches (292 × 229 mm), temporarily mounted outside | Wide side level, cable at the bottom, face leaned back toward the sky |
| Amplifier | None | The panel came with a USB-powered one. It was removed: it boosts station and echoes alike, and can overload the dongle |
| Receiver | RTL-SDR Blog V3 (a V4 also works) | 8-bit samples at 1.024 MHz. Only 4 kHz around the pilot is kept |
| Computer | Laptop | `doppler.py` records about 115 MB an hour |
| Answer key | Existing ADS-B receiver | `adsb/departure_logger.py` logs positions |

**Aiming.** Point one *edge* of the panel at the TV tower, so the station falls in the antenna's weakest
direction, and turn the face toward the aircraft. Then make small turns and keep the position with the
lowest station level from `pilot_scan.py --channels N`. Fix the mount firmly and mark its position: a
few degrees changes how much of the station gets in, and runs with different aims cannot be compared.

**Choosing a station.** It needs a pilot (ATSC 1.0, not 3.0). Among stations of similar power and distance,
pick the one that arrives *weakest*. A one-hour run on a station about 30 dB stronger at the antenna
matched 0 of 165 passes.

The station, compass directions and site are left out on purpose, because together they reveal where the
antenna is.

### Photos

**Current mount:** a flat plywood board with a wooden prop, holding the panel's face 30° above the horizon.

![White flat panel antenna taped to a sloping plywood board on a wooden table, cable at the bottom](images/mount-front.jpg)

![The same mount from the side, showing the slope and the prop behind it](images/mount-side.jpg)

**First mount:** the panel taped to a deck chair. All the [results below](#results-so-far) come from before the
plywood mount. The panel was bent, its angle was unknown, it was easily knocked, and a metal grill stood right
behind it when this was taken.

![White flat panel antenna taped to the leaning back of a wooden chair, with a metal grill behind](images/panel-on-chair.jpg)

The receiver, with the antenna cable on the left and USB on the right.

![RTL-SDR Blog V3 dongle between a coax adapter and a USB adapter](images/dongle.jpg)

### Mount

What a good mount does, most important first. The plywood mount covers 2 to 4 and uses little metal. It has
no turntable, so mark the base's position on the table and weigh or clamp it down. A house wall and glass doors stand
behind it, so expect to see little in that direction.

1. **Turn finely left and right, and lock.** This sets how much of the station gets in. Calculated rejection is 24 dB
   with the panel's edge 5° from the tower and 18 dB at 10°.
2. **Keep the panel's width level,** to a degree or two. The panel should lean about the line that points at the tower.
   Leaning it then leaves the blind spot on the station.
3. **Face 30° above the horizon,** which means leaning the panel back 30° from vertical, or 60° from a level
   surface. Make it adjustable from 15° to 45° if that is easy.
4. **Hold the panel flat,** on foam board, plywood or corrugated plastic.
5. **Avoid metal** in the mount, and stay 2 m or more from grills, railings and gutters. They reflect the
   station into the front of the antenna and fill in the blind spot.

Why 30°: this table is calculated for a flat sheet 9 inches tall, the narrower of the two beams expected
[below](#beam-width). The real losses may be smaller.

| Face above horizon | Loss at 5° up | at 40° | at 60° | Overhead |
| --- | --- | --- | --- | --- |
| 15° | 0.2 dB | 1.3 dB | 4.4 dB | 14 dB |
| **30°** | **1.3 dB** | **0.2 dB** | **1.9 dB** | **8 dB** |
| 45° | 3.4 dB | 0.1 dB | 0.5 dB | 4.4 dB |
| 60° | 6.7 dB | 0.8 dB | 0.0 dB | 1.9 dB |

Distant aircraft sit low and are the faintest, so they should lose the least. Aircraft overhead are close, with
signal to spare. Of our 14 close passes, 12 were below 60° at their closest. From 25° to 40° the
loss stays under 3 dB for anything between 5° and 60° up, so a known and repeatable angle matters more than the exact one.

## Results so far

From 90 minutes of daytime recordings with one fixed aim. A match is a `doppler.py` score of 5 or more.

| Closest distance | Matched |
| --- | --- |
| Under 1.5 km | 10 of 14 |
| 1.5 to 4 km | 1 of 7 |
| 4 to 10 km, in one sector 15° to 66° to one side of the panel's face | 10 of 30 |
| 4 to 10 km, all other directions | 0 of 31 |

- Direction matters more than distance. Airliners under 3 km away were missed in the direction of the
  panel's edge, while small aircraft about 6 km away were found in the good sector.
- Reversing the predicted Doppler removed every match in the first recording, and about 0.3% of
  deliberately wrong times scored 5 or more. The matches are therefore not chance.
- The samples are small, and the mount has since moved. Treat these as a first look.

## The radar equation

A normal radar's echo depends on its transmitter's power. Here the station also arrives directly, and
that direct signal is both our reference and our noise. So the useful question is how strong the echo is
*compared with the direct signal*. The bistatic (separate transmitter and receiver) radar equation gives:

```
echo       RCS         L²      gain toward aircraft
------ = --------- × ------ × ----------------------
direct   4 π Rr²      Rt²      gain toward station
```

`Rr` is aircraft to antenna, `Rt` is tower to aircraft, `L` is tower to antenna, and `RCS` is the
aircraft's radar cross section. When the aircraft is much closer to us than the tower is, `Rt` ≈ `L` and
that term drops out. **The station's power and distance then do not matter.** What remains is the aircraft's
size, its distance, and the last term, called the *antenna advantage* below.

### What hides the echo

The station's own data surrounds the pilot like noise.

| Step | Value |
| --- | --- |
| Data power above the pilot ([ATSC A/53](https://www.atsc.org/wp-content/uploads/2015/03/a_53-Part-2-2011.pdf)) | +11.3 dB |
| Spread over the 5.38 MHz signal | −67.3 dB |
| Pilot sits on the band's sloping edge, at half power | −3 dB |
| **Noise in 1 Hz, relative to the pilot** | **−59 dB** |
| In one 0.5 s window (3 Hz wide) | −54 dB |

Clean recordings measure −54 dB, exactly this limit. The station is the noise, so an amplifier or more
gain cannot help. Rejecting the station can.

### How strong an echo must be

- **Following an ADS-B track:** about −52 dB at 1 km and −56 dB at 5 km. This comes from simulated 100 kt
  passes run through `doppler.py`, and is good to about 1 dB. Farther aircraft stay in view longer, so more
  windows are averaged.
- **Radar alone:** about −41 dB, to stand 13 dB above the noise in one window.

### Antenna advantage: about 20 dB

Working backwards from the 14 passes within 1.5 km gives RCS and antenna advantage *together*: a median of
21 dB, ranging from 13 to 28. With the textbook 1 m² for a small aircraft, the advantage is about 20 dB.
That is plausible: a dipole-like antenna turned within 10° of its null rejects the station by 18 dB or more.

### Range and target size

RCS values are [Skolnik's textbook examples](https://www.ll.mit.edu/media/6956), meant for microwave radar.

| Target | RCS | Range with ADS-B | Range alone |
| --- | --- | --- | --- |
| Small single-engine aircraft | 1 m² | 1.3 km | 330 m |
| Small business jet | 2 m² | 2.0 km | 460 m |
| Medium airliner | 40 m² | 13 km | 2.1 km |
| Jumbo jet | 100 m² | 21 km | 3.2 km |

| Distance | Smallest target with ADS-B | Smallest target alone |
| --- | --- | --- |
| 500 m | 0.25 m² | 2.4 m² |
| 1 km | 0.7 m² | 9.5 m² |
| 2 km | 2 m² | 38 m² |
| 5 km | 8 m² | 240 m² |
| 10 km | 25 m² | 1,100 m² |

![Smallest detectable radar cross section against distance, with and without ADS-B](images/detection-limit.png)

The antenna decides most of this. In a direction where the antenna advantage is 0 dB, the ADS-B range falls to
60 m for a small aircraft and 680 m for an airliner. With 30 dB it would be 5.7 km and 37 km.

### How far to trust this

- **The small-aircraft range is partly circular.** The 20 dB was fitted to those same close passes.
- **It misses something beyond 4 km.** In the good sector, 6 of 15 Cessna 172s about 6 km away matched. The
  calculation says they should be about 10 dB too weak. Possible reasons are more antenna gain at low angles,
  ground reflections, or a brief strong flash when an aircraft is side-on. We have not tested these.
- **It is optimistic for airliners.** It says any airliner within 13 km should show, but only 3 of 7 in the good
  sector did.
- **RCS is not one number.** It changes by 10 dB or more with viewing angle, and is less well known at UHF, where an
  aircraft is only some 10 to 100 wavelengths long.
- **Some Doppler shifts are hidden.** Within 15 Hz of the pilot nothing is scored, so an aircraft whose total
  path is momentarily not changing disappears. Fast jets can also exceed the ±300 Hz shown by default.

`python passive/radar_equation.py` prints these tables, and `--plots docs/images` redraws the charts.

## Beam width

Not measured yet. This is what an antenna of this size should do.

At about 560 MHz the wavelength is 0.54 m, so the panel is 0.55 wavelengths wide and 0.43 tall. An antenna that
small cannot form a narrow beam. We do not know the shape of the metal inside, so the table covers two
possibilities: a dipole lying along the width, and a sheet driven evenly all over.

| Direction | Expected |
| --- | --- |
| Across its width (left to right) | 76° between half-power points as a dipole, 68° as a sheet |
| Across its height (up and down) | 75° as a sheet, no clear edge as a dipole |
| Front to back | About equal, because there is no reflector |
| Toward either edge | Weak: 18 dB down at 10° from the edge, 12 dB at 20° (dipole) |

![Assumed antenna pattern: broad lobes to the front and back, nulls at both edges](images/beam-pattern.png)

- The width of the beam does not locate an aircraft. A detection could be anywhere in front or behind.
- Pointing one edge at the station also makes the *opposite* edge blind.
- This partly fits our results. Misses gather toward the edges, but the pattern does not explain why nothing
  was found behind the panel. The building, or the metal grill if it stood there during those runs, may block it.

### Measuring it

About 30 minutes, with nothing new to buy:

1. Outdoors and clear of metal, set the panel upright and mark 15° steps on the mount.
2. Pick a strong station. At each step run
   `python passive/pilot_scan.py --channels N --csv pilot_scan_beam_ANGLE.csv` and note `level_db`. Stand in the same
   place each time.
3. Go all the way round. The beam width is the angle between the two points 3 dB below the peak. The nulls,
   and any difference between front and back, show up too.

Reflections will fill in the nulls somewhat, which is also what happens in use. Git ignores `pilot_scan*.csv`; keep the
compass directions out of the repository and publish only angles relative to the peak.
