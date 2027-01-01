"""Range and target-size estimates for the TV pilot radar, from the bistatic radar equation.

    python passive/radar_equation.py                      # tables
    python passive/radar_equation.py --plots docs/images  # also draws the two charts (needs matplotlib)

docs/passive-radar.md explains the method. Nothing here depends on where the receiver is: the
echo is compared with the station's direct signal, so the station's power cancels out and its
distance barely matters. 30 km is used as a round number.
"""

from __future__ import annotations

import argparse
import math
import os
import statistics

C = 299_792_458.0
PILOT_HZ = 560e6            # a mid-UHF channel
PANEL_M = (0.292, 0.229)    # width and height of our panel: 11.5 x 9 inches
TOWER_M = 30_000.0          # round number, not the real distance

# The station's own data is the noise that hides echoes. Its data carries 11.3 dB more power than the
# pilot (ATSC A/53), spread over 5.38 MHz, and is 3 dB down at the band edge where the pilot sits.
FLOOR_DBC_HZ = 11.3 - 10 * math.log10(5.381e6) - 3.0
WINDOW_S = 0.5              # doppler.py's default
HANN_ENBW = 1.5             # noise bandwidth of its window, in bins
BLIND_SNR_DB = 13.0         # one cell standing this far above the noise is a detection without ADS-B

ADVANTAGE_DB = 20.0         # aircraft gain minus station gain: fitted to our detections, see the doc

TARGETS = (                 # Skolnik's textbook microwave values, m^2
    ("Small single-engine aircraft", 1.0),
    ("Small business jet", 2.0),
    ("Medium airliner", 40.0),
    ("Jumbo jet", 100.0),
)

# Closest range (km) and doppler.py score of our 14 passes within 1.5 km, sorted by range.
NEAR_PASSES = ((0.4, 56), (0.5, 11.4), (0.5, 35), (0.5, 47), (0.6, 30), (0.7, 2.5), (0.7, 6.6),
               (0.9, 2.6), (1.0, 1.7), (1.0, 8.3), (1.1, 4.3), (1.1, 12.8), (1.4, 6.3), (1.4, 24))


def db(x: float) -> float:
    return 10 * math.log10(x)


def echo_dbc(rcs_m2: float, range_m: float, advantage_db: float = ADVANTAGE_DB,
             tower_m: float = TOWER_M) -> float:
    """Echo power relative to the pilot as received directly. The aircraft is square to the tower."""
    tx_m = math.hypot(tower_m, range_m)
    return db(rcs_m2 / (4 * math.pi * range_m ** 2)) + 2 * db(tower_m / tx_m) + advantage_db


def floor_dbc(window_s: float = WINDOW_S) -> float:
    """Background in one cell of the Doppler picture, relative to the pilot."""
    return FLOOR_DBC_HZ + db(HANN_ENBW / window_s)


def needed_aided_dbc(range_m: float) -> float:
    """Weakest echo that scores 5 when ADS-B says where to look.

    Fitted, to about 1 dB, to simulated 100 kt passes at 0.5 to 6 km put through doppler.py. Farther
    aircraft stay in view longer, so more windows are averaged."""
    return -52.5 - 5 * math.log10(range_m / 1000)


def needed_blind_dbc(range_m: float = 0.0) -> float:
    """Weakest echo that stands out in a single cell, with no ADS-B to help."""
    return floor_dbc() + BLIND_SNR_DB


def max_range_m(rcs_m2: float, needed=needed_aided_dbc, advantage_db: float = ADVANTAGE_DB) -> float:
    lo, hi = 1.0, 1e6
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if echo_dbc(rcs_m2, mid, advantage_db) >= needed(mid):
            lo = mid
        else:
            hi = mid
    return lo


def min_rcs_m2(range_m: float, needed=needed_aided_dbc, advantage_db: float = ADVANTAGE_DB) -> float:
    return 10 ** ((needed(range_m) - echo_dbc(1.0, range_m, advantage_db)) / 10)


def rcs_plus_advantage_db(range_m: float, score: float) -> float:
    """What a measured score implies for RCS (dBsm) + antenna advantage (dB). Score follows echo power."""
    return needed_aided_dbc(range_m) + db(score / 5) - echo_dbc(1.0, range_m, 0.0)


def dipole_db(angle_deg: float) -> float:
    """Gain of a thin dipole as long as the panel is wide, relative to its peak, by angle from its long axis."""
    a = math.radians(angle_deg)
    if abs(math.sin(a)) < 1e-9:
        return -math.inf
    half = math.pi * PANEL_M[0] * PILOT_HZ / C
    ratio = (math.cos(half * math.cos(a)) - math.cos(half)) / (math.sin(a) * (1 - math.cos(half)))
    return 20 * math.log10(max(abs(ratio), 1e-9))


def sheet_db(size_m: float, off_face_deg: float) -> float:
    """Gain of an evenly driven sheet of this size, relative to its peak, by angle from its face."""
    a = math.radians(off_face_deg)
    x = math.pi * size_m * PILOT_HZ / C * math.sin(a)
    return 20 * math.log10(max(abs((math.sin(x) / x if x else 1.0) * math.cos(a)), 1e-9))


def beamwidth_deg(pattern=lambda off_face: dipole_db(90 - off_face)) -> float:
    """Angle between the half-power points of a pattern given by angle from the panel's face."""
    a = 0.0
    while pattern(a) > -3.0103:
        a += 0.01
    return 2 * a


def km(m: float) -> str:
    return f"{m / 1000:.1f} km" if m >= 1000 else f"{round(m, -1):.0f} m"


def tables() -> None:
    lam = C / PILOT_HZ
    print(f"Wavelength {lam:.2f} m. Station's own noise beside the pilot: {FLOOR_DBC_HZ:.0f} dB in 1 Hz, "
          f"{floor_dbc():.0f} dB in one {WINDOW_S:g} s window.")
    fits = [rcs_plus_advantage_db(r * 1000, s) for r, s in NEAR_PASSES]
    print(f"RCS + antenna advantage from {len(fits)} passes within 1.5 km: median {statistics.median(fits):.0f} dB, "
          f"range {min(fits):.0f} to {max(fits):.0f} dB.")
    print("\nEcho strength relative to the direct pilot, dB")
    ranges = (500, 1000, 2000, 5000, 10000)
    print(f"{'':<30}" + "".join(f"{km(r):>9}" for r in ranges))
    for name, rcs in TARGETS:
        print(f"{name:<30}" + "".join(f"{echo_dbc(rcs, r):>9.0f}" for r in ranges))
    print(f"{'needed with ADS-B':<30}" + "".join(f"{needed_aided_dbc(r):>9.0f}" for r in ranges))
    print(f"{'needed without':<30}" + "".join(f"{needed_blind_dbc(r):>9.0f}" for r in ranges))
    print("\nLargest range:             with ADS-B   without   with ADS-B, antenna advantage 0 dB / 30 dB")
    for name, rcs in TARGETS:
        print(f"{name:<30}{km(max_range_m(rcs)):>7}{km(max_range_m(rcs, needed_blind_dbc)):>10}"
              f"{km(max_range_m(rcs, advantage_db=0)):>17} / {km(max_range_m(rcs, advantage_db=30))}")
    print("\nSmallest target, m^2:   with ADS-B   without")
    for r in ranges:
        print(f"{km(r):<24}{min_rcs_m2(r):>10.2g}{min_rcs_m2(r, needed_blind_dbc):>10.2g}")
    width, height = (beamwidth_deg(lambda a, size=size: sheet_db(size, a)) for size in PANEL_M)
    print(f"\nBeam across the width: {beamwidth_deg():.0f} deg as a dipole, {width:.0f} deg as a sheet. "
          f"Up and down: {height:.0f} deg as a sheet, no edge as a dipole.")
    print("Rejection "
          + ", ".join(f"{-dipole_db(a):.0f} dB at {a} deg" for a in (5, 10, 20, 30)) + " from the axis.")


INK, MUTED, GRID = "#191919", "#666666", "#e5e5e5"
BLUE, ORANGE = "#257de0", "#f47230"


def plots(folder: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(folder, exist_ok=True)
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained", facecolor="white")
    r = [200 * 1.05 ** i for i in range(81)]
    for needed, color, label in ((needed_aided_dbc, BLUE, "Following an ADS-B track"),
                                 (needed_blind_dbc, ORANGE, "Radar alone, one 0.5 s window")):
        ax.plot([x / 1000 for x in r], [min_rcs_m2(x, needed) for x in r], color=color, lw=2, label=label)
    for name, rcs in TARGETS:
        ax.axhline(rcs, color=MUTED, lw=0.8, ls=(0, (2, 3)), zorder=0)
        ax.annotate(name, (10, rcs), xytext=(6, 0), textcoords="offset points", va="center", color=INK,
                    fontsize=9, annotation_clip=False)
    ax.set(xscale="log", yscale="log", xlim=(0.2, 10), ylim=(0.05, 300))
    ax.set_xticks([0.2, 0.5, 1, 2, 5, 10], ["0.2", "0.5", "1", "2", "5", "10"])
    ax.set_yticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    ax.minorticks_off()
    ax.set_xlabel("Distance from the antenna (km)", color=MUTED)
    ax.set_ylabel("Smallest detectable radar cross section (m²)", color=MUTED)
    ax.set_title("Calculated detection limit, antenna advantage 20 dB", loc="left", color=INK, fontsize=11)
    ax.legend(frameon=False, loc="lower right", labelcolor=INK)
    ax.grid(color=GRID, lw=0.8)
    style(ax)
    fig.savefig(os.path.join(folder, "detection-limit.png"), dpi=150)

    fig, ax = plt.subplots(figsize=(7, 6), layout="constrained", facecolor="white",
                           subplot_kw={"projection": "polar"})
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    deg = [i / 2 for i in range(721)]
    ax.plot([math.radians(d) for d in deg], [max(dipole_db(d + 90), -30) for d in deg], color=BLUE, lw=2)
    half = beamwidth_deg() / 2
    for centre in (0, 180):
        ax.fill_between([math.radians(centre + d) for d in range(-round(half), round(half) + 1)], -30, 0,
                        color=BLUE, alpha=0.12, lw=0)
    ax.set(ylim=(-30, 0))
    ax.set_yticks([-20, -10, -3], ["−20", "−10", "−3 dB"], color=MUTED, fontsize=8)
    ax.set_rlabel_position(52)
    ax.set_xticks([math.radians(d) for d in range(0, 360, 45)],
                  ["Panel face", "45°", "Edge:\naim at station", "135°", "Back", "135°", "Other edge", "45°"], color=INK)
    ax.grid(color=GRID, lw=0.8)
    ax.spines["polar"].set_visible(False)
    ax.set_title(f"Assumed pattern, seen along the panel's width.\nShaded: {2 * half:.0f}° beams, front and back",
                 loc="left", color=INK, fontsize=11)
    fig.savefig(os.path.join(folder, "beam-pattern.png"), dpi=150)
    print(f"Saved detection-limit.png and beam-pattern.png in {folder}")


def style(ax) -> None:
    ax.tick_params(colors=MUTED, length=0)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_visible(False)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plots", metavar="FOLDER", help="also draw the charts here")
    a = ap.parse_args(argv)
    tables()
    if a.plots:
        plots(a.plots)


if __name__ == "__main__":
    main()
