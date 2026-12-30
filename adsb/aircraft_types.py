"""Look up aircraft types by their ICAO hex address.

Some ADS-B feeds leave the type out. This uses the public database that tar1090 maintains
(https://github.com/wiedehopf/tar1090-db, about 9 MB). Download it once, and again now and then to
pick up new aircraft:

    python adsb/aircraft_types.py

The whole database is downloaded, so nothing reveals which aircraft were seen.
"""

from __future__ import annotations

import gzip
import os
import shutil
import sys
import urllib.request

URL = "https://raw.githubusercontent.com/wiedehopf/tar1090-db/csv/aircraft.csv.gz"
PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "aircraft.csv.gz")


def load(path: str = PATH) -> dict[str, str]:
    """{hex address: ICAO type code, such as C172}. Empty if the database was not downloaded."""
    types: dict[str, str] = {}
    if os.path.exists(path):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                fields = line.split(";", 4)     # hex; registration; type; flags; description...
                if len(fields) > 2 and fields[2]:
                    types[fields[0].lower()] = sys.intern(fields[2])
    return types


def main() -> int:
    part = PATH + ".part"
    try:
        with urllib.request.urlopen(URL, timeout=60) as r, open(part, "wb") as f:
            shutil.copyfileobj(r, f)
        count = len(load(part))
        if count < 100_000:
            raise ValueError(f"only {count} aircraft in the file")
        os.replace(part, PATH)
    except (OSError, EOFError, ValueError) as e:
        print(f"Could not download the aircraft database: {e}", file=sys.stderr)
        return 1
    finally:
        if os.path.exists(part):
            os.remove(part)
    print(f"Saved types for {count} aircraft to {PATH}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
