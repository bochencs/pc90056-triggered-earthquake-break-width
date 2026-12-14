"""Blind-period adaptation of Yaozhong Shi’s revision_1/recover_ml.py."""

import argparse
import csv
import hashlib
import time
import urllib.request
import xml.etree.ElementTree as ET
from decimal import Decimal
from pathlib import Path

HYS_SHA = "0435c757694bcf75ec53eca97e89c752a3c82d360ab81e413322ee9c20a43844"
SNAPSHOT_SHA = "fd6da9ecf315b088ac5b552cfcc52504772a756662e708b58c96af2063a31819"
BASE = "https://service.scedc.caltech.edu/fdsnws/event/1/query?eventid="
EVENT_ID = "{http://anss.org/xmlns/catalog/0.1}eventid"


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def select(path):
    if sha256(path) != HYS_SHA:
        raise ValueError("Expected the 27 February 2026 HYS catalog")
    rows = {}
    with path.open(encoding="ascii") as f:
        for line in f:
            year = int(line[:4])
            if not (2023 <= year <= 2025 and line[178:180] == "le"):
                continue
            typ, method = line[181].strip(), line[183:185]
            if typ == "l":
                continue
            t = line.split()
            lat, lon, m = float(t[7]), float(t[8]), float(t[10])
            if not (33 <= lat < 35.5 and -119.5 <= lon < -115.5 and m >= 1.50):
                continue
            if method == "gc":
                ok = 0 <= float(t[19]) < 1
            elif method in ("1d", "3d") and t[-2:] == ["le", method]:
                ok = 0 <= float(t[-5]) < 2 and 0 <= float(t[-3]) < 0.40
            else:
                raise ValueError(f"Unexpected record format, event {t[6]}")
            if ok:
                eid = int(t[6])
                if eid in rows:
                    raise ValueError(f"Duplicate HYS ID {eid}")
                rows[eid] = (year, typ, method, m)
    if not rows:
        raise ValueError("HYS selection differs from the archived crosswalk")
    return rows


def get_batch(batch, cache):
    url = BASE + ",".join(map(str, batch)) + "&includeallmagnitudes=true&format=xml"
    path = cache / (hashlib.sha256(url.encode()).hexdigest() + ".xml")
    if not path.exists():
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
        ET.fromstring(data)
        path.write_bytes(data)
        time.sleep(0.5)
    out = {}
    for e in ET.parse(path).findall(".//{*}event"):
        eid = int(e.attrib[EVENT_ID])
        if eid not in batch or eid in out:
            raise ValueError(f"Unexpected event ID {eid}")
        pref = e.findtext("{*}preferredMagnitudeID")
        ml = [
            m
            for m in e.findall("{*}magnitude")
            if m.findtext("{*}type", "").lower() == "ml"
            and m.findtext("{*}creationInfo/{*}agencyID") == "CI"
        ]
        if not ml:
            out[eid] = ("", "", "")
            continue
        if len(ml) > 1:
            raise ValueError(
                f"Several CI local magnitudes for {eid}, inspect revisions"
            )
        public_id = ml[0].attrib["publicID"]
        value = ml[0].findtext("{*}mag/{*}value")
        if not Decimal(value).is_finite():
            raise ValueError(f"Nonfinite local magnitude for {eid}")
        out[eid] = (value, public_id.split("=")[-1], public_id == pref)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("output", type=Path, help="new output CSV filename")
    parser.add_argument("--cache", type=Path, default=Path("fdsn-cache"))
    args = parser.parse_args()
    rows = select(args.catalog)
    args.cache.mkdir(parents=True, exist_ok=True)
    ids = sorted(rows)
    found = {}
    for start in range(0, len(ids), 150):
        found.update(get_batch(ids[start : start + 150], args.cache))
    print("No SCEDC event returned", sorted(set(ids) - found.keys()))
    print("Event without CI Ml", sorted(i for i, v in found.items() if not v[0]))
    with args.output.open("x", encoding="ascii", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["event_id", "year", "type", "method", "hys_m", "ml", "ml_id", "preferred"]
        )
        for i in ids:
            w.writerow((i, *rows[i], *found.get(i, ("", "", ""))))
    with Path("linked_ml.csv").open() as source, args.output.open() as extra, Path(
        "crosswalk.csv"
    ).open("x") as target:
        target.write(source.read())
        next(extra)
        target.write(extra.read())
    digest = sha256(args.output)
    print("CSV SHA-256", digest)
    if sha256(Path("linked_ml.csv")) != SNAPSHOT_SHA:
        raise SystemExit(
            "The result differs from 14 December 2026. Check SCEDC revisions."
        )


if __name__ == "__main__":
    main()
