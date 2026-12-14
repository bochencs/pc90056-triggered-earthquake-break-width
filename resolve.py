"""Resume a stopped query: retain HYS for nonunique CI ML per the proposal."""

import csv, hashlib, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import recover_ml as service

catalog, cache = map(Path, sys.argv[1:])
cache.mkdir(exist_ok=True)
rows = service.select(catalog)
ids = sorted(rows)
found = {}
ambiguous = {}
for start in range(0, len(ids), 150):
    batch = ids[start : start + 150]
    try:
        found.update(service.get_batch(batch, cache))
    except ValueError as error:
        if not str(error).startswith("Several CI local magnitudes"):
            raise
        url = (
            service.BASE
            + ",".join(map(str, batch))
            + "&includeallmagnitudes=true&format=xml"
        )
        path = cache / (hashlib.sha256(url.encode()).hexdigest() + ".xml")
        for event in ET.parse(path).findall(".//{*}event"):
            eid = int(event.attrib[service.EVENT_ID])
            assert eid in batch and eid not in found
            ml = [
                mag
                for mag in event.findall("{*}magnitude")
                if mag.findtext("{*}type", "").lower() == "ml"
                and mag.findtext("{*}creationInfo/{*}agencyID") == "CI"
            ]
            found[eid] = ("", "", "")
            if len(ml) == 1:
                public = ml[0].attrib["publicID"]
                value = ml[0].findtext("{*}mag/{*}value")
                assert service.Decimal(value).is_finite()
                found[eid] = (
                    value,
                    public.split("=")[-1],
                    public == event.findtext("{*}preferredMagnitudeID"),
                )
            if len(ml) > 1:
                ambiguous[eid] = [
                    (
                        mag.attrib["publicID"].split("=")[-1],
                        mag.findtext("{*}mag/{*}value"),
                    )
                    for mag in ml
                ]
print(
    "ambiguous",
    ambiguous,
    "absent",
    sorted(set(ids) - found.keys()),
    "no ML",
    [eid for eid, match in found.items() if not match[0] and eid not in ambiguous],
)
with Path("crosswalk.csv").open("x", newline="") as stream:
    stream.write(Path("linked_ml.csv").read_text())
    writer = csv.writer(stream, lineterminator="\n")
    for eid in ids:
        writer.writerow((eid, *rows[eid], *found.get(eid, ("", "", ""))))
