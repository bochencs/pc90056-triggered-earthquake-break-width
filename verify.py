import csv, gzip, hashlib, json, sys
from pathlib import Path
import numpy as np
from calibrate import summarize, confidence
from profile_fit import law, names, statistic

for manifest in [
    "FROZEN_PIPELINE.sha256",
    "LINKAGE.sha256",
    "INPUTS.sha256",
    "SHA256SUMS",
]:
    for line in Path(manifest).read_text().splitlines():
        digest, name = line.split()
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == digest, name
raw = np.load("runs.npz")["runs"]
cal = summarize(raw)
assert json.dumps(cal, sort_keys=True) == json.dumps(
    json.load(open("calibration.json")), sort_keys=True
)
results = json.load(open("evaluation.json"))
history = list(csv.DictReader(open("history.csv")))
ids = [int(row["id"]) for row in history]
assert len(set(ids)) == len(ids) == 21150
links = {int(row["event_id"]): row for row in csv.DictReader(open("crosswalk.csv"))}
assert len(links) == 1827 and set(links) == {
    int(row["id"]) for row in history if row["type"] != "l"
}
for row in history:
    value = links.get(int(row["id"]), {}).get("ml", "")
    assert int(row["linked100"]) == (
        round(float(value) * 100) if value else int(row["hys100"])
    )
expected = [
    int(row["id"])
    for row in history
    if row["target"] == "1" and int(row["year"]) >= 2019
]
if len(sys.argv) > 1:
    data, _ = law.read_catalog(Path(sys.argv[1]))
    np.testing.assert_array_equal(data["event_id"], ids)
    data["linked"] = np.array([int(row["linked100"]) for row in history])
    for key, field in [("mag100", "hys100"), ("target", "target"), ("year", "year")]:
        np.testing.assert_array_equal(data[key], [int(row[field]) for row in history])
for mode in ["linked", "hys", "hyperbolic"]:
    with gzip.open(mode + ".csv.gz", "rt") as stream:
        header = next(csv.reader(stream))
        table = np.loadtxt(stream, delimiter=",")
    assert header[4:] == names + ["linear_slope", "common"]
    np.testing.assert_array_equal(table[:, 0], expected)
    quarter = table[:, 1].astype(int)
    scores = table[:, 4:]
    assert np.isfinite(scores).all() and scores.max() < 0
    for label, row in results[mode]["periods"].items():
        period, cut = label.split("_")
        mask = {"dev": quarter < 16, "blind": quarter >= 16, "combined": quarter >= 0}[
            period
        ]
        if cut != "all":
            mask &= table[:, header.index(cut)] == 0
        assert int(mask.sum()) == row["count"]
        blocks = np.transpose(
            [
                np.bincount(
                    quarter[mask], weights=(score - scores[:, 0])[mask], minlength=28
                )
                for score in scores.T
            ]
        )
        np.testing.assert_allclose(
            -blocks.sum(0), [row["sharp_minus"][name] for name in header[4:]], atol=1e-8
        )
        test = statistic(blocks[:, :16])
        np.testing.assert_allclose(test, row["T"], atol=1e-9)
        assert (
            confidence(test, cal[period]["H" if mode == "hyperbolic" else "Q"]["final"])
            == row["set"]
        )
    if len(sys.argv) > 1:
        targets, bg, mix, sources, flags = law.weights(
            data, "expanded" if mode == "hys" else "linked"
        )
        use = data["year"][targets] >= 2019
        bins = data["mag100"][targets[use]] - 150
        np.testing.assert_array_equal(data["event_id"][targets[use]], expected)
        for flag in ["hour", "day"]:
            np.testing.assert_array_equal(
                flags[flag][use], table[:, header.index(flag)]
            )
        weights = mix[use].tocoo()
        background = bg[use]
        for idx, name in enumerate(header[4:]):
            params = results[mode]["parameters"][name]
            if name == "common":
                back, front, _ = law.fixed_law(params)
                mass = background * back[bins] + (1 - background) * front[bins]
            else:
                shape = law.predictor_spec(
                    "H" + name if mode == "hyperbolic" and name[0].isdigit() else name,
                    sources,
                )
                back, front = law.laws(params, shape)
                np.testing.assert_allclose(front.sum(1), 1, atol=1e-12)
                mass = background * back[bins] + np.bincount(
                    weights.row,
                    weights=weights.data * front[weights.col, bins[weights.row]],
                    minlength=len(bins),
                )
            np.testing.assert_allclose(np.log(mass), scores[:, idx], rtol=0, atol=2e-10)
    print(mode, len(expected), "rows verified")
print(len(raw), "refits; manifests and summaries verified")
