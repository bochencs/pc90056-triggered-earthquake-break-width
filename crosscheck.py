import numpy as np
from profile_fit import analyze, law
from datetime import date

time, east, north, mag, target = np.loadtxt("selected.txt").T
edges = [
    (date(year, month, 1) - law.EPOCH).days
    for year in range(2019, 2026)
    for month in [1, 4, 7, 10]
]
quarter = np.searchsorted(edges, time, side="right") - 1
marks = np.rint(mag * 100).astype(int)
data = dict(
    ms=np.rint(time * law.DAY).astype("int64"),
    lat=33 + north / law.K,
    lon=east / law.KX - 119.5,
    linked=marks,
    mag100=marks,
    target=target.astype(bool),
    quarter=quarter,
    year=2019 + quarter // 4,
    cell=(east * 2 / law.KX).astype(int) + 8 * (north * 2 / law.K).astype(int),
    method=np.full(len(mag), "gc"),
    kind=np.full(len(mag), "l"),
)
data["ms"] = time * law.DAY
report = analyze(data)
reference = np.loadtxt("check.txt")
print("delta discrepancy", report["parameters"]["0.0"][2] - reference[7])
for idx, name in enumerate(["dev", "blind", "combined"]):
    row = report["periods"][name + "_all"]
    start = 10 + idx * 17
    print(
        name,
        "max T discrepancy",
        np.max(
            np.abs(
                np.r_[reference[start : start + 15], reference[start + 16]] - row["T"]
            )
        ),
        "gain discrepancy",
        row["sharp_minus"]["no_bend"] - reference[start + 15],
    )
