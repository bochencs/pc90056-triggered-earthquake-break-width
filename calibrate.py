import json, math
from pathlib import Path
import numpy as np
from profile_fit import names, widths

periods = ["dev", "blind", "combined"]
labels = (
    names
    + ["weak", "physical_null", "complete_null"]
    + [f"mag{value}" for value in [0.05, 0.1, 0.15, 0.2]]
    + [f"km{value}" for value in [0.5, 1, 2]]
    + ["strong", "mild", "bg_low", "bg_high"]
    + ["H" + name for name in names]
)

labels += ["P" + name for name in names[:-1]] + ["Pweak"]


def confidence(scores, critical):
    margin = np.asarray(scores) - critical
    knots = np.r_[np.array(widths) / (1 + np.array(widths)), 1.0]

    def unpack(value):
        return round(float(value / (1 - value)), 6) if value < 1 else "infinity"

    intervals = []
    for idx in range(15):
        left, right = knots[idx : idx + 2]
        first, last = margin[idx : idx + 2]
        if min(first, last) > 0:
            continue
        if max(first, last) > 0:
            root = left + (right - left) * first / (first - last)
            if first > 0:
                left = root
            else:
                right = root
        if intervals and intervals[-1][1] == unpack(left):
            intervals[-1][1] = unpack(right)
        else:
            intervals.append([unpack(left), unpack(right)])
    return dict(no_break=bool(margin[-1] <= 0), intervals=intervals)


def rate(indicator):
    estimate = float(np.mean(indicator))
    return [estimate, math.sqrt(estimate * (1 - estimate) / len(indicator))]


def summarize(raw):
    assert raw.shape == (9040, 61) and np.isfinite(raw).all()
    groups = [raw[raw[:, 0] == key] for key in range(62)]
    for key, group in enumerate(groups):
        assert np.array_equal(
            group[:, 1],
            np.arange(200 if key < 19 or key >= 46 else 40 if key < 30 else 100),
        )
    result = {}
    for number, period in enumerate(periods):
        start = 10 + 17 * number
        stats = [
            np.c_[group[:, start : start + 15], group[:, start + 16]]
            for group in groups
        ]

        def threshold(hyp, split):
            def quant(key, col):
                values = stats[key][:, col]
                values = values[: len(values) // 2] if split else values
                return np.sort(values)[math.ceil(0.95 * (len(values) + 1)) - 1]

            base = 30 if hyp else 0
            limits = [quant(base + idx, idx) for idx in range(16)]
            if not hyp:
                limits[0] = max(limits[0], quant(16, 0))
            return limits

        output = {}
        for hyp in [False, True]:
            calibrated = threshold(hyp, True)
            final = threshold(hyp, False)
            output["H" if hyp else "Q"] = dict(final=final, split=calibrated)
            for key in (range(30, 46) if hyp else range(30)):
                truth = (
                    key - 30
                    if hyp
                    else key if key < 16 else 15 if key in [17, 18, 26, 27] else 0
                )
                skip = len(groups[key]) // 2 if key < 17 or hyp else 0
                reject = stats[key][skip:] > calibrated
                group = groups[key]
                row = {
                    "validation": len(reject),
                    "retain_index": rate(~reject[:, truth]),
                    "reject_sharp": rate(reject[:, 0]),
                    "reject_null": rate(reject[:, 15]),
                }
                for col, name in [
                    (2, "history"),
                    (3, "dev_n"),
                    (4, "blind_n"),
                    (5, "hour_n"),
                    (7, "delta"),
                    (8, "outside_hour"),
                    (9, "outside_day"),
                    (start + 15, "gain"),
                ]:
                    values = group[:, col]
                    row[name] = [
                        values.mean(),
                        values.std(ddof=1) / np.sqrt(len(values)),
                    ]
                row["early_fraction"] = group[:, 6].sum() / group[:, 5].sum()
                output[labels[key]] = row
        indices = list(range(46, 61)) + [17, 61]

        def envelope(split):
            size = 100 if split else 200

            def limit(key, column):
                return np.sort(stats[key][:size, column])[
                    math.ceil(0.95 * (size + 1)) - 1
                ]

            cuts = [limit(key, idx) for idx, key in enumerate(indices[:16])]
            cuts[0] = max(cuts[0], limit(61, 0))
            return np.maximum(cuts, output["Q"]["split" if split else "final"]).tolist()

        output["envelope"] = dict(final=envelope(False), split=envelope(True))
        for idx, key in enumerate(indices):
            reject = stats[key][100:] > output["envelope"]["split"]
            group = groups[key]
            output["envelope"][labels[key]] = dict(
                retain_index=rate(~reject[:, idx % 16]),
                reject_sharp=rate(reject[:, 0]),
                reject_null=rate(reject[:, 15]),
                early_fraction=group[:, 6].sum() / group[:, 5].sum(),
                gain=group[:, start + 15].mean(),
                delta=group[:, 7].mean(),
            )
        result[period] = output
    return result


if __name__ == "__main__":
    if Path("main.txt").exists():
        raw = np.vstack(
            [
                np.loadtxt(name + ".txt")
                for name in ["main", "stress", "hyper", "physical"]
            ]
        )
        np.savez_compressed("runs.npz", runs=raw)
    else:
        raw = np.load("runs.npz")["runs"]
    Path("calibration.json").write_text(
        json.dumps(summarize(raw), indent=1, allow_nan=False)
    )
