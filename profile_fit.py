import csv, gzip, json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar, minimize
import law

widths = [
    0,
    0.02,
    0.05,
    0.10,
    0.15,
    0.20,
    0.30,
    0.40,
    0.60,
    0.80,
    1.0,
    1.5,
    2.0,
    3.0,
    5.0,
]
names = [str(float(width)) for width in widths] + ["no_bend"]


def catalog(path):
    data, counts = law.read_catalog(Path(path))
    data["linked"] = law.linked_magnitudes(data)
    return data


def statistic(blocks):
    diff = blocks[:, None, :] - blocks[:, :, None]
    return (diff.sum(0) / np.sqrt(1 + (diff**2).sum(0))).max(1)


def tail_guard(bins, background, sources, sharp):
    def mass(slopes):
        law_grid = np.exp(-np.outer(slopes, law.X))
        return law_grid / law_grid.sum(1, keepdims=True)

    def reference(slopes):
        back, front = mass(slopes)
        return background * back[bins] + (1 - background) * front[bins]

    opt = minimize(
        lambda slopes: -np.log(reference(slopes)).sum(),
        [2.2, 2.2],
        bounds=[(1.1, 4.5)] * 2,
    )
    ref = reference(opt.x)
    weights = np.column_stack(
        [
            np.bincount(bins, weights=component / ref, minlength=300)
            for component in [background, 1 - background]
        ]
    )
    back, front = (mass(np.linspace(1.1, 4.5, 3401)) @ weights).max(0) / (
        1 - 2.99**2 * 1e-6 / 8
    )
    margin = (
        sharp.sum() - np.log(ref).sum() + len(ref) - back - front - np.log(20) - 1e-7
    )
    distance = max(abs(sources.min() - 4.49), abs(sources.max() - 1.50))
    return dict(
        margin=margin,
        tail=(
            max(2 * distance, distance**2 / np.log1p(margin / front))
            if margin > 0
            else None
        ),
    )


def analyze(data, mode="linked", factor=1, hyp=False, save=None, continuous=False):
    targets, bg, mix, sources, flags = law.weights(data, mode, 0, factor)
    train = data["year"][targets] < 2019
    test = targets[~train]
    quarter = data["quarter"][test]
    bins = data["mag100"][targets] - 150
    inputs = bins[train], bg[train], mix[train], sources
    testmix = mix[~train].tocoo()
    pair = bins[~train][testmix.row]
    parameters = {}
    logs = {}

    def fit(name):
        if name in logs:
            return logs[name]
        model = "H" + name if hyp and name[0].isdigit() else name
        if name == "common":
            params = law.fit_fixed(*inputs[:2])
            back, front, _ = law.fixed_law(params)
            mass = (
                bg[~train] * back[bins[~train]] + (1 - bg[~train]) * front[bins[~train]]
            )
        else:
            params = law.fit(model, *inputs).tolist()
            back, front = law.laws(params, law.predictor_spec(model, sources))
            mass = bg[~train] * back[bins[~train]] + np.bincount(
                testmix.row,
                weights=testmix.data * front[testmix.col, pair],
                minlength=len(test),
            )
        parameters[name] = params
        logs[name] = np.log(mass)
        return logs[name]

    columns = names + ["linear_slope", "common"]
    scores = np.array([fit(name) for name in columns]).T
    if save:
        with gzip.open(save + ".csv.gz", "wt") as stream:
            writer = csv.writer(stream)
            writer.writerow(["id", "quarter", "hour", "day", *columns])
            writer.writerows(
                zip(
                    data["event_id"][test],
                    quarter,
                    flags["hour"][~train],
                    flags["day"][~train],
                    *scores.T
                )
            )
    result = {"parameters": parameters, "periods": {}}
    periods = {"dev": quarter < 16}
    if max(quarter) >= 16:
        periods.update(blind=quarter >= 16, combined=quarter >= 0)
    for period, selected in periods.items():
        for exclusion in ["all", "hour", "day"]:
            mask = (
                selected
                if exclusion == "all"
                else selected & (flags[exclusion][~train] == 0)
            )
            blocks = np.array(
                [
                    np.bincount(
                        quarter[mask],
                        weights=(score - scores[:, 0])[mask],
                        minlength=28,
                    )
                    for score in scores.T
                ]
            ).T
            row = dict(
                count=int(mask.sum()),
                sharp_minus=dict(zip(columns, -blocks.sum(0))),
                T=statistic(blocks[:, :16]).tolist(),
            )
            if continuous and exclusion == "all":
                if not hyp:
                    row["guard"] = tail_guard(
                        bins[~train][mask],
                        bg[~train][mask],
                        sources[np.unique(testmix.col[mask[testmix.row]])],
                        scores[mask, 0],
                    )

                def objective(compact):
                    name = "no_bend" if compact >= 1 else str(compact / (1 - compact))
                    return float((scores[:, 0] - fit(name))[mask].sum())

                grid = np.r_[np.array(widths) / (1 + np.array(widths)), 1.0]
                values = -blocks.sum(0)[:16]
                candidates = list(zip(values, grid))
                for idx, value in enumerate(values):
                    if (
                        value <= min(values[max(0, idx - 1) : idx + 2])
                        and np.ptp(values[max(0, idx - 1) : idx + 2]) > 1e-8
                    ):
                        optimum = minimize_scalar(
                            objective,
                            bounds=(grid[max(0, idx - 1)], grid[min(15, idx + 1)]),
                            method="bounded",
                            options={"xatol": 1e-6},
                        )
                        candidates.append((optimum.fun, optimum.x))
                value, point = min(candidates)
                row.update(
                    best="infinity" if point == 1 else point / (1 - point), gain=-value
                )
            result["periods"][period + "_" + exclusion] = row
    return result


if __name__ == "__main__":
    data = catalog("../dev.gc")
    for mode in ["linked", "expanded"]:
        result = analyze(data, mode, continuous=True)
        print(mode, result["periods"]["dev_all"], flush=True)
        Path(mode + ".json").write_text(json.dumps(result))
