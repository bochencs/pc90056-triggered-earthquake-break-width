from profile_fit import law, catalog, analyze, Path, np, json
from design import exposure, detection
from calibrate import confidence
from datetime import date
import sys


def subset(data, keep):
    return {key: values[keep] for key, values in data.items()}


def sequences(data, blind):
    time = data["ms"] / law.DAY
    eligible = (time >= law.END) if blind else (time >= law.START) & (time < law.END)
    east = law.KX * (data["lon"] + 119.5)
    north = law.K * (data["lat"] - 33)
    if not blind:
        start = (date(2019, 7, 4) - law.EPOCH).days
        ridge = (
            (time >= start)
            & (time < start + 30)
            & (data["lat"] >= 35)
            & (data["lon"] >= -118.5)
            & (data["lon"] < -117)
        )
        yield "ridge_margin", ridge
        eligible &= ~ridge
    for rank in range(4):
        winner = 0
        for idx in np.flatnonzero(eligible):
            stop = np.searchsorted(time, time[idx] + 30)
            local = np.arange(np.searchsorted(time, time[idx]), stop)
            local = local[
                eligible[local]
                & (
                    (east[local] - east[idx]) ** 2 + (north[local] - north[idx]) ** 2
                    <= 400
                )
            ]
            if len(local) > winner:
                winner = len(local)
                center = idx
        mask = (
            (time >= time[center])
            & (time < time[center] + 30)
            & ((east - east[center]) ** 2 + (north - north[center]) ** 2 <= 400)
        )
        if not blind:
            mask &= time < law.END
        eligible &= ~mask
        yield f'swarm{rank+1}_{data["event_id"][center]}', mask


def perturbations(data):
    shifts = dict(zip(data["event_id"], data["linked"] - data["mag100"]))
    for noise, location in [(value, 0) for value in [0.05, 0.10, 0.15, 0.20]] + [
        (0, value) for value in [0.5, 1.0, 2.0]
    ]:
        altered, _ = law.read_catalog(Path("../dev.gc"), noise, location)
        altered["linked"] = altered["mag100"] + np.array(
            [shifts.get(event, 0) for event in altered["event_id"]]
        )
        yield f"noise{noise}_km{location}", altered, {}
    levels, _ = exposure(data)
    mag = data["mag100"] / 100
    offset = float(Path("design.txt").open().readline())
    for strength in [0.1, 0.25]:
        keep = np.random.default_rng(1729).random(len(mag)) < detection(
            mag, levels, offset - strength
        ) / detection(mag, levels, offset)
        yield "thinning" + str(strength), subset(data, keep), {}
    for factor in [0.25, 4.0]:
        yield "background" + str(factor), data, dict(factor=factor)
    yield "hyperbolic", data, dict(hyp=True)


def attach(result, calibration, hyp=False):
    for label, row in result["periods"].items():
        period = label.split("_")[0]
        row["set"] = confidence(
            row["T"], calibration[period]["H" if hyp else "Q"]["final"]
        )
        if not hyp:
            row["envelope"] = confidence(
                row["T"], calibration[period]["envelope"]["final"]
            )
        if "guard" in row:
            guard = row["guard"]
            nominal = row["set"]
            upper = guard["tail"]
            if nominal["no_break"] or upper is None:
                row["guarded"] = dict(no_break=True, intervals=[[0, "infinity"]])
            else:
                row["guarded"] = dict(
                    no_break=False,
                    intervals=[
                        [
                            0,
                            max(
                                [upper]
                                + [interval[1] for interval in nominal["intervals"]]
                            ),
                        ]
                    ],
                )
    return result


def run_case(case):
    name, data, options = case
    result = analyze(data, **options)
    result["history"] = len(data["ms"])
    print(name, result["periods"]["dev_all"]["sharp_minus"]["no_bend"], flush=True)
    return name, result


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    data = catalog("../dev.gc")
    cases = list(perturbations(data)) + [
        (name, subset(data, ~mask), {}) for name, mask in sequences(data, False)
    ]
    with ProcessPoolExecutor(4) as pool:
        result = dict(pool.map(run_case, cases))
    Path("sensitivity.json").write_text(json.dumps(result, allow_nan=False))
