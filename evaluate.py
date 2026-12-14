from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv, hashlib, json, sys
from profile_fit import catalog, analyze, np
from sensitivity import sequences, subset, attach


def evaluate(case):
    name, data, options = case
    result = analyze(data, **options)
    result["history"] = len(data["ms"])
    calibration = json.loads(Path("calibration.json").read_text())
    return name, attach(result, calibration, options.get("hyp", False))


def execute():
    for line in Path("FROZEN_PIPELINE.sha256").read_text().splitlines():
        digest, filename = line.split()
        if hashlib.sha256(Path(filename).read_bytes()).hexdigest() != digest:
            raise ValueError(filename)
    data = catalog(sys.argv[1])
    targets = data["target"]
    years = data["year"]
    assert [
        int(sum(mask))
        for mask in [years < 2019, (years >= 2019) & (years < 2023), years >= 2023]
    ] == [5568, 9590, 5992]
    assert [
        int(sum(mask & targets))
        for mask in [years < 2019, (years >= 2019) & (years < 2023), years >= 2023]
    ] == [5207, 8727, 5389]
    with open("history.csv", "w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            ["id", "year", "target", "method", "type", "hys100", "linked100"]
        )
        writer.writerows(
            zip(
                data["event_id"],
                years,
                targets.astype(int),
                data["method"],
                data["kind"],
                data["mag100"],
                data["linked"],
            )
        )
    cases = [
        ("linked", data, dict(save="linked", continuous=True)),
        ("hys", data, dict(save="hys", mode="expanded", continuous=True)),
        ("hyperbolic", data, dict(save="hyperbolic", hyp=True, continuous=True)),
    ]
    for blind in [False, True]:
        for name, mask in sequences(data, blind):
            cases.append(
                (("blind_" if blind else "dev_") + name, subset(data, ~mask), {})
            )
    with ProcessPoolExecutor(3) as pool:
        result = dict(pool.map(evaluate, cases))
    Path("evaluation.json").write_text(json.dumps(result, indent=1, allow_nan=False))
    for key, row in result["linked"]["periods"].items():
        print(key, row)


if __name__ == "__main__":
    execute()
