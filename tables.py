from sensitivity import attach
from calibrate import periods, names, labels, np, Path, json
from scipy.stats import beta

cal = json.load(open("calibration.json"))
evaluation = json.load(open("evaluation.json"))
stress = json.load(open("sensitivity.json"))
lines = [
    "# Score and calibration supplement",
    "",
    "All contrasts are sharp minus the column model (nats). Hour and day mean **outside** the indicated window. NB = no break. Intervals are compact-coordinate interpolations. Only the full linked analysis is primary.",
    "",
]


def table(title, header):
    lines.extend(
        ["", "## " + title, "", " | ".join(header), " | ".join(["---"] * len(header))]
    )


def add(*fields):
    lines.append(" | ".join(str(value) for value in fields))


def region(result):
    return ("NB; " if result["no_break"] else "") + " ∪ ".join(
        f"[{first}, {last}]" for first, last in result["intervals"]
    )


def pair(values):
    return " ± ".join(f"{value:.3f}" for value in values)


comparators = ["no_bend", "linear_slope", "common", "0.05", "0.1", "0.2", "0.4", "0.8"]
for title, cases in [
    ("Frozen cases", evaluation),
    (
        "Development perturbations",
        {
            name: attach(case, cal, name == "hyperbolic")
            for name, case in stress.items()
        },
    ),
]:
    table(title, ["Case", "Period / mask", "n", *comparators, "Nominal set"])
    for case, analysis in cases.items():
        for period, row in analysis["periods"].items():
            add(
                case,
                period,
                row["count"],
                *[f"{row['sharp_minus'][name]:+.4f}" for name in comparators],
                region(row["set"]),
            )
for period in periods:
    results = cal[period]
    main = evaluation["linked"]["periods"][period + "_all"]
    table(
        period + ": observed statistic and cutoffs",
        ["State", "T", "Q cutoff", "Envelope cutoff", "Hyperbolic T", "H cutoff"],
    )
    for idx, name in enumerate(names):
        add(
            name,
            *[
                f"{value[idx]:.5f}"
                for value in [
                    main["T"],
                    results["Q"]["final"],
                    results["envelope"]["final"],
                    evaluation["hyperbolic"]["periods"][period + "_all"]["T"],
                    results["H"]["final"],
                ]
            ],
        )
    table(
        period + ": split validation and stress",
        [
            "State",
            "Validation n",
            "Retain generating index",
            "Reject sharp",
            "Reject NB",
            "Mean sharp δ",
            "Mean gain vs NB",
            "Early fraction (dev)",
        ],
    )
    for name in labels[:46]:
        row = results[name]
        add(
            name,
            row["validation"],
            *[
                pair(row[key])
                for key in [
                    "retain_index",
                    "reject_sharp",
                    "reject_null",
                    "delta",
                    "gain",
                ]
            ],
            f"{row['early_fraction']:.3f}",
        )
    maximum = max(results[name]["reject_sharp"][0] for name in names[1:-1])
    count = round(100 * maximum)
    lines.extend(
        [
            "",
            f"Largest positive-knot rejection rate {maximum:.2f}; simultaneous one-sided 95% upper bound across 14 knots {beta.ppf(1-.05/14,count+1,100-count):.4f}.",
        ]
    )
    table(
        period + ": physical-screen simulations under envelope cutoffs",
        [
            "State",
            "Retain generating index",
            "Reject sharp",
            "Reject NB",
            "Early fraction (dev)",
        ],
    )
    for name in labels[46:] + ["physical_null"]:
        row = results["envelope"][name]
        add(
            name,
            *[
                pair(row[key])
                for key in ["retain_index", "reject_sharp", "reject_null"]
            ],
            f"{row['early_fraction']:.3f}",
        )
table(
    "Development physical-null controls",
    ["Scenario", "All", "Outside hour", "Outside day", "Training δ"],
)
for name in ["physical_null", "complete_null", "strong", "mild"]:
    add(
        name,
        *[
            pair(cal["dev"][name][key])
            for key in ["gain", "outside_hour", "outside_day", "delta"]
        ],
    )
Path("TABLES.md").write_text("\n".join(lines) + "\n")
