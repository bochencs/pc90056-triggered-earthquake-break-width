import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
from profile_fit import catalog, law


def exposure(data):
    time = data["ms"] / law.DAY
    mark = data["linked"] / 100
    level = np.zeros(len(time))
    hour = np.zeros(len(time), bool)
    for idx in np.where(mark >= 4)[0]:
        lag = time - time[idx]
        mask = (
            (lag > 0)
            & (lag <= 1)
            & (
                np.hypot(
                    law.KX * (data["lon"] - data["lon"][idx]),
                    law.K * (data["lat"] - data["lat"][idx]),
                )
                <= 20
            )
        )
        level[mask] = np.maximum(level[mask], mark[idx] - 0.75 * np.log10(lag[mask]))
        hour |= mask & (lag <= 1 / 24)
    return level, hour


def detection(mag, level, offset):
    return 0.04 + 0.96 * ndtr((mag - level + offset) / 0.20)


if __name__ == "__main__":
    data = catalog("../dev.gc")
    level, hour = exposure(data)
    chosen = hour & data["target"] & (data["year"] >= 2019)
    base = np.exp(-2.24 * law.X)
    base /= base.sum()

    def residual(offset):
        mass = base * detection(law.M, level[chosen, None], offset)
        return np.mean(mass[:, 50:].sum(1) / mass.sum(1)) - np.mean(
            data["mag100"][chosen] >= 200
        )

    offset = brentq(residual, 3, 6) - 0.09
    print(offset, chosen.sum())
    retention = (base * detection(law.M, level[:, None], offset)).sum(1)
    np.savetxt(
        "design.txt",
        np.column_stack(
            [
                data["ms"] / law.DAY,
                (data["lon"] + 119.5) * law.KX,
                (data["lat"] - 33) * law.K,
                data["linked"] / 100,
                retention,
            ]
        ),
        header=str(offset),
        comments="",
        fmt="%.12g",
    )
