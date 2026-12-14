from design import exposure, detection
from profile_fit import catalog, law, np, Path, widths
from scipy.optimize import minimize, minimize_scalar
from scipy.special import ndtr
import csv

latent = np.arange(50, 550) / 100
reported = np.arange(150, 751) / 100


def kernel(source, grid, sigma):
    if not sigma:
        return (source[:, None] == grid).astype(float)
    diff = grid - source[:, None]
    return ndtr((diff + 0.005) / sigma) - ndtr((diff - 0.005) / sigma)


def design(data):
    targets, _, mix, parents, _ = law.weights(data, "linked")
    level, hour = exposure(data)
    offset = float(Path("design.txt").open().readline())
    selected = data["year"][targets] >= 2019
    levels = level[targets[selected]]
    weights = mix[selected]
    total = weights.T @ np.ones(len(levels))
    screen = weights.T @ detection(latent, levels[:, None], offset)
    return parents, screen / total.sum(), total[:, None] / total.sum()


def project(joint):
    joint /= joint.sum()
    marginal = joint.sum(1)
    keep = marginal > 1e-15
    joint = joint[keep]
    marginal = marginal[keep]
    distance = abs(reported[keep, None] - law.M)

    def profile(width):
        shape = law.hinge(distance, width)
        expected = (joint * shape).sum()
        mean = joint.sum(0) @ law.X

        def loss(params):
            beta, delta = params
            mass = np.exp(-beta * law.X - delta * shape)
            norm = mass.sum(1)
            weights = marginal / norm
            return beta * mean + delta * expected + marginal @ np.log(norm), np.array(
                [
                    mean - weights @ (mass @ law.X),
                    expected - weights @ (mass * shape).sum(1),
                ]
            )

        opt = minimize(
            loss,
            [2.18, 0.4],
            jac=True,
            method="L-BFGS-B",
            bounds=[(1.1, 4.5), (0, 1)],
            options=dict(ftol=1e-14, gtol=1e-9, maxls=60),
        )
        if not opt.success:
            raise ValueError(opt.message)
        return (opt.fun, width, *opt.x)

    scan = [profile(width) for width in widths + [8.0, 12.0]]
    winner = min(scan)
    idx = scan.index(winner)
    if scan[0][0] - winner[0] > 1e-11 and idx < len(scan) - 1:
        opt = minimize_scalar(
            lambda value: profile(value)[0],
            bounds=(scan[idx - 1][1], scan[idx + 1][1]),
            method="bounded",
            options={"xatol": 1e-5},
        )
        winner = min(winner, profile(opt.x))
    null = minimize_scalar(
        lambda slope: slope * (joint.sum(0) @ law.X)
        + np.log(np.exp(-slope * law.X).sum()),
        bounds=(1.1, 4.5),
        method="bounded",
        options={"xatol": 1e-10},
    )
    return [
        winner[1] if null.fun - winner[0] > 1e-10 else "undefined",
        winner[2],
        winner[3],
        scan[0][3],
        10000 * (null.fun - scan[0][0]),
        10000 * (scan[0][0] - winner[0]),
    ]


if __name__ == "__main__":
    parents, screen, complete = design(catalog("../dev.gc"))
    with open("forward.csv", "w") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "screen",
                "sigma",
                "physical",
                "apparent",
                "beta",
                "delta",
                "sharp_delta",
                "sharp_gain_10k",
                "width_gain_10k",
            ]
        )
        for sigma in [0, 0.05, 0.1, 0.15, 0.2]:
            parent_error = kernel(parents, reported, sigma)
            child_error = kernel(latent, law.M, sigma)
            for width in [None, 0, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0]:
                hinge = law.hinge(latent - parents[:, None], width or 0)
                probability = np.exp(
                    -2.175761 * (latent - 1.5) - (0 if width is None else 0.417) * hinge
                )
                probability /= probability.sum(1, keepdims=True)
                for label, retention in [("STAI", screen), ("complete", complete)]:
                    if label == "complete" and width not in [None, 0, 0.2]:
                        continue
                    joint = parent_error.T @ (probability * retention) @ child_error
                    row = [
                        label,
                        sigma,
                        "null" if width is None else width,
                        *project(joint),
                    ]
                    writer.writerow(row)
                    stream.flush()
                    print(row, flush=True)
