import math, csv, json
from pathlib import Path

report = json.load(open("evaluation.json"))


def binary_kl(power):
    return power * math.log(power / 0.05) + (1 - power) * math.log((1 - power) / 0.95)


def upper_power(information):
    lower, upper = 0.05, 1.0
    for iteration in range(48):
        middle = (lower + upper) / 2
        if binary_kl(middle) > information:
            upper = middle
        else:
            lower = middle
    return upper


_, beta, delta = report["linked"]["parameters"]["0.0"]
with Path("oracle.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(
        ["width", "max_kl", "center", "power_bound_8727", "power_bound_14116"]
    )
    for width100 in range(1, 81):
        width = width100 / 100
        best = 0
        for center in range(-width100 // 2, 301 + width100 // 2):
            sharp = [
                math.exp(-beta * index / 100 - delta * abs(index - center) / 100)
                for index in range(300)
            ]
            correction = [
                -delta * max(0, width / 2 - abs(index - center) / 100) ** 2 / width
                for index in range(300)
            ]
            smooth = [
                mass * math.exp(change) for mass, change in zip(sharp, correction)
            ]
            total = math.fsum(smooth)
            divergence = math.fsum(
                mass * change for mass, change in zip(smooth, correction)
            ) / total + math.log(math.fsum(sharp) / total)
            if divergence > best:
                best, mark = divergence, center
        row = [
            width,
            best,
            1.5 + mark / 100,
            upper_power(best * 8727),
            upper_power(best * 14116),
        ]
        writer.writerow(row)
        if width100 in (5, 10, 20, 40, 80):
            print(row)
