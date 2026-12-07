"""Recompute Model 1 on a fixed high-type child survival probability of 0.80.

Run with Python and NumPy. Outputs are written alongside this script.
"""
import csv
from itertools import product
from pathlib import Path

import numpy as np


OUT = Path(__file__).resolve().parent
ARTICLE = OUT.parent.parent
if not (ARTICLE / "base/model1_curves.csv").is_file():
    ARTICLE = Path.cwd() / "03_outputs/fecundability_article_v2"

GESTATION = 9
HORIZONS = np.array([336, 348, 360, 372, 384])
DURATIONS = np.arange(HORIZONS.max() + 1)
MONTHS = np.arange(1, HORIZONS.max() - GESTATION + 1)
BIRTH_IN_WINDOW = np.mean(MONTHS[:, None] + GESTATION <= HORIZONS, axis=1)
QUALITY = {
    "exp": -np.expm1(-MONTHS / 36),
    "hyper": MONTHS / (MONTHS + 36 * np.log(2)),
}
MAX_SURVIVAL = 0.80
FIXED_CEILING = [(round(MAX_SURVIVAL - k / 100, 2), k / 100) for k in range(0, 41, 5)]
EARLIER_SCENARIOS = {(.3, .5), (.4, .4), (.7, 0), (.7, .1), (.7, .2), (.85, .05)}
SURVIVAL_PAIRS = sorted(set(FIXED_CEILING) | EARLIER_SCENARIOS)


def write_csv(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def births_by_first_pregnancy(mean_recovery, p_juvenile, p_adult):
    recoveries = (mean_recovery - 6, mean_recovery, mean_recovery + 6)
    hazard = np.where(MONTHS[:, None] <= DURATIONS, p_juvenile, p_adult)
    last_index = MONTHS[-1] + GESTATION + max(recoveries) + 1
    available = np.zeros((last_index + 1, len(DURATIONS)))
    pregnant = np.zeros_like(hazard)
    # One column per strategy. Each row below is the count of expected future
    # births conditional on the female being eligible or conceiving this month.
    for month in MONTHS[::-1]:
        after_recovery = sum(available[month + GESTATION + r + 1] for r in recoveries) / len(recoveries)
        pregnant[month - 1] = BIRTH_IN_WINDOW[month - 1] + after_recovery
        p = hazard[month - 1]
        available[month] = p * pregnant[month - 1] + (1 - p) * available[month + 1]

    previously_unpregnant = np.vstack([np.ones(len(DURATIONS)), np.cumprod(1 - hazard[:-1], axis=0)])
    first = hazard * previously_unpregnant
    births = first * pregnant
    np.testing.assert_allclose(available[1], births.sum(axis=0), rtol=0, atol=2e-13)
    mean_first_month = (MONTHS * BIRTH_IN_WINDOW) @ first / (BIRTH_IN_WINDOW @ first)
    return births, mean_first_month


def signature(row):
    coordinates = ("meanR", "pJ", "pA", "s0", "delta")
    return tuple(float(row[key]) for key in coordinates) + (row["shape"],)


def verify_original_results(optima, coefficients):
    with (ARTICLE / "analysis/model1_new.csv").open() as handle:
        previous = list(csv.DictReader(handle))
    fitted = {signature(row): row for row in optima}
    for row in previous:
        current = fitted[signature(row)]
        for key in ("d", "N", "N0", "W", "W0"):
            assert abs(float(row[key]) - current[key]) < 2e-12, (row, key)
    with (ARTICLE / "base/model1_curves.csv").open() as handle:
        original = {int(row["d"]): row for row in csv.DictReader(handle) if row["timing"] == "both"}
    for row in coefficients:
        if (row["meanR"], row["pJ"], row["pA"]) == (34, .02, .20):
            prior = original[row["d"]]
            labels = [("N", "N"), ("B" + row["shape"], "B"), ("T_given_birth", "T_given_birth")]
            for old, new in labels:
                assert abs(float(prior[old]) - row[new]) < 2e-12, (row, new)
    return len(previous)


def main():
    optima, thresholds, curves, coefficients = [], [], [], []
    for mean_r, juvenile, adult in product((22, 34), (.01, .02, .05), (.15, .20, .30)):
        births, mean_first_month = births_by_first_pregnancy(mean_r, juvenile, adult)
        n = births.sum(axis=0)
        for shape, quality in QUALITY.items():
            b = quality @ births
            schedule = dict(meanR=mean_r, pJ=juvenile, pA=adult, shape=shape)
            benefit = b[1:] - b[0]
            ratio = np.divide(n[0] - n[1:], benefit, out=np.full(benefit.size, np.inf), where=benefit > 0)
            best = ratio.argmin()
            thresholds.append(dict(
                **schedule, d_critical=int(DURATIONS[1:][best]),
                ratio_global=ratio[best], ratio_first=ratio[0],
                delta_global=MAX_SURVIVAL * ratio[best] / (1 + ratio[best]),
                delta_first=MAX_SURVIVAL * ratio[0] / (1 + ratio[0]),
            ))
            coefficients.extend(
                dict(**schedule, d=int(d), N=ni, B=bi, T_given_birth=tm)
                for d, ni, bi, tm in zip(DURATIONS, n, b, mean_first_month)
            )
            for s0, delta in SURVIVAL_PAIRS:
                w = s0 * n + delta * b
                k = w.argmax()
                optima.append(dict(
                    **schedule, s0=s0, delta=delta, d=int(DURATIONS[k]), N=n[k], N0=n[0],
                    W=w[k], W0=w[0], B=b[k], B0=b[0], gain=w[k] - w[0],
                    T_given_birth=mean_first_month[k],
                ))
                if (mean_r, juvenile, adult) == (34, .02, .20) and (s0, delta) in FIXED_CEILING:
                    curves.extend(
                        dict(shape=shape, s0=s0, delta=delta, d=int(d), N=ni, B=bi, W=wi, W0=w[0], gain=wi - w[0])
                        for d, ni, bi, wi in zip(DURATIONS, n, b, w)
                    )

    count = verify_original_results(optima, coefficients)
    for name, rows in [("curves.csv", curves), ("optima.csv", optima), ("thresholds.csv", thresholds),
                       ("coefficients.csv", coefficients)]:
        write_csv(name, rows)
    print(f"Reproduced {count} previous optimum rows and all 770 reference function-duration rows.")


if __name__ == "__main__":
    main()

