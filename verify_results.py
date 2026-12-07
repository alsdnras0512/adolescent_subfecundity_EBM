"""Read-only checks of the abstract results using only Python's standard library."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ARTICLE = ROOT / "03_outputs" / "fecundability_article_v2"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_durations():
    optimal = {}
    differences = (0.1, 0.2, 0.4)
    for row in rows(ARTICLE / "analysis" / "model1_fixed_ceiling" / "coefficients.csv"):
        case = tuple(row[name] for name in ("meanR", "pJ", "pA", "shape"))
        births, weighted_births = float(row["N"]), float(row["B"])
        duration = int(row["d"])
        for delta in differences:
            score = (0.8 - delta) * births + delta * weighted_births
            key = (delta, case)
            if key not in optimal or score > optimal[key][0]:
                optimal[key] = (score, duration)
    published = {0.1: (5, 8), 0.2: (19, 32), 0.4: (32, 51)}
    for delta, interval in published.items():
        best = [d for (contrast, _), (_, d) in optimal.items() if contrast == delta]
        require(len(best) == 36 and (min(best), max(best)) == interval,
                f"Unexpected duration results for survival difference {delta}.")
        print(f"Model 1, survival difference {delta:.0%}: {min(best)}-{max(best)} months (36 settings)")


def classification(row):
    j, a = float(row["pJ"]), float(row["pA"])
    positive = (a - j > 1e-6 and j > 1e-6
                and float(row["gain_age"]) > 1e-8 and float(row["gain_positiveJ"]) > 1e-8)
    joint = (positive and a < 1 - 1e-6
             and float(row["gain_adult"]) > 1e-8 and float(row["gain_joint"]) > 1e-8)
    return positive, joint


def check_probabilities():
    main = list(rows(ARTICLE / "base" / "factorial.csv"))
    keys = ("d", "P5", "r", "shape", "active", "s0", "delta", "presence")
    require(len(main) == len({tuple(row[k] for k in keys) for row in main}) == 960,
            "Expected 960 distinct combinations in the main design.")
    positive = sum(classification(row)[0] for row in main)
    joint = [row for row in main if classification(row)[1]]
    require((positive, len(joint)) == (232, 36), "Model 2 headline counts differ.")
    require(all(float(row["P5"]) == 0.8 and float(row["active"]) == 0 for row in joint),
            "Unexpected reference dissolution or encounter condition among the 36 joint optima.")
    require(sum(float(row["r"]) < 1 for row in joint) == 29, "Linked-type count differs.")
    print("Model 2, main design: 232/960 positive adolescent optima below adult fecundability; "
          "36/960 joint interior optima, including 29 at r < 1.")
    intermediate = list(rows(ARTICLE / "analysis" / "model2_p5_060_070" / "factorial.csv"))
    for p5, expected in [(0.6, 8), (0.7, 22)]:
        matched = [row for row in intermediate if float(row["P5"]) == p5]
        require(len(matched) == 320 and sum(classification(row)[1] for row in matched) == expected,
                f"Unexpected intermediate dissolution results for P5={p5}.")
        print(f"Model 2, additional P5={p5:.2f}: {expected}/320 joint interior optima.")


if __name__ == "__main__":
    check_durations()
    check_probabilities()
