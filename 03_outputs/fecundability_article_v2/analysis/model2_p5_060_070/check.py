"""Check the two dissolution-probability slices against a denser search and prior runs."""
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parent
ANALYSIS = OUT.parent
sys.path.insert(0, str(ANALYSIS))
from study import Environment, DENSE, RATIOS


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def joint(row):
    j, a = (float(row[name]) for name in ("pJ", "pA"))
    return j > 1e-6 and a - j > 1e-6 and a < 1 - 1e-6 and all(
        float(row[name]) > 1e-8 for name in ("gain_age", "gain_positiveJ", "gain_adult", "gain_joint")
    )


def key(row):
    return tuple(float(row[name]) for name in ("P5", "d", "r", "active", "s0", "delta", "presence")) + (row["shape"],)


def refit(job):
    env = Environment(*job, grid=DENSE)
    try:
        return [env.fit(s, round(.8-s, 2), pr, extra_starts=((.095,.67),(.16,.95),(.004,.24)))
                for s, pr in product((.3, .4), (0, 1))]
    finally:
        env.close()


def dense():
    jobs = product((24, 36, 48, 60), (.6, .7), RATIOS, ("exp", "hyper"), (0, 1))
    with ProcessPoolExecutor(4) as pool, (OUT/"dense_check.csv").open("w", newline="", encoding="utf-8") as f:
        writer = None
        for result in pool.map(refit, jobs):
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(result[0]))
                writer.writeheader()
            writer.writerows(result)
            f.flush()


def compare(left, right, label):
    assert left and set(left) <= set(right)
    diff = lambda name: max(abs(float(row[name])-float(right[k][name])) for k,row in left.items())
    disagreements = sum(joint(row) != joint(right[k]) for k,row in left.items())
    assert disagreements == 0, (label, disagreements)
    for col in ("W","W_zeroJ","W_reverse","W_fullA"):
        assert diff(col) < 2e-9, (label,col,diff(col))
    selected = [k for k in left if joint(left[k])]
    largest_coordinate = max((abs(float(left[k][c])-float(right[k][c])) for k in selected for c in ("pJ","pA")),default=0)
    print(label, len(left),"cases,",len(selected),"interiors, max W diff",diff("W"),
          "max interior coordinate diff",largest_coordinate,flush=True)


def verify():
    original = {key(x):x for x in read(ANALYSIS.parent/"base"/"factorial.csv") if float(x["P5"])==.8}
    slices = {key(x):x for x in read(ANALYSIS/"dissolution_slices.csv")
              if float(x["P5"]) in (.6,.7,.8) and float(x["s0"])==.3}
    main = {key(x):x for x in read(OUT/"factorial.csv")}
    alternate = {key(x):x for x in read(OUT/"dense_check.csv")}
    assert len(main)==len(alternate)==640 and main.keys()==alternate.keys()
    assert len(original)==320 and len(slices)==24
    compare(alternate,main,"Independent extended implementation/dense seeds")
    compare(slices, original | main, "Published fine slice, all three P5")
    combined=original|main
    for p in (.6,.7,.8):
        both=[v for k,v in combined.items() if k[0]==p and joint(v)]
        print(p,[(r,sum(float(x['r'])==r for x in both)) for r in RATIOS],
              "gain >= 0.1%",sum(float(x['gain_joint'])>=.1 for x in both),flush=True)
    residual=max(abs(float(x["calibration_error"])) for x in main.values())
    w_resid=max(abs(float(x["W"])-float(x['s0'])*float(x['N'])-
                    float(x['delta'])*(float(x['C_high']) if int(x['presence']) else 1.0)*float(x['high_births'])) for x in main.values())
    assert residual<1e-10 and w_resid<2e-10
    print("Calibration residual",residual,"objective residual",w_resid)


if __name__=="__main__":
    if sys.argv[1:]==["--compare"]:
        verify()
    else:
        dense()
