"""Run the original serial-monogamy design at two intermediate dissolution risks."""
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import product
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parent
BASE = OUT.parents[1] / "base"
sys.path.insert(0, str(BASE))
from study import RATIOS, run


def joint(row):
    return (
        row["pJ"] > 1e-6 and row["pA"] - row["pJ"] > 1e-6
        and row["pA"] < 1-1e-6
        and min(row[key] for key in ("gain_age","gain_positiveJ","gain_adult","gain_joint")) > 1e-8
    )


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    jobs = list(product((24,36,48,60),(.60,.70),RATIOS,("exp","hyper"),(0,1)))
    rows = []
    with (OUT/"factorial.partial.csv").open("w",encoding="utf-8",newline="") as stream:
        writer = None
        with ProcessPoolExecutor(max_workers=8) as pool:
            futures = [pool.submit(run, job) for job in jobs]
            for completed, future in enumerate(as_completed(futures), start=1):
                batch = future.result()
                if writer is None:
                    writer = csv.DictWriter(stream, fieldnames=batch[0].keys())
                    writer.writeheader()
                writer.writerows(batch)
                stream.flush()
                rows.extend(batch)
                if completed % 16 == 0:
                    print(f"{completed}/{len(jobs)} environments",flush=True)
    rows.sort(key=lambda x: tuple(x[n] for n in ("P5","r","shape","active","d","s0","presence")))
    assert len(rows)==640 and len({tuple(x[k] for k in ("P5","d","r","shape","active","s0","presence")) for x in rows})==640
    write(OUT/"factorial.csv",rows)
    selected=[r for r in rows if joint(r)]
    write(OUT/"joint_cases.csv",selected)
    (OUT/"factorial.partial.csv").unlink()
    for risk in (.60,.70):
        for ratio in RATIOS:
            group=[r for r in selected if r["P5"]==risk and r["r"]==ratio]
            print(risk,ratio,len(group),sum(r["gain_joint"]>=.1 for r in group), flush=True)
