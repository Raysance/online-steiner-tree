"""Independent size and edge-count sensitivity checks, with fixed request counts."""
import json
import csv
import os
from pathlib import Path
import subprocess
from concurrent.futures import ProcessPoolExecutor
from .report import K, jsonlines, read_runs, summarize, export_csv
from .certificate import Model, require

# (vertex count, edge count, independent graph ID offset)
CONFIGS = [(160,233,10000), (176,240,20000), (176,256,30000),
           (176,272,40000), (192,279,50000)]
B, R = 200, 500
SRC = Path(__file__).resolve().parent


def make_graphs(path, temp, n, m, off, jobs):
    target = path / "graphs.jsonl"
    exe = compile_at("generate", n, m, temp)
    with target.open("wb") as f:
        subprocess.run([exe, str(B), str(jobs), str(off)], check=True, stdout=f)
    return list(jsonlines(target))


def compile_at(name, n, m, temp, tie=False):
    compiler = os.environ.get("CXX", "c++")
    exe = str(temp / f"{name}-{n}-{m}")
    subprocess.run([compiler, "-std=c++17", "-O3", "-pthread", f"-DOST_N={n}",
                    f"-DOST_M={m}", *(["-DOST_TIES"] if tie else []), str(SRC/(name+".cpp")), "-o", exe], check=True)
    return exe


def solve_graphs(graphs, path, workers):
    from .solve import solve
    jobs = [(g,k) for g in graphs for k in K]
    with (path/"opt.jsonl").open("w", encoding="utf-8") as f, ProcessPoolExecutor(workers) as pool:
        costs = {}
        for rec in pool.map(solve, jobs, chunksize=2):
            print(json.dumps(rec,separators=(",",":")), file=f)
            costs[rec["id"],rec["k"]] = rec["opt"]
    return costs


def batch(graphs, costs, n, m, path, temp, jobs, tie=False):
    inp = temp/"input.txt"
    with inp.open('w', encoding="ascii") as f:
        print(len(graphs), R, file=f)
        for g in graphs:
            print(g['id'], file=f)
            for e in g['edges']:
                print(*e, file=f)
            print(*g["sites"], file=f)
            print(*(costs[g["id"],k] for k in K), file=f)
    exe = compile_at("replay", n, m, temp, tie=tie)
    output_name = "ties.csv" if tie else "runs.csv"
    extra = [] if tie else [str(path/"edge_counts.csv")]
    with inp.open('rb') as fi, (path/output_name).open("wb") as fo:
        subprocess.run([exe, str(jobs), *extra], stdin=fi, stdout=fo, check=True)



def study(mode, archive, output, scratch, jobs=3):
    """Recalculate sensitivity tables for the archived independent batches."""
    from . import report, ties
    all_rows, contrasts, tied = [], [], []
    for n, m, off in CONFIGS:
        label = f"{n}-{m}"
        print(f"Sensitivity: n={n}, m={m}", flush=True)
        folder = archive / label
        local = scratch / label
        local.mkdir(exist_ok=True, parents=True)
        stored = report.graphs_from(folder/"graphs.jsonl", n, m, B, off)
        reference = report.optima(stored, folder/"opt.jsonl")
        if mode == "rebuild":
            gs = make_graphs(local, scratch, n, m, off, jobs)
            require(gs == list(stored.values()), "sensitivity graph mismatch: "+label)
            costs = solve_graphs(gs, local, jobs)
            require(costs == reference, "sensitivity OPT mismatch: "+label)
        else:
            gs = list(stored.values())
            costs = reference
        path = folder/"runs.csv"
        if mode in ("replay", "rebuild"):
            batch(gs, costs, n, m, local, scratch, jobs)
            require(path.read_text(encoding="utf-8") == (local/"runs.csv").read_text(encoding="utf-8"),
                    "sensitivity replay mismatch: "+label)
            path = local/"runs.csv"
        tie_path = folder/"ties.csv"
        if mode in ("replay", "rebuild"):
            batch(gs, costs, n, m, local, scratch, jobs, tie=True)
            require(tie_path.read_text(encoding="utf-8") == (local/"ties.csv").read_text(encoding="utf-8"),
                    "sensitivity tie comparison differs: "+label)
            tie_path = local/"ties.csv"
        data = read_runs(path, costs, n, R)
        for row in ties.summarize(tie_path, data, nr=R, ng=B):
            tied.append(dict(n=n, m=m, **row))
        for k in K:
            all_rows.append(dict(n=n, m=m, **summarize(k, data[k])))
        for rec in report.paired(data):
            if rec["k_from"] == 18 and rec["k_to"] == 144 and rec["metric"] == "total":
                contrasts.append(dict(n=n, m=m, **rec))
    export_csv(output/"ties_robustness.csv", tied)
    export_csv(output/"robustness.csv", all_rows)
    export_csv(output/"robustness_paired.csv", contrasts)
