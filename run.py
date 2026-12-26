#!/usr/bin/env python3
"""Online Steiner Tree | examples, certificate checking and full reproduction."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import os
from pathlib import Path
import json
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from src.certificate import require
from src import report, matched, robust, replicas, plot, ties, overlap
from src.steiner import greedy, mst, random_order, village, exchange_witness
from src.diamond import play

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"


def demo(depth, trace):
    print("Village     new edges    ALG   MST   OPT   M-OPT   ALG-M")
    for row in village():
        print("  {:9} {:12} {:3}   {:3}   {:3}    {:3}    {:3}".format(*row))
    rows, choices, path = play(depth)
    unit = 2**depth
    print(f"\nDiamond D_{depth}. One small edge = 1/{unit} in the notes.")
    print("level    k    new cost      ALG       OPT    ratio")
    for level, k, cost, alg, opt in rows:
        print(f"{level:5} {k:4} {cost/unit:10.3f} {alg/unit:9.3f} {opt/unit:9.3f} {alg/opt:8.3f}")
    if trace:
        for level, a, b, x, d in choices:
            print(f"  level {level}, segment ({a},{b}) -> request {x}, payment {d}/{unit}")
        print("Offline path:", " - ".join(map(str, path)))


    print("\nKV-block illustration: 8 racks, 8 workers each, costs 1 and 4")
    for row in replicas.compare():
        print(f"{row['policy']:18}  {row['cross_rack']:2} cross-rack transfers   cost {row['cost']}")

def compile_cpp(name, tmp, prefix=False, tie=False):
    compiler = os.environ.get("CXX") or shutil.which("c++") or shutil.which("g++")
    if not compiler:
        raise RuntimeError("A C++17 compiler is required for replay/rebuild. "
                           "The check and demo commands need only Python.")
    exe = tmp/(name + ("-prefix" if prefix else "-ties" if tie else "") + (".exe" if os.name == "nt" else ""))
    subprocess.run([compiler, "-std=c++17", "-O3", "-pthread",
                    *(["-DOST_PREFIX"] if prefix else ["-DOST_TIES"] if tie else []),
                    str(ROOT/"src"/(name+".cpp")), "-o", str(exe)], check=True)
    return str(exe)


def generate(tmp, jobs):
    exe = compile_cpp("generate", tmp)
    path = tmp/"graphs.jsonl"
    print("Generating 500 connected graphs from seeds ...", flush=True)
    with path.open("wb") as f:
        subprocess.run([exe, str(report.NG), str(jobs)], stdout=f, check=True)
    graphs = report.graphs_from(path)
    require(graphs == report.graphs_from(DATA/"graphs.jsonl"), "graph regeneration mismatch")
    return graphs


def solve_all(tmp, graphs, jobs):
    try:
        from src.solve import solve
    except ImportError as exc:
        raise RuntimeError("For rebuild, install requirements.txt first. "
                           "The replay command can use the verified offline costs.") from exc
    tasks = [(g, k) for g in graphs.values() for k in report.K]
    print("Solving and certifying 2,000 offline problems ...", flush=True)
    path = tmp/"opt.jsonl"
    with path.open("w", encoding="utf-8") as f, ProcessPoolExecutor(jobs) as pool:
        for i, rec in enumerate(pool.map(solve, tasks, chunksize=3), 1):
            print(json.dumps(rec, separators=(",", ":")), file=f)
            if i % 500 == 0:
                print(f"{i} / {len(tasks)} optima", flush=True)
    costs = report.optima(graphs, path)
    require(costs == report.optima(graphs, DATA/"opt.jsonl"), "offline cost mismatch")
    return costs


def replay(tmp, graphs, costs, jobs):
    exe = compile_cpp("replay", tmp)
    inp = tmp/"instances.txt"
    with inp.open("w", encoding="ascii") as f:
        print(len(graphs), report.NR, file=f)
        for i, g in graphs.items():
            print(i, file=f)
            for e in g['edges']:
                print(*e, file=f)
            print(*g["sites"], file=f)
            print(*(costs[i, k] for k in report.K), file=f)
    print("Replaying 10,000,000 arrival orders ...", flush=True)
    path = tmp/"runs.csv"
    with inp.open("rb") as instructions, path.open("wb") as out:
        subprocess.run([exe, str(jobs), str(tmp/"edge_counts.csv")],
                       stdin=instructions, stdout=out, check=True)
    require(path.read_text(encoding="utf-8") == (DATA/"runs.csv").read_text(encoding="utf-8"),
            "replay differs from archived costs or MST statistics")
    print("All histogram bins and MST totals agree.", flush=True)
    print("Checking first violations on the 2,500,000 longest trajectories ...", flush=True)
    diagnostic = compile_cpp("replay", tmp, prefix=True)
    trace = tmp/"prefix.csv"
    with inp.open("rb") as f, trace.open("wb") as out:
        subprocess.run([diagnostic, str(jobs)], stdin=f, stdout=out, check=True)
    require(trace.read_text(encoding="utf-8") == (DATA/"prefix.csv").read_text(encoding="utf-8"),
            "matched trajectories differ")
    print("Running paired comparisons of two shortest-path tie rules ...", flush=True)
    alternative = compile_cpp("replay", tmp, tie=True)
    paired = tmp/"ties.csv"
    with inp.open("rb") as f, paired.open("wb") as out:
        subprocess.run([alternative, str(jobs)], stdin=f, stdout=out, check=True)
    require(paired.read_text(encoding="utf-8") == (DATA/"ties.csv").read_text(encoding="utf-8"),
            "tie comparisons differ")
    return path


def one_run(graph, k, run, opt, trace=False):
    order = random_order(graph, k, run)
    if trace:
        print("site   increment  cumulative   purchased edge IDs")
    prev = 0
    for t in greedy(graph["n"], graph["edges"], order):
        if trace:
            print(f"{t.site:4} {t.cost-prev:10} {t.cost:11}   {list(t.new_edges)}")
        prev = t.cost
    mid, ids = mst(graph["edges"], t.vertices, t.edges)
    repl = len(set(ids)-t.edges)
    print(f"Graph {graph['id']}, k={k}, run {run}: ALG={t.cost}, M={mid}, "
          f"OPT={opt}, changes={repl}")
    if trace:
        first, gain, swap = exchange_witness(graph["n"], graph["edges"],
            greedy(graph["n"], graph["edges"], order))
        print(f"First strict cycle violation: {first}. Best saving: {gain}. "
              f"(add, remove) edge IDs: {swap}")
    return t.cost, mid, opt


def verify_examples(graphs, costs, folder):
    with (folder/"examples.csv").open(encoding="utf-8", newline="") as f:
        for raw in csv.DictReader(f):
            r = {col: int(x) for col, x in raw.items()}
            g, k = r["id"], r["k"]
            result = one_run(graphs[g], k, r["run"], costs[g, k])
            require(result == (r["alg"], r["mst"], r["opt"]), "Python replay mismatch")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    q = sub.add_parser("demo", help="village and adaptive diamonds")
    q.add_argument("--depth", type=int, choices=range(9), default=4)
    q.add_argument("--trace", action="store_true", help="include each adversarial decision")
    q = sub.add_parser("case", help="replay a single 1-based case in pure Python")
    q.add_argument("graph", type=int)
    q.add_argument("k", type=int, choices=report.K)
    q.add_argument("run", type=int)
    q.add_argument("--trace", action="store_true")
    for method, help_text in [
        ("check", "check stored optimality certificates, histograms, tables and two examples"),
        ("replay", "also rerun all online orders (C++17)"),
        ("rebuild", "regenerate graphs, solve OPT and rerun online orders (C++17 and HiGHS)")]:
        q = sub.add_parser(method, help=help_text)
        if method != "check":
            q.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 3))
        q.add_argument("--out", type=Path, help="save results in a new, nonexisting directory")
    args = p.parse_args()
    if args.mode == "demo":
        return demo(args.depth, args.trace)
    if args.mode == "case":
        if not (1 <= args.graph <= report.NG and 1 <= args.run <= report.NR):
            p.error("graph must be 1..500 and run must be 1..5000")
        graph = next(g for g in report.jsonlines(DATA/"graphs.jsonl") if g["id"] == args.graph)
        from src.certificate import Model
        rec = next(r for r in report.jsonlines(DATA/"opt.jsonl")
                   if r["id"] == args.graph and r["k"] == args.k)
        cost = Model(graph, args.k).verify(rec)
        one_run(graph, args.k, args.run, cost, args.trace)
        res = list(ties.coverage_greedy(graph['n'], graph['edges'],
                   random_order(graph, args.k, args.run)))
        print(f"Coverage tie rule: cost={res[-1][0]}, tied steps={sum(x[3]>1 for x in res)}")
        return
    if args.out and args.out.exists():
        p.error("choose a new directory for --out")
    if not 1 <= getattr(args, "jobs", 1) <= 32:
        p.error("--jobs must be between 1 and 32")
    with TemporaryDirectory(prefix="online-steiner-") as td:
        tmp = Path(td)
        if args.mode == "rebuild":
            graphs = generate(tmp, args.jobs)
            costs = solve_all(tmp, graphs, args.jobs)
        else:
            print("Checking 500 graphs and 2,000 integer certificates ...", flush=True)
            graphs = report.graphs_from(DATA/"graphs.jsonl")
            costs = report.optima(graphs, DATA/"opt.jsonl")
        path = DATA/"runs.csv"
        if args.mode != "check":
            path = replay(tmp, graphs, costs, args.jobs)
        data = report.read_runs(path, costs)
        folder = tmp/"results"
        stats = report.export(data, folder)
        report.print_table(stats)
        matched.write_prefixes((tmp if args.mode != "check" else DATA)/"prefix.csv", data, folder)
        ties.summarize((tmp if args.mode != "check" else DATA)/"ties.csv", data, folder)
        robust.study(args.mode, DATA/"robust", folder, tmp/"robust", getattr(args,"jobs",1))
        overlap.study(args.mode, DATA, folder, tmp, getattr(args, "jobs", 1))
        plot.draw(stats, folder/"figures.tex")
        for f in sorted(folder.iterdir()):
            require(f.read_text(encoding="utf-8") == (RESULTS/f.name).read_text(encoding="utf-8"),
                    "table does not match archive: " + f.name)
        verify_examples(graphs, costs, folder)
        if args.out:
            shutil.copytree(folder, args.out)
            if args.mode != "check":
                shutil.copyfile(path, args.out/"runs.csv")
                shutil.copyfile(tmp/"edge_counts.csv", args.out/"edge_counts.csv")
                shutil.copyfile(tmp/"prefix.csv", args.out/"prefix.csv")
                shutil.copyfile(tmp/"ties.csv", args.out/"tie_records.csv")
                for dst in sorted((tmp/"robust").glob("*/*.*")):
                    subfolder = args.out/"robust"/dst.parent.name
                    subfolder.mkdir(exist_ok=True, parents=True)
                    shutil.copyfile(dst, subfolder/dst.name)
            if args.mode == "rebuild":
                for name in ("opt.jsonl", "graphs.jsonl", "overlap_bounds.jsonl.gz"):
                    shutil.copyfile(tmp/name, args.out/name)
            print("Saved", args.out.resolve())
        print("OK:", args.mode)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as e:
        print("ERROR:", e, file=sys.stderr)
        sys.exit(1)
