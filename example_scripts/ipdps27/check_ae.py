#!/usr/bin/env python3
"""Reads the logs of run_ae.sh, prints the measured values and checks the claims of the paper.
A check whose runs were not chosen (no log) is skipped; a run that stopped early (log without its values) is a FAIL.
Usage: python3 check_ae.py [results folder]"""
import os, re, sys

D = sys.argv[1] if len(sys.argv) > 1 else "results"
NUM = r"([-+0-9.eE]+)"
# e_mv, e_sol of Table II of the paper (N = 96^3, epsilon = 1e-3)
PAPER = {"lap96_e3": (7.83e-4, 3.63e-3), "helm96_e3": (2.03e-5, 2.90e-5)}
# the same errors for N = 48^3, measured by the authors on Perlmutter
REFERENCE = {"lap48_s2l2": (4.28e-4, 2.97e-3), "helm48_s2l2": (4.96e-5, 7.09e-5)}
TOL = 0.20   # relative difference accepted for these errors
passed, failed, skipped = [], [], []


def read(label):
    """Values of one run, None if it was not run, {} if its log is incomplete."""
    p = os.path.join(D, label + ".log")
    if not os.path.exists(p):
        return None
    s = open(p, errors="replace").read()
    r = {}

    def last(key, pattern, scale=1.0):
        m = re.findall(pattern, s, re.M)
        if m:
            r[key] = float(m[-1]) * scale
    # t_fact and t_comm of the paper (not "Factor time", which also contains work outside the factorization)
    last("fact", r"^\s*total time:\s*" + NUM + r"\s*ms", 1e-3)
    last("exch", r"^\s*data exchange communication time:\s*" + NUM + r"\s*ms", 1e-3)
    last("red", r"^\s*process reduction communication time:\s*" + NUM + r"\s*ms", 1e-3)
    if "exch" in r:
        r["comm"] = r["exch"] + r.get("red", 0.0)
    last("mv", r"H2_CheckError\(quick\).*acc_mvp:\s*" + NUM)
    last("sol", r"H2_CheckError\(quick\).*acc_forward:\s*" + NUM)
    last("solcg", r"Forward error after CG:\s*" + NUM)
    last("fact", r"^t_fact .*?:\s*" + NUM + r" s")                 # 2D drivers
    last("res", r"^relres .*direct\s*:\s*" + NUM)
    last("nit", r"^n_it .*?\s:\s*" + NUM)
    m = re.findall(r"# of CG,error:\s+(\d+)", s)
    if m:
        r["nit"] = float(m[-1])
    m = [int(x) for x in re.findall(r"MaxRSS=(\d+)\s*KB", s)]
    if m:
        r["rss"] = max(m) / 1048576.0
    need = {"lap2": ["res", "nit"], "helm2": ["res", "nit"], "mat2": ["mv", "sol", "nit"]}
    need = next((v for k, v in need.items() if label.startswith(k)), ["mv", "sol"])
    return r if all(k in r for k in ["fact"] + need) else {}


def check(text, ok):
    print("  [%s] %s" % ("pass" if ok else "FAIL", text))
    (passed if ok else failed).append(text)


def show(label, r, keys):
    names = {"mv": "e_mv", "sol": "e_sol", "fact": "t_fact", "comm": "t_comm", "rss": "GiB/process", "nit": "iterations",
             "solcg": "e_sol after CG", "res": "e_res"}
    fmt = {"fact": "%.1f s", "comm": "%.1f s", "rss": "%.1f", "nit": "%d"}
    print("  %-15s " % label + "  ".join("%s %s" % (names[k], fmt.get(k, "%.2e") % r[k]) for k in keys if k in r))


def group(labels, need_all=True):
    """Values of the runs that a check compares, or None if it cannot be made."""
    runs = {l: read(l) for l in labels}
    absent = [l for l in labels if runs[l] is None]
    for l in labels:
        if runs[l] == {}:
            check(l + ": the run did not finish, see its log", False)
    if absent:
        print("  skipped, not run: " + ", ".join(absent))
        skipped.extend(absent)
    good = {l: r for l, r in runs.items() if r}
    return good if len(good) == len(labels) or (good and not need_all) else None


def accuracy(expected, what):
    runs = group(list(expected), need_all=False)
    for l, r in (runs or {}).items():
        show(l, r, ["mv", "sol", "fact", "rss"])
        p = expected[l]
        check("%s: %s %.2e / %.2e, within %d%%" % (l, what, p[0], p[1], 100 * TOL),
              abs(r["mv"] / p[0] - 1) <= TOL and abs(r["sol"] / p[1] - 1) <= TOL)


print("C4: accuracy (Table II, here N = 48^3, epsilon = 1e-3)")
accuracy(REFERENCE, "expected")

print("C2: sketching (s) and on-demand updates (l) (Table IV, here N = 48^3)")
names = ["lap48_s0l0", "lap48_s2l0", "lap48_s2l2"]
runs = group(names)
if runs:
    for l in names:
        show(l, runs[l], ["mv", "sol", "fact", "rss"])
    a, b, c = [runs[l] for l in names]
    check("sketching lowers t_fact (%.1fx)" % (a["fact"] / b["fact"]), b["fact"] < a["fact"])
    if "rss" in b and "rss" in c:
        check("on-demand updates lower the peak memory (by %.0f%%)" % (100 * (1 - c["rss"] / b["rss"])), c["rss"] < b["rss"])
    check("on-demand updates do not change the errors",
          abs(c["mv"] / b["mv"] - 1) < 1e-3 and abs(c["sol"] / b["sol"] - 1) < 1e-3)

print("C1: processes (Fig. 3, Tables V and VII, here 3D with N = 48^3 and 2D with N = 512^2, one thread per process)")
for one, many, p in (("lap48_p1t1", "lap48_p8t1", 8), ("lap2d_p1", "lap2d_e6", 4)):
    runs = group([one, many])
    if runs:
        a, b = runs[one], runs[many]
        for l in (one, many):
            show(l, runs[l], ["mv", "sol", "res", "fact", "rss"])
        check("%d processes are faster than one (%.1fx)" % (p, a["fact"] / b["fact"]), b["fact"] < a["fact"])
        e = "sol" if "sol" in a else "res"
        check("the error does not depend on the number of processes (within %d%%)" % (100 * TOL), abs(b[e] / a[e] - 1) <= TOL)

print("C3: threads (Table VI, here N = 48^3, one process)")
runs = group(["lap48_p1t1", "lap48_p1t2"])
if runs:
    a, b = runs["lap48_p1t1"], runs["lap48_p1t2"]
    for l in ("lap48_p1t1", "lap48_p1t2"):
        show(l, runs[l], ["fact"])
    c = read("lap48_s2l2")
    if c:
        show("lap48_s2l2", c, ["fact"])
        print("    (lap48_s2l2: all cores, at most 8; speedup %.1fx)" % (a["fact"] / c["fact"]))
    check("two threads are faster than one (%.1fx)" % (a["fact"] / b["fact"]), b["fact"] < a["fact"])

print("C4: Matern covariance with PCG (Table III, here N = 256^2)")
names = ["mat256_e7", "mat256_e8", "mat256_e9"]
runs = group(names)
if runs:
    for l in names:
        show(l, runs[l], ["mv", "sol", "nit", "solcg", "fact"])
    e = [runs[l]["sol"] for l in names]
    n = [runs[l]["nit"] for l in names]
    check("a tighter tolerance lowers e_sol and does not raise the number of PCG iterations",
          e[0] > e[1] > e[2] and n[0] >= n[1] >= n[2])

print("C4: 2D benchmarks (Table VII, here N = 512^2)")
names = ["helm2d_e6", "lap2d_e6", "lap2d_e9"]
runs = group(names)
if runs:
    for l in names:
        show(l, runs[l], ["fact", "res", "nit"])
    a, b = runs["lap2d_e6"], runs["lap2d_e9"]
    check("a tighter tolerance lowers e_res and does not raise the number of iterations", a["res"] > b["res"] and a["nit"] >= b["nit"])

if any(read(l) is not None for l in PAPER):
    print("C4: Table II itself, N = 96^3")
    accuracy(PAPER, "paper")

print()
if failed:
    print("%d of %d checks failed." % (len(failed), len(passed) + len(failed)))
elif not passed:
    print("No run found in %s." % D)
elif skipped:
    print("All %d checks passed; others were skipped because their runs were not chosen." % len(passed))
else:
    print("All checks passed.")
sys.exit(0 if passed and not failed else 1)
