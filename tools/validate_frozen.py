"""Run the droplet comparison in isolated directories using Python 3.8+."""
import argparse
import csv
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import sys


def parameters(text):
    values = {}
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if "=" in line:
            key, val = line.split("=", 1)
            values[key.strip()] = val.strip()
    return values


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_profiles(path, nl, ng, fuel, reacting):
    """Stream output.dat. Retain one row of diagnostics per spatial snapshot."""
    frames = []
    with path.open() as stream:
        next(stream)
        names = next(stream).split()
        if names[:2] != ["#psi", "time(s)"] or names[-1] != "HRR(W/m3)":
            raise ValueError(f"Unexpected header in {path}")
        tracked = {name: names.index(name) for name in (fuel, "O2", "OH", "HO2", "H2O2", "NO2", "C7H14O")
                   if name in names[5:-2]}
        i = 0
        for line in stream:
            if not line.strip():
                continue
            row = list(map(float, line.split()))
            if len(row) != len(names) or not all(map(math.isfinite, row)):
                raise ValueError(f"Invalid output row in {path}")
            if i == 0:
                frame = dict(time=row[1], Tmax_K=0., peak_HRR=-math.inf, min_Y=1., sum_Y_error=0.)
                frame.update({"max_" + key: -math.inf for key in tracked})
            if row[1] != frame["time"] or row[4] <= 0 or row[-2] <= 0:
                raise ValueError(f"Invalid time, temperature or pressure in {path}")
            if i >= nl:
                y = row[5:-2]
                frame["Tmax_K"] = max(frame["Tmax_K"], row[4])
                frame["peak_HRR"] = max(frame["peak_HRR"], row[-1])
                frame["min_Y"] = min(frame["min_Y"], min(y))
                frame["sum_Y_error"] = max(frame["sum_Y_error"], abs(sum(y) - 1.))
                if not reacting and row[-1] != 0:
                    raise ValueError(f"Nonzero HRR with rxn=0 in {path}")
                for key, column in tracked.items():
                    frame["max_" + key] = max(frame["max_" + key], row[column])
            i += 1
            if i == nl + ng:
                frames.append(frame)
                i = 0
    if i or len(frames) < 2:
        raise ValueError(f"Missing or incomplete snapshots in {path}")
    return frames


def read_drop(path):
    history = []
    with path.open() as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            t, mass, radius, temp = map(float, line.split())
            if not all(map(math.isfinite, (t, mass, radius, temp))) or min(mass, radius, temp) <= 0:
                raise ValueError(f"Invalid droplet data in {path}")
            history.append(dict(time=t, D2_m2=(2*radius)**2, mass_kg=mass, Ts_K=temp))
    if len(history) < 2:
        raise ValueError(f"No droplet history in {path}")
    return history


def ignition(frames, rise):
    threshold = frames[0]["Tmax_K"] + rise
    for a, b in zip(frames, frames[1:]):
        if a["Tmax_K"] < threshold <= b["Tmax_K"]:
            frac = (threshold - a["Tmax_K"]) / (b["Tmax_K"] - a["Tmax_K"])
            return a["time"] + frac * (b["time"] - a["time"])
    return None


def run(args, cfg, label, rxn, frozen, dt, stride, timed=False):
    folder = args.out / label
    folder.mkdir()
    print(f"Running {label} in {folder}", flush=True)
    inputs = dict(cfg, rxn=rxn, frozenChemistry=frozen, deltaT=dt, finalTime=args.end_time,
                  nSaves=stride, dryRun=0, printYdot=0, printY=0, writeEveryRegrid=0)
    if args.threads is not None:
        inputs["nThreads"] = args.threads
    mechanism = (args.case / cfg["chemistryFile"]).resolve(strict=True)
    inputs["chemistryFile"] = "./" + mechanism.name
    for src in [mechanism, args.case / "initialCondition.dat", args.case / "initialLiquidCondition.dat"]:
        shutil.copyfile(src, folder / src.name)
    (folder / "input.dat").write_text("".join(f"{k}={v}\n" for k, v in inputs.items()))
    log = folder / "run.log"
    with log.open("w") as output:
        result = subprocess.run([str(args.exe)], cwd=folder, stdout=output, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{label} failed, see {log}")
    summary = None
    accepted = retries = 0
    with log.open() as stream:
        for line in stream:
            if line.startswith("STEP_RETRY "):
                retries += 1
            elif line.startswith("STEP_TIMING "):
                accepted += 1
            elif line.startswith("RUN_SUMMARY "):
                summary = line
                break
    if summary is None:
        raise ValueError(f"Missing RUN_SUMMARY in {log}. Rebuild this branch.")
    stats = dict(item.split("=", 1) for item in summary.split()[1:])
    # Older executables used one accepted step per nominal interval.
    stats.setdefault("nominal", stats["outer"])
    stats.setdefault("retries", "0")
    if stats["mode"] != ("frozen" if frozen else "coupled") or int(stats["rxn"]) != rxn:
        raise ValueError(f"Mode mismatch in {log}")
    expected_solver = inputs.get("frozenLinearSolver", "banded") if frozen else "banded"
    if stats.get("linear_solver", "banded") != expected_solver:
        raise ValueError(f"Expected the {expected_solver} linear solver in {log}")
    if not math.isclose(float(stats["time"]), args.end_time, rel_tol=1.e-12):
        raise ValueError(f"{label} ended early. Use a common end time before droplet depletion.")
    drop = read_drop(folder / "dropletGlobalOuput.dat")
    frames = read_profiles(folder / "output.dat", int(cfg["liquidBasePts"]),
                           int(cfg["gasBasePts"]), cfg["dropletComposition"], rxn)
    if frozen:
        if int(stats["outer"]) != accepted or int(stats["retries"]) != retries:
            raise ValueError(f"Inconsistent accepted step or retry count in {log}")
        cutoff = args.end_time - 16 * sys.float_info.epsilon * args.end_time
        startup_end = 0.0
        startup = []
        h = dt * float(inputs.get("initialShrinking", 1.0))
        while h < dt and startup_end < cutoff:
            startup_end += h
            startup.append(startup_end)
            h *= 2
        expected = len(startup) + max(0, math.ceil((cutoff - startup_end) / dt))
        if (int(stats["nominal"]) != expected or accepted < expected or
                (not retries and accepted != expected)):
            raise ValueError(f"Unexpected number of nominal or accepted intervals in {log}")
        # The droplet and field files retain the nominal grid during recovery.
        if len(drop) != expected + 1 or len(frames) != 2 + (expected - 1) // stride:
            raise ValueError(f"Unexpected number of output times in {folder}")
        for i in range(1, expected):
            t = startup[i-1] if i <= len(startup) else startup_end + (i-len(startup)) * dt
            if not math.isclose(drop[i]["time"], t, rel_tol=1.e-6):
                raise ValueError(f"Unexpected droplet time at interval {i} in {folder}")
            if i % stride == 0 and not math.isclose(frames[i//stride]["time"], t, rel_tol=1.e-6):
                raise ValueError(f"Unexpected field time at interval {i} in {folder}")
    for rows in (drop, frames):
        if rows[0]["time"] != 0 or not math.isclose(rows[-1]["time"], args.end_time, rel_tol=1.e-6):
            raise ValueError(f"Incomplete time coverage in {folder}")
        if any(b["time"] < a["time"] for a, b in zip(rows, rows[1:])):
            raise ValueError(f"Nonmonotone times in {folder}")
    write_csv(folder / "gas.csv", frames)
    write_csv(folder / "droplet.csv", drop)
    metrics = dict(case=label, deltaT=dt if frozen else "", **stats)
    metrics.update(IDT_s=ignition(frames, args.rise) if rxn and not timed else None,
                   min_Y=min(f["min_Y"] for f in frames),
                   max_sum_Y_error=max(f["sum_Y_error"] for f in frames),
                   peak_T_K=max(f["Tmax_K"] for f in frames),
                   peak_HRR=max(f["peak_HRR"] for f in frames))
    return metrics, drop, frames


def compare(ref, trial):
    """Maximum absolute differences on trial times, interpolating the reference."""
    diff = dict(reference=ref[0]["case"], trial=trial[0]["case"])
    for a, b in zip(ref[1:], trial[1:]):
        keys = [k for k in a[0] if k not in ("time", "sum_Y_error", "min_Y")]
        j = 0
        for sample in b:
            t = sample["time"]
            while j + 2 < len(a) and a[j+1]["time"] <= t:
                j += 1
            lo, hi = a[j], a[j+1]
            span = hi["time"] - lo["time"]
            w = (t - lo["time"]) / span if span else 1.
            for k in keys:
                error = abs(sample[k] - (lo[k] + w * (hi[k] - lo[k])))
                diff[k] = max(diff.get(k, 0.), error)
    t0, t1 = ref[0]["IDT_s"], trial[0]["IDT_s"]
    diff["IDT_s"] = abs(t1 - t0) if None not in (t0, t1) else None
    return diff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, default=Path("."))
    parser.add_argument("--exe", type=Path, default=Path("build/TORCCVODE"))
    parser.add_argument("--out", type=Path, required=True, help="New results directory")
    parser.add_argument("--end-time", type=float, required=True, help="Common end time (s)")
    parser.add_argument("--dt", type=float, help="Base outer step in seconds, defaults to input.dat")
    parser.add_argument("--threads", type=int, help="OpenMP threads, defaults to input.dat")
    parser.add_argument("--stage", choices=("evaporation", "reaction", "performance", "all"),
                        default="all")
    parser.add_argument("--stride", type=int, default=1, help="Save every N steps in accuracy runs")
    parser.add_argument("--rise", type=float, default=400., help="Tmax rise in K for IDT")
    parser.add_argument("--repeats", type=int, default=3, help="Paired performance runs")
    args = parser.parse_args()
    cfg = parameters((args.case / "input.dat").read_text())
    if cfg.get("problemType") != "2":
        parser.error("This driver requires droplet initial-condition files (problemType=2).")
    args.exe = args.exe.resolve(strict=True)
    dt = args.dt if args.dt is not None else float(cfg["deltaT"])
    if not all(math.isfinite(x) and x > 0 for x in (dt, args.end_time, args.stride,
                                                    args.rise, args.repeats, args.threads if args.threads is not None else 1)):
        parser.error("Time, stride, rise, repeats and thread count must be positive.")
    args.out.mkdir(parents=True)
    results, differences = [], []

    def launch(*params):
        case = run(args, cfg, *params)
        results.append(case[0])
        write_csv(args.out / "summary.csv", results)
        return case

    for stage, rxn, factors in [("evaporation", 0, [1]), ("reaction", 1, [1, 2, 4])]:
        if args.stage not in (stage, "all"):
            continue
        ref = launch(stage + "_coupled", rxn, 0, dt, args.stride)
        for factor in factors:
            trial = launch(f"{stage}_frozen_{factor}", rxn, 1, dt/factor, args.stride)
            differences.append(compare(ref, trial))
            write_csv(args.out / "max_abs_differences.csv", differences)

    if args.stage in ("performance", "all"):
        walls = {0: [], 1: []}
        for repeat in range(args.repeats):
            for mode in (repeat % 2, 1 - repeat % 2):
                label = f"perf_{'frozen' if mode else 'coupled'}_{repeat+1}"
                case = launch(label, 1, mode, dt, 1000000000, True)
                walls[mode].append(float(case[0]["loop_s"]))
        old, new = (statistics.median(walls[m]) for m in (0, 1))
        if min(old, new) <= 0:
            raise ValueError("Timer resolution exceeded. Increase --end-time.")
        print(f"Median loop seconds, coupled={old:g} frozen={new:g} ratio={old/new:.3f}x")
    print(f"Results in {args.out}")


if __name__ == "__main__":
    main()
