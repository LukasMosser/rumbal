"""Replay a local Flow prefix through Darcy, one report interval at a time."""
import argparse
from datetime import date
import hashlib
import json
from math import isfinite, prod
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile

from . import flow_compare as fc
from .__main__ import save_csv, save_json

ROOT = Path("target/volve")
HEADER = struct.Struct("<8sQQ10d")  # DRCMET03, report, schedule, day, dt, plume[2], totals[6]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()


def calendar(path, through):
    info = json.loads(path.read_text())
    dates = [date.fromisoformat(s) for s in info["dates"]]
    days = [(d-dates[0]).days for d in dates]
    if (info["reports"] != len(days)-1 or not 1 <= through < len(days) or
            any(b <= a for a, b in zip(days, days[1:]))):
        raise ValueError("Invalid report calendar or --through report")
    return days[:through+1]


def state_digest(rst, row):
    """Bind each selected Flow state to its summary, independent of later appends."""
    h = hashlib.sha256(json.dumps(row, sort_keys=True, allow_nan=False).encode())
    for key, values in sorted(rst.items()):
        h.update(f"{key} {len(values)} ".encode())
        h.update(json.dumps(values).encode() if isinstance(values, list) else values)
    return h.hexdigest()


def check_fields(row):
    if (not all(k in row and isfinite(row[k]) for k in fc.FIELD) or
            any(row["F"+c+"IP"] <= 0 for c in "OWG")):
        raise ValueError("Incomplete field vectors or invalid component inventory")


def reference(base, days):
    """Preflight the entire requested prefix before launching any expensive work."""
    import numpy as np

    grid = fc.vectors(base.with_suffix(".EGRID"), {"GRIDHEAD", "ACTNUM"})
    dims = list(grid["GRIDHEAD"][1:4])
    active = np.asarray(grid["ACTNUM"])
    if len(dims) != 3 or prod(dims) != len(active) or not np.isin(active, [0, 1]).all():
        raise ValueError("Invalid reference grid")
    ids = np.flatnonzero(active)
    rows = fc.summary(base, days[-1])
    if not rows or rows[0]["TIME"] != 0:
        raise ValueError("Expected Flow summary from time zero")
    wells = [k[5:] for k in rows[0] if k.startswith("WBHP_")]
    if not wells or any(key+"_"+w not in rows[0] for key in fc.WELL for w in wells):
        raise ValueError("Incomplete Flow well vectors")
    states = {}
    for rst in fc.restarts(base.with_suffix(".UNRST"), days[-1]):
        step = len(states)
        day, head = rst["DOUBHEAD"][0], rst["INTEHEAD"]
        if (step >= len(rows) or fc.at_time([rows[step]["TIME"]], day) is None or
                rst["SEQNUM"][0] != step+1 or (step == 0 and day != 0)):
            raise ValueError(f"Flow summary/restart gap at step {step}, day {day}")
        if (head[2] != 1 or list(head[8:11]) != dims or head[11] != len(ids) or
                any(len(rst[k]) != len(ids) or not np.isfinite(rst[k]).all()
                    for k in fc.CELLS.values())):
            raise ValueError(f"Incomplete or non-METRIC Flow cell state at {day}")
        if day:
            check_fields(rows[step])
            fc.index_completions(fc.completions(rst))
        states[day] = (rows[step], state_digest(rst, rows[step]))
    if len(states) != len(rows) or not states.keys() >= set(days):
        raise ValueError(f"Incomplete Flow summary/restart through day {days[-1]}")
    return dims, ids, states


def check_checkpoint(path, stop, day, last, active):
    # A DRCMET03 record has 11 u64/f64 words per cell before wells, tracers,
    # AMG seed length and checksum. Darcy validates its complete payload on use.
    nbytes = path.stat().st_size
    if nbytes < HEADER.size + 8*(11*active+2) or nbytes % 8:
        raise ValueError("Truncated Darcy checkpoint")
    with path.open("rb") as stream:
        data = stream.read(HEADER.size)
    magic, report, _, stamp, dt, _, _, *totals = HEADER.unpack(data)
    expected = [last["FOPT"], last["FWPT"], last["FGPT"], 0., last["FWIT"], last["FGIT"]]
    if (magic != b"DRCMET03" or report != stop or stamp != day or
            not (isfinite(dt) and dt > 0) or totals != expected):
        raise ValueError("Darcy checkpoint disagrees with report, day or cumulative rates")


def validate_run(history, backend, active, dates, endpoints, snapshots):
    if ((backend == "metal") != ("metal_products" in history) or history["active"] != active or
            history.get("endpoint_continuation") or history.get("gpu_assemblies", 0) or
            history.get("gpu_updates", 0)):
        raise ValueError("Unexpected backend, active count or solver options")
    reports = history["reports"]
    times = [r["TIME"] for r in reports]
    if (len(times) != history["accepted"] or not times or times[-1] != dates[-1] or
            not all(isfinite(t) for t in times) or times[0] <= dates[0] or
            any(a >= b for a, b in zip(times, times[1:])) or
            [r["TIME"] for r in reports if r["report"]] != dates[1:]):
        raise ValueError("Incomplete or unordered accepted Darcy timeline")
    if set(snapshots) != set(endpoints) or not set(times) >= set(endpoints):
        raise ValueError("Missing Darcy report or unexpected endpoint snapshots")
    for r in reports:
        check_fields(r)
        if not any(k.startswith("WBHP_") for k in r) or any(
                not isfinite(v) for k, v in r.items() if k[:4] in fc.WELL):
            raise ValueError("Missing or invalid Darcy well history")
        if not isinstance(r.get("completions"), list):
            raise ValueError("Missing Darcy completion history")
    return {r["TIME"]: r for r in reports}


def compare(out, reports, snapshots, stream, grid, anchor):
    """Consume only the current interval. Darcy cutbacks remain visible in coverage."""
    dims, ids, states = grid
    cells, matched, connections, coverage = [], [], [], []
    for day, model in reports.items():
        paired = day in snapshots
        coverage.append(dict(day=day, report=model["report"], paired=paired))
        if not paired:
            continue
        rst = next(stream)
        row, expected = states[day]
        if rst["DOUBHEAD"][0] != day or state_digest(rst, row) != expected:
            raise ValueError(f"Flow reference changed at day {day}")
        matched.append((day, model, row))
        for key, info in fc.compare_cells(snapshots[day], ids, rst, dims).items():
            i, j, k = info.pop("ijk")
            cells.append(dict(day=day, field=key, **info, i=i, j=j, k=k))
        connections.extend(fc.paired_completions(day, model["completions"], fc.completions(rst), model))
    if anchor is None:
        day, model, flow = matched[0]
        anchor = [day, {k: model[k] for k in fc.FIELD}, {k: flow[k] for k in fc.FIELD}]
    # Anchor every batch to the same positive day. Never zero a balance on restart.
    sequence = matched if matched[0][0] == anchor[0] else [anchor, *matched]
    ledgers = [r for r in fc.balances(sequence) if r["day"] >= matched[0][0]]
    for name, rows in (("cells", cells), ("completions", connections), ("coverage", coverage),
                       ("field", [r for args in matched for r in fc.field_rows(*args)]),
                       ("wells", [r for args in matched for r in fc.well_rows(*args)]),
                       ("balance", ledgers)):
        if rows:
            save_csv(out/f"{name}.csv", rows)
    return anchor


def check_space(directory, active, count):
    # One extra checkpoint, JSON/logs, metrics and a conservative CSV allowance.
    need = (1 << 30) + (128 << 20) + active * (256 + 320*count)
    if shutil.disk_usage(directory).free < need:
        raise OSError(f"Insufficient free space, need at least {need/(1 << 30):.2f} GiB")


def solve(args, temp, stop, prefix, previous, checkpoint):
    endpoint_file = temp/"endpoints.txt"
    endpoint_file.write_text("".join(f"{d}\n" for d in prefix))
    cmd = [args.solver.resolve(), args.deck, "--intervals", str(stop), "--endpoints", endpoint_file,
           "--checkpoint", checkpoint, "--completion-history", "--endpoint-snapshots", temp/"states"]
    if previous:
        cmd.extend(["--restart", previous])
    if args.backend == "metal":
        cmd.append("--metal")
    with (temp/"run.json").open("w") as output:
        subprocess.run(cmd, stdout=output, env=dict(os.environ, DARCY_AMG_THREADS=str(args.threads)),
                       check=True)
    return json.loads((temp/"run.json").read_text()), fc.snapshots(temp/"states", None, None, None)


def seed(directory, stem, checkpoint):
    shutil.copyfile(directory/f"{stem}.chk", checkpoint)
    history = json.loads((directory/f"{stem}.json").read_text())
    snapshots = fc.snapshots(directory/f"{stem}-states", None, None, None)
    return history, snapshots


def resume(work, identity, days, states):
    """Accept only complete, contiguous batches from this exact replay."""
    previous, anchor, start = None, None, 0
    for folder in sorted(work.glob("report-*")):
        batch = json.loads((folder/"batch.json").read_text())
        end = batch["through"]
        if (batch["identity"] != identity or batch["start"] != start or
                not start < end < len(days) or folder.name != f"report-{end:04d}" or
                batch["flow"] != [h for d, (_, h) in states.items() if days[start] < d <= days[end]]):
            raise ValueError(f"Different replay inputs, horizon or missing batch at {folder.name}")
        if any(digest(folder/name) != checksum for name, checksum in batch["metrics"].items()):
            raise ValueError(f"Changed metrics in {folder.name}")
        if anchor is not None and anchor != batch["anchor"]:
            raise ValueError("Inconsistent balance anchor")
        start, anchor, previous = end, batch["anchor"], folder/"state.chk"
    if previous and digest(previous) != batch["checkpoint"]:
        raise ValueError("Changed Darcy checkpoint")
    return start, anchor, previous


def replay(args):
    import fcntl

    if args.threads < 1 or args.max_endpoints < 1:
        raise ValueError("Threads and maximum snapshots per interval must be positive")
    days = calendar(args.calendar, args.through)
    grid = reference(args.flow, days)
    dims, ids, states = grid
    identity = dict(backend=args.backend, threads=args.threads, deck=digest(args.deck),
                    solver=digest(args.solver), calendar=digest(args.calendar), dims=dims,
                    active=hashlib.sha256(ids).hexdigest(), initial=states[0][1])
    work = args.work or ROOT/"replay"/args.backend
    work.mkdir(parents=True, exist_ok=True)
    with (work/".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        start, anchor, previous = resume(work, identity, days, states)
        stream = iter(fc.restarts(args.flow.with_suffix(".UNRST"), days[-1]))
        if start < args.through and (not args.plan or args.seed):
            for d in states:
                if d > days[start]:
                    break
                next(stream)
        while start < args.through:
            importing = args.seed is not None
            with tempfile.TemporaryDirectory(dir=work) as name:
                temp = Path(name)
                out = temp/"batch"
                out.mkdir()
                checkpoint = out/"state.chk"
                stop = start+1
                if importing:
                    check_space(temp, len(ids), 0)
                    stem = args.backend if start == 0 else f"{args.backend}-{days[-1]}"
                    history, snapshots = seed(args.seed, stem, checkpoint)
                    stop = start + sum(r["report"] for r in history["reports"])
                    if not start < stop <= args.through or (start and stop != args.through):
                        raise ValueError("Seed outside requested horizon")
                prefix = [d for d in states if 0 < d <= days[stop]]
                endpoints = [d for d in prefix if d > days[start]]
                if not importing and len(endpoints) > args.max_endpoints:
                    raise ValueError(f"Report {stop} requires {len(endpoints)} simultaneous snapshots")
                check_space(temp, len(ids), 0 if importing else len(endpoints))
                print(args.backend, "reports", start+1, "to", stop, "through day", days[stop],
                      "Flow endpoints", len(endpoints), "seed" if importing else "solve", flush=True)
                if args.plan and not importing:
                    start = stop
                    continue
                if not importing:
                    history, snapshots = solve(args, temp, stop, prefix, previous, checkpoint)
                reports = validate_run(history, args.backend, len(ids), days[start:stop+1],
                                       endpoints, snapshots)
                check_checkpoint(checkpoint, stop, days[stop], history["reports"][-1], len(ids))
                check_space(temp, len(ids), 0)
                anchor = compare(out, reports, snapshots, stream, grid, anchor)
                stats = {k: history[k] for k in ("accepted", "rejected", "newton", "linear",
                         "metal_products", "metal_retries", "max_cnv", "max_balance",
                         "inventory_error", "simulation_s") if k in history}
                batch = dict(identity=identity, start=start, through=stop, day=days[stop],
                             imported=bool(importing), stats=stats, paired_days=endpoints,
                             flow=[states[d][1] for d in endpoints], anchor=anchor,
                             checkpoint=digest(checkpoint),
                             metrics={p.name: digest(p) for p in out.glob("*.csv")})
                save_json(out/"batch.json", batch)
                if not args.plan:
                    final = work/f"report-{stop:04d}"
                    out.rename(final)
                    if previous:
                        previous.unlink()
                    previous = final/"state.chk"
                start = stop
        print("Planned" if args.plan else "Compared", args.backend, len(states)-1,
              "Flow endpoints through report", start, "day", days[start])


def parse(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--backend", required=True, choices=("cpu", "metal"))
    p.add_argument("--through", type=int, required=True, help="Absolute deck report number")
    p.add_argument("--seed", type=Path, help="Import only. Read BACKEND.chk, BACKEND.json and "
                   "BACKEND-states/day-*.csv, then BACKEND-DAY.* for a continuation")
    p.add_argument("--plan", action="store_true", help="Check reference and any seed without solving or committing")
    p.add_argument("--work", type=Path, help="Defaults to target/volve/replay/BACKEND")
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--max-endpoints", type=int, default=16)
    p.add_argument("--solver", type=Path, default=ROOT/"darcy-src/target/release/darcy-history")
    p.add_argument("--calendar", type=Path, default=ROOT/"deck/deck.json")
    p.add_argument("--deck", type=Path, default=ROOT/"fullgrid/VOLVE.DATA")
    p.add_argument("--flow", type=Path, default=ROOT/"flow/VOLVE")
    return p.parse_args(argv)


if __name__ == "__main__":
    try:
        replay(parse())
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"Replay stopped. {exc}") from exc
