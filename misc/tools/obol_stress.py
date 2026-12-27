#!/usr/bin/env python3
# BRL-CAD
# Copyright (c) 2026 United States Government as represented by
# the U.S. Army Research Laboratory.
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Exercise concurrent cache writers and minimize failing display replays."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import random
import stat
import subprocess
import tempfile


def run(build, scenario, cwd=None, **settings):
    executable = build / "src/libged/tests/draw/ged_test_obol_stress"
    env = dict(os.environ, BRLCAD_ROOT=str(build), **settings)
    try:
        result = subprocess.run([executable, scenario], cwd=cwd or build, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=180, text=True, errors="replace")
    except subprocess.TimeoutExpired:
        return "timeout", f"{scenario} timed out"
    if result.returncode:
        failure = next((line for line in result.stdout.splitlines()
                        if line.startswith("FAIL")), "abnormal exit")
        return (result.returncode, failure), result.stdout
    return None, result.stdout


def minimize(trace, reproduces):
    """Keep only deletions that reproduce the same failure."""
    width = len(trace)
    while width:
        start = 0
        while start + width <= len(trace):
            candidate = trace[:start] + trace[start + width:]
            if reproduces(candidate):
                trace = candidate
            else:
                start += width
        width //= 2
    return trace


def contend(build):
    with tempfile.TemporaryDirectory(dir=build) as root:
        failure, log = run(build, "--prepare-cache", cwd=root)
        if failure:
            raise SystemExit(f"Could not prepare shared fixture\n{log}")
        cache = Path(root) / "cache"
        fixture = Path(root) / "fixture" / "budget.g"
        original = fixture.read_bytes()

        def draw(phase):
            failure, log = run(build, "--shared-cache", cwd=root)
            print(f"{phase}\n{log}", flush=True)
            if failure or fixture.read_bytes() != original:
                raise SystemExit(f"Shared draw failed or changed the database ({phase})")

        with ThreadPoolExecutor(max_workers=2) as pool:
            writers = [pool.submit(draw, "concurrent cold start") for _ in range(2)]
            for writer in writers:
                writer.result()
        if not any(p.stat().st_size for p in cache.rglob("data.mdb")):
            raise SystemExit("Shared cache has no LMDB data")
        marker = cache / ".DbDrawCache" / "draw_data.format"
        version = marker.read_bytes()
        if not version.strip().isdigit():
            raise SystemExit("Invalid cache format after concurrent draws")
        for phase in ("warm", "interrupted marker"):
            if phase != "warm":
                marker.write_bytes(b"")
            draw(phase)
            if marker.read_bytes() != version:
                raise SystemExit(f"Incorrect cache format ({phase})")

        # A file occupying the cache directory prevents writes even under
        # privileged CI accounts where chmod alone cannot force the failure.
        cache.rename(Path(root) / "warm")
        cache.mkdir()
        obstruction = marker.parent
        marker.mkdir(parents=True)
        draw("blocked format marker")
        if not marker.is_dir() or any(marker.iterdir()):
            raise SystemExit("Draw modified an unrelated format-marker directory")
        marker.rmdir()
        if os.name == "posix":
            mode = stat.S_IMODE(obstruction.stat().st_mode)
            try:
                obstruction.chmod(stat.S_IRUSR | stat.S_IXUSR)
                if os.access(obstruction, os.W_OK):
                    print("SKIP read-only cache, account can override permissions")
                else:
                    draw("read-only cache")
                    if any(obstruction.iterdir()):
                        raise SystemExit("Draw populated a read-only cache")
            finally:
                obstruction.chmod(mode)
        obstruction.rmdir()

        sentinel = b"unrelated file"
        obstruction.write_bytes(sentinel)
        draw("blocked cache")
        if obstruction.read_bytes() != sentinel:
            raise SystemExit("Draw replaced an unrelated file")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--runs", type=int, default=10)
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    build = args.build.resolve()
    randomizer = random.Random(args.seed)
    print(f"seed={args.seed}", flush=True)
    contend(build)

    def replay(trace):
        return run(build, "incremental_redraw", GED_STRESS_TRACE=trace)

    for _ in range(args.runs):
        trace = "".join(randomizer.choices("abzwsrgpcv", k=24))
        failure, log = replay(trace)
        print(log, flush=True)
        if failure:
            if failure != "timeout" and replay(trace)[0] == failure:
                trace = minimize(trace, lambda candidate: replay(candidate)[0] == failure)
            raise SystemExit(f"Replay with GED_STRESS_TRACE='{trace}' ged_test_obol_stress incremental_redraw")


if __name__ == "__main__":
    main()
