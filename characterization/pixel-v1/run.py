#!/usr/bin/env python3
"""Check Bitmap pixels and isolated Neuro input in three build modes."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

SLICE = Path(__file__).resolve().parent
ROOT = SLICE.parents[1]
PINS = SLICE.parent / "multiplication-v1"
LEGACY = PINS / "legacy" / "bitmap"
NEURO = PINS / "legacy" / "neuro"
EXPECTED_CHECKS = {"bitmap": 143, "neuro": 3}


def run(output, results, label, command):
    env = {**os.environ, "ASAN_OPTIONS": "detect_leaks=1:halt_on_error=1",
           "UBSAN_OPTIONS": "halt_on_error=1"}
    log = output / f"{label}.log"
    # Instrumenting the Bitmap translation units can take over 90s on WSL.
    timeout = 240 if label.endswith("-build") else 90
    try:
        completed = subprocess.run(
            command, cwd=ROOT, capture_output=True, timeout=timeout, env=env
        )
        log.write_bytes(completed.stdout + completed.stderr)
        result = dict(label=label, command=command, exit_code=completed.returncode,
                      log=str(log))
        if label.endswith("-tests"):
            counts = re.fullmatch(rb"RESULT passed=(\d+) failed=(\d+)\n", completed.stdout)
            result.update(passed=int(counts[1]) if counts else 0,
                          failed=int(counts[2]) if counts else None,
                          stderr_bytes=len(completed.stderr))
    except subprocess.TimeoutExpired as exc:
        log.write_bytes((exc.stdout or b"") + (exc.stderr or b"") + b"\nTimed out\n")
        result = dict(label=label, command=command, exit_code=124, log=str(log))
    results.append(result)
    print(label, result["exit_code"], result.get("passed", ""), flush=True)
    return result["exit_code"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    sources = json.loads((SLICE / "sources.json").read_text())
    for path, expected in sources["sha256"].items():
        if hashlib.sha256((LEGACY / path).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"Source hash mismatch: {path}")

    neuro_sources = [entry for entry in json.loads((PINS / "sources.json").read_text())
                     if entry["repository"] == "Neuro-Net-DLL" and entry["path"].startswith("src/")]
    required = {"src/math/matrix.h", "src/utilities/logger.h", "src/utilities/timer.h"}
    if {entry["path"] for entry in neuro_sources} != required:
        raise SystemExit("Unexpected Neuro source set")
    for entry in neuro_sources:
        path = NEURO / entry["path"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
            raise SystemExit(f"Source hash mismatch: {path}")

    results = []
    run(output, results, "compiler", ["g++", "--version"])
    run(output, results, "platform", ["uname", "-a"])
    modes = {
        "debug": ["-O0", "-g"],
        "release": ["-O2", "-DNDEBUG"],
        "sanitized": ["-O1", "-g", "-fsanitize=address,undefined",
                      "-fno-sanitize-recover=all", "-fno-omit-frame-pointer"],
    }
    for mode, flags in modes.items():
        executable = output / f"bitmap-{mode}"
        command = ["g++", "-std=c++20", "-Wall", "-Wextra", *flags,
                   "-I", str(LEGACY / "src"), "-I", str(LEGACY / "include"),
                   str(SLICE / "pixel.cpp"), str(LEGACY / "src/format/bitmap.cpp"),
                   str(LEGACY / "src/bitmap/bitmap.cpp"),
                   str(LEGACY / "src/bitmapfile/bitmap_file.cpp"), "-o", str(executable)]
        if run(output, results, f"bitmap-{mode}-build", command):
            continue
        fixtures = [output / f"bitmap-{mode}-{layout}.bmp"
                    for layout in ("24bit-top-down", "24bit-bottom-up", "32bit", "24bit-aligned")]
        gray = [output / f"gray-{mode}-{layout}.bmp"
                for layout in ("top-down", "bottom-up", "reversed")]
        if run(output, results, f"bitmap-{mode}-tests",
               [str(executable), *map(str, fixtures + gray)]):
            continue

        # Cross the legacy definition boundary with data only.
        reader = output / f"neuro-{mode}"
        command = ["g++", "-std=c++17", "-Wall", "-Wextra", "-Wno-unknown-pragmas",
                   *flags, "-I", str(NEURO / "src"), str(SLICE / "neuro_input.cpp"),
                   "-o", str(reader)]
        if run(output, results, f"neuro-{mode}-build", command) == 0:
            run(output, results, f"neuro-{mode}-tests",
                [str(reader), *(f"{path}.f32" for path in gray)])

    evidence = dict(sources=sources, neuro_sources=neuro_sources,
                    expected_checks=EXPECTED_CHECKS, results=results)
    (output / "results.json").write_text(json.dumps(evidence, indent=2) + "\n")
    tests = [result for result in results if "passed" in result]
    return int(
        any(result["exit_code"] != 0 for result in results)
        or len(tests) != len(modes) * len(EXPECTED_CHECKS)
        or any((result["passed"], result["failed"], result["stderr_bytes"])
               != (EXPECTED_CHECKS[result["label"].split("-")[0]], 0, 0) for result in tests)
    )


if __name__ == "__main__":
    raise SystemExit(main())
