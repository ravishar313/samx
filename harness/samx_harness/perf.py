"""`verify perf SUB`: wall time of samx vs samtools on tests/bench/<SUB>.toml (run on helium).

Both tools run inside the reference container (same OS, same files, page cache warmed) under
hyperfine, pinned to the CPUs in SAMX_PERF_CPUS (default 40-47, reserved for benches on helium);
samx is the release build of this tree, mounted read-only. The gate is max(samx / samtools) <= 1.0
over the benchmark set (never slower than samtools). Results go to metrics/perf.json.
samtools' time and stdout md5 per bench are cached in metrics/perf-baseline.json (samtools 1.25 is
pinned), so a run times only samx; `--refresh-baseline` re-times samtools.

Bench file:
    [[bench]]
    id = "bam-to-sam"
    args = ["{large:hg002_chr20.bam}"]      # args after `view`; output is discarded by hyperfine
    threads = 1                            # optional; adds `-@ N` to both tools when > 1

    check = "stdout"                       # optional; also compare both tools' stdout (md5)

Placeholders: {in:REL} = tests/data/small/REL, {large:REL} = /data/shared/samx-data/large/REL.
`check = "stdout"` makes the large tier a conformance check too: a differing md5 fails the bench.
"""

from __future__ import annotations

import contextlib
import json
import os
import shlex
import shutil
import subprocess
import tempfile
import tomllib
from datetime import datetime
from pathlib import Path

from .paths import DATA, METRICS, REFERENCE_IMAGE, ROOT, provenance, scratch

LARGE = Path(os.environ.get("SAMX_LARGE_DIR", "/data/shared/samx-data/large"))


# CPUs the benches run on (SAMX_PERF_CPUS overrides); everything else on helium is kept off them.
CPUS = os.environ.get("SAMX_PERF_CPUS", "40-47")

# Every session's benches share the reserved CPUs, so one bench runs at a time machine-wide: each
# timed bench holds this lock (SAMX_PERF_LOCK overrides; empty disables).
LOCK = os.environ.get("SAMX_PERF_LOCK", "/data/shared/samx-env/perf.lock")


@contextlib.contextmanager
def _bench_lock():
    if not LOCK or not Path(LOCK).parent.is_dir():
        yield
        return
    import fcntl  # Unix only; perf runs on helium (largecheck imports this module on Windows)

    with open(LOCK, "a") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("  (waiting for another session's bench to finish)", flush=True)
            fcntl.flock(f, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


GATE = 1.0  # samx wall time / samtools wall time, per bench (Ravi, 2026-12-05)
# Subcommands where samx runs extra threads without `-@` (samx_core::threads). Single-thread benches
# give samx `-@ 0` there, so the gate compares equal thread counts; samx's default is timed too.
DEFAULT_THREADED = {
    "view", "index", "sort", "flagstat", "idxstats", "depth", "coverage", "merge", "fixmate", "markdup",
    "import", "reset", "checksum",
    "mpileup", "bedcov", "calmd", "addreplacerg",
    "stats",
    "fastq", "fasta", "collate", "cat", "split",
}
# Output lines that legitimately differ between the timed commands (`-@ 0` added for samx).
STDOUT_FILTER = {
    # `samtools stats` prints its own argv.
    "stats": "grep -v '^# The command line was:'",
}
# Subcommands without `-@` (samtools rejects it): the single-thread samx run is pinned to one CPU
# instead, so `available_parallelism` is 1 and samx_core::threads::default_extra() is 0.
NO_THREAD_OPTION = {"coverage", "mpileup", "bedcov", "cat"}
DEFAULT_THREADED |= {"head"}
DEFAULT_THREADED |= {"flags", "quickcheck"}
NO_THREAD_OPTION |= {"flags", "quickcheck"}
DEFAULT_THREADED |= {"consensus", "reference", "depad"}
NO_THREAD_OPTION |= {"depad"}
DEFAULT_THREADED |= {"tview"}
NO_THREAD_OPTION |= {"tview"}
DEFAULT_THREADED |= {"phase", "targetcut"}
NO_THREAD_OPTION |= {"phase", "targetcut"}
DEFAULT_THREADED |= {"ampliconclip", "ampliconstats"}
# `ampliconstats` prints its own argv (samx's run has `-@ 0` added).
STDOUT_FILTER["ampliconstats"] = "grep -v '^SS.Command line:'"


def _render(a: str) -> str:
    return a.replace("{in:", "/data/small/").replace("{large:", "/large/").replace("}", "")


def bench_args(sub: str, b: dict) -> tuple[list[str], list[str]]:
    """The bench's arguments for samtools and for the gated samx run (`-@ 0` added where samx
    would otherwise run extra threads). The same list object when they are equal."""
    args = [_render(a) for a in b["args"]]
    sx_args = args
    if b.get("threads", 1) > 1:
        args = sx_args = ["-@", str(b["threads"]), *args]
    elif sub in DEFAULT_THREADED:
        sx_args = [*args] if sub in NO_THREAD_OPTION else ["-@", "0", *args]
    return args, sx_args


def run(sub: str, bin_: Path, runs: int = 5, refresh: bool = False, match: str | None = None) -> int:
    benches = tomllib.loads((ROOT / "tests" / "bench" / f"{sub}.toml").read_text()).get("bench", [])
    if match:
        # Only the matching benches run; the other entries in metrics/perf.json are kept.
        import re

        pat = re.compile(match)
        benches = [b for b in benches if pat.search(b["id"])]
    if not benches:
        print(f"no benchmarks in tests/bench/{sub}.toml")
        return 2
    base_path = METRICS / "perf-baseline.json"
    baseline = json.loads(base_path.read_text()) if base_path.exists() else {}
    first_cpu = CPUS.split(",")[0].split("-")[0]
    # Bench files are named after the subcommand with `_` for `-` (tests/bench/cram_size.toml).
    cmd = sub.replace("_", "-")
    results = {}
    with tempfile.TemporaryDirectory(prefix="perf-", dir=scratch()) as tmp:
        # Bench a private copy: a concurrent cargo build replacing the binary mid-run would make
        # docker bind-mount a missing path (hyperfine then fails with "No such file").
        frozen = Path(tmp) / "samx-under-test"
        shutil.copy2(bin_, frozen)
        prov = provenance(frozen)
        for b in benches:
            args, sx_args = bench_args(sub, b)
            pin = ["taskset", "-c", first_cpu] if sub in NO_THREAD_OPTION and sx_args is not args else []
            st_cmd = " ".join(shlex.quote(x) for x in ["samtools", cmd, *args])
            sx_cmds = [" ".join(shlex.quote(x) for x in [*pin, "/samx/samx", cmd, *sx_args])]
            if sx_args is not args:
                sx_cmds.append(" ".join(shlex.quote(x) for x in ["/samx/samx", cmd, *args]))
            key = f"{sub}/{b['id']}"
            check = b.get("check") == "stdout"
            # samtools 1.25 never changes: its time (and stdout md5) is measured once per bench
            # command and CPU set, and re-measured only with --refresh-baseline.
            cached = baseline.get(key)
            if refresh or not cached or cached.get("cmd") != st_cmd or cached.get("cpus") != CPUS \
                    or (check and not cached.get("md5")):
                cached = None
            cmds = sx_cmds if cached else [st_cmd, *sx_cmds]
            out = f"/out/{b['id']}.json"
            docker = [
                "docker", "run", "--rm", "--network=none",
                "-v", f"{DATA}:/data:ro", "-v", f"{tmp}:/out",
                "-v", f"{frozen}:/samx/samx:ro",
            ]
            if LARGE.exists():
                docker += ["-v", f"{LARGE}:/large:ro"]
            docker += [REFERENCE_IMAGE]
            # Benches run on CPUs reserved for them (helium: 40-47; builds and fuzz use 0-15 and 24-39, off their hyperthread siblings 16-23).
            argv = [*docker, "taskset", "-c", CPUS, "hyperfine", "-N", "--warmup", "1",
                    "--runs", str(runs), "--style", "none", "--export-json", out, *cmds]
            with _bench_lock():
                r = subprocess.run(argv, capture_output=True, text=True)
            if r.returncode != 0:
                print(f"  {b['id']}: hyperfine failed: {r.stderr.strip().splitlines()[-1:]}")
                results[b["id"]] = {"error": True}
                continue
            data = [d["mean"] for d in json.loads((Path(tmp) / f"{b['id']}.json").read_text())["results"]]
            if cached:
                st, sxs = cached["samtools_s"], data
            else:
                st, sxs = data[0], data[1:]
                cached = {"cmd": st_cmd, "cpus": CPUS, "samtools_s": round(st, 4),
                          "at": datetime.now().isoformat(timespec="minutes")}
                baseline[key] = cached
            sx = sxs[0]
            entry = {"samtools_s": round(st, 4), "samx_s": round(sx, 4), "ratio": round(sx / st, 3)}
            note = "" if len(cmds) > len(sx_cmds) else "  (samtools time cached)"
            if len(sxs) > 1:
                dflt = sxs[1]
                entry["samx_default_threads_s"] = round(dflt, 4)
                entry["default_threads_ratio"] = round(dflt / st, 3)
                note += f"  (default threads {dflt:.3f}s, ratio {dflt / st:.2f})"
            if check:
                if not cached.get("md5"):
                    # A failed samtools run is not cached (None would never be re-measured).
                    md5 = _md5s(docker, [st_cmd], STDOUT_FILTER.get(sub))[0]
                    if md5:
                        cached["md5"] = md5
                    else:
                        cached.pop("md5", None)
                sums = _md5s(docker, sx_cmds, STDOUT_FILTER.get(sub))
                same = bool(cached.get("md5")) and None not in sums and set(sums) == {cached["md5"]}
                entry["stdout_match"] = same
                note += "  stdout identical" if same else "  STDOUT DIFFERS"
            results[b["id"]] = entry
            print(f"  {b['id']}: samtools {st:.3f}s  samx {sx:.3f}s  ratio {sx / st:.2f}{note}")
            base_path.write_text(json.dumps(baseline, indent=1, sort_keys=True) + "\n")
    mismatched = [k for k, r in results.items() if r.get("stdout_match") is False]
    ratios = [r["ratio"] for r in results.values() if "ratio" in r]
    worst = max(ratios) if ratios else None
    p = METRICS / "perf.json"
    allp = json.loads(p.read_text()) if p.exists() else {}
    now = datetime.now().isoformat(timespec="minutes")
    stamped = {k: {**v, "at": now, **prov} for k, v in results.items()}
    if match and sub in allp:
        merged = {**allp[sub].get("benches", {}), **stamped}
        merged_ratios = [r["ratio"] for r in merged.values() if "ratio" in r]
        same_bin = prov.get("bin_sha256") and allp[sub].get("bin_sha256") == prov.get("bin_sha256")
        top_prov = prov if same_bin else {}
        allp[sub] = {"ratio": max(merged_ratios) if merged_ratios else None, "benches": merged,
                     "at": now, **top_prov}
    else:
        allp[sub] = {"ratio": worst, "benches": stamped, "at": now, **prov}
    p.write_text(json.dumps(allp, indent=1, sort_keys=True) + "\n")
    print(f"{sub}: worst ratio {worst}")
    if mismatched:
        print(f"{sub}: stdout differs from samtools on {', '.join(mismatched)}")
    ok = worst is not None and worst <= GATE and len(ratios) == len(benches) and not mismatched
    return 0 if ok else 1


def _md5s(docker_prefix: list[str], cmds: list[str], filt: str | None = None) -> list[str | None]:
    """Run each command once in the container; the md5 of each one's stdout, after `filt` (a
    shell filter) when given (None if it failed)."""
    pipe = f" | {filt}" if filt else ""
    out: list[str | None] = []
    for c in cmds:
        r = subprocess.run([*docker_prefix, "bash", "-c", f"set -o pipefail; {c}{pipe} | md5sum"],
                           capture_output=True, text=True)
        out.append(r.stdout.split()[0] if r.returncode == 0 and r.stdout.strip() else None)
    return out
