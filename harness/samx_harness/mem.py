"""`verify mem [SUB]`: peak RSS of samx vs samtools on tests/bench/<SUB>.toml (run on helium).

Both tools run inside the reference container (same OS, same files), pinned to the CPUs in
SAMX_PERF_CPUS (default 40-47, reserved for benches on helium), under a Perl `wait4` wrapper that
records exact kernel `ru_maxrss` (KiB) with stdout redirected to `/dev/null`. Results go to
metrics/mem.json (informational; no pass/fail gate unless a command errors). samtools' peak RSS per
bench is cached in metrics/mem-baseline.json; `--refresh-baseline` re-measures samtools.
"""

from __future__ import annotations

import json
import re
import shlex
import shutil
import subprocess
import tempfile
import tomllib
from datetime import datetime
from pathlib import Path

from . import perf
from .paths import DATA, METRICS, REFERENCE_IMAGE, ROOT, provenance, scratch

FLAG_RATIO = 2.0
FLAG_KB = 100 * 1024  # 100 MiB


def _pl_str(s: str) -> str:
    return "pack('H*', '" + s.encode("utf-8").hex() + "')"


def _build_perl(jobs: list[tuple[int, list[str]]]) -> str:
    lines = [
        "use strict;",
        "use warnings;",
        "use POSIX qw(uname);",
        "",
        "my $arch = (uname())[4];",
        "my $sys_wait4 = ($arch eq 'aarch64') ? 260 : 61;",
        "",
        "sub measure {",
        "    my ($idx, @cmd) = @_;",
        "    my $err_file = \"/mem/$idx.err\";",
        "    my $pid = fork();",
        "    die \"fork: $!\" unless defined $pid;",
        "    if ($pid == 0) {",
        "        open(STDIN, '<', '/dev/null');",
        "        open(STDOUT, '>', '/dev/null');",
        "        open(STDERR, '>', $err_file);",
        "        exec(@cmd) or die \"exec $cmd[0]: $!\";",
        "    }",
        "    my $st = pack('i', 0);",
        "    my $ru = \"\\0\" x 256;",
        "    syscall($sys_wait4, $pid, $st, 0, $ru) == $pid or die \"wait4: $!\";",
        "    my ($maxrss) = unpack('x32 q', $ru);",
        "    my $code = unpack('i', $st);",
        "    my $exit = ($code & 127) ? 128 + ($code & 127) : ($code >> 8);",
        "    open(my $fh, '>', \"/mem/$idx.rss\") or die \"open: $!\";",
        "    print $fh \"$exit\\t$maxrss\\n\";",
        "    close($fh);",
        "}",
        "",
    ]
    for idx, argv in jobs:
        args_pl = ", ".join(_pl_str(a) for a in argv)
        lines.append(f"measure({idx}, {args_pl});")
    return "\n".join(lines) + "\n"


def _read_rss(mem_dir: Path, idx: int) -> tuple[int | None, str]:
    rss_path = mem_dir / f"{idx}.rss"
    err_path = mem_dir / f"{idx}.err"
    err_text = ""
    if err_path.exists():
        lines = err_path.read_text(errors="replace").strip().splitlines()
        err_text = lines[-1] if lines else ""
    if not rss_path.exists():
        return None, err_text or "missing rss output"
    parts = rss_path.read_text().strip().split("\t")
    if len(parts) != 2:
        return None, err_text or "malformed rss output"
    exit_code, rss_kb = int(parts[0]), int(parts[1])
    if exit_code != 0:
        return None, f"exit {exit_code}" + (f": {err_text}" if err_text else "")
    return rss_kb, ""


def _fmt_mb(kb: int | None) -> str:
    return f"{kb / 1024:.1f}" if kb is not None else "-"


def run(
    sub: str | None,
    bin_: Path,
    refresh: bool = False,
    match: str | None = None,
) -> int:
    if not bin_.exists():
        print(f"samx binary not found at {bin_} (cargo build --release first, or pass --bin)")
        return 2

    bench_dir = ROOT / "tests" / "bench"
    if sub is not None:
        if not (bench_dir / f"{sub}.toml").exists():
            print(f"no bench file tests/bench/{sub}.toml")
            return 2
        subs = [sub]
    else:
        subs = sorted(p.stem for p in bench_dir.glob("*.toml"))
        if not subs:
            print("no bench files in tests/bench/")
            return 2

    pat = re.compile(match) if match else None
    base_path = METRICS / "mem-baseline.json"
    baseline = json.loads(base_path.read_text()) if base_path.exists() else {}
    mem_path = METRICS / "mem.json"
    allm = json.loads(mem_path.read_text()) if mem_path.exists() else {}
    first_cpu = perf.CPUS.split(",")[0].split("-")[0]

    total_benches = 0
    total_errors = 0
    worst_1t: tuple[float, str, int, int] | None = None
    worst_dflt: tuple[float, str, int, int] | None = None
    flagged: list[tuple[str, str, int, int, float]] = []

    with tempfile.TemporaryDirectory(prefix="mem-", dir=scratch()) as tmp:
        frozen = Path(tmp) / "samx-under-test"
        shutil.copy2(bin_, frozen)
        prov = provenance(frozen)

        for s in subs:
            benches = tomllib.loads((bench_dir / f"{s}.toml").read_text()).get("bench", [])
            if pat:
                benches = [b for b in benches if pat.search(b["id"])]
            if not benches:
                if sub is not None:
                    print(f"no benchmarks in tests/bench/{s}.toml")
                    return 2
                continue

            total_benches += len(benches)
            cmd = s.replace("_", "-")
            sub_dir = Path(tmp) / s
            out_dir = sub_dir / "out"
            mem_dir = sub_dir / "mem"
            out_dir.mkdir(parents=True)
            mem_dir.mkdir(parents=True)

            jobs: list[tuple[int, list[str]]] = []
            plan: list[dict] = []
            for b in benches:
                args, sx_args = perf.bench_args(s, b)
                pin = (
                    ["taskset", "-c", first_cpu]
                    if s in perf.NO_THREAD_OPTION and sx_args is not args
                    else []
                )
                st_argv = ["samtools", cmd, *args]
                st_cmd = " ".join(shlex.quote(x) for x in st_argv)
                sx_argv = [*pin, "/samx/samx", cmd, *sx_args]
                dflt_argv = ["/samx/samx", cmd, *args] if sx_args is not args else None

                key = f"{s}/{b['id']}"
                cached = baseline.get(key)
                if (
                    refresh
                    or not cached
                    or cached.get("cmd") != st_cmd
                    or "samtools_rss_kb" not in cached
                ):
                    cached = None

                st_idx = None
                if cached is None:
                    st_idx = len(jobs)
                    jobs.append((st_idx, st_argv))
                sx_idx = len(jobs)
                jobs.append((sx_idx, sx_argv))
                dflt_idx = None
                if dflt_argv is not None:
                    dflt_idx = len(jobs)
                    jobs.append((dflt_idx, dflt_argv))

                plan.append(
                    {
                        "id": b["id"],
                        "key": key,
                        "st_cmd": st_cmd,
                        "cached": cached,
                        "st_idx": st_idx,
                        "sx_idx": sx_idx,
                        "dflt_idx": dflt_idx,
                    }
                )

            (mem_dir / "run.pl").write_text(_build_perl(jobs))
            docker = [
                "docker", "run", "--rm", "--network=none",
                "-v", f"{DATA}:/data:ro",
                "-v", f"{out_dir}:/out",
                "-v", f"{mem_dir}:/mem",
                "-v", f"{frozen}:/samx/samx:ro",
            ]
            if perf.LARGE.exists():
                docker += ["-v", f"{perf.LARGE}:/large:ro"]
            docker += [REFERENCE_IMAGE, "taskset", "-c", perf.CPUS, "perl", "/mem/run.pl"]

            print(f"{s}: measuring {len(benches)} bench(es) ({len(jobs)} run(s))...", flush=True)
            with perf._bench_lock():
                r = subprocess.run(docker, capture_output=True, text=True)

            results: dict[str, dict] = {}
            if r.returncode != 0:
                tail = r.stderr.strip().splitlines()[-3:]
                print(f"  {s}: container failed: {tail}")
                for item in plan:
                    results[item["id"]] = {"error": True}
                    total_errors += 1
            else:
                baseline_dirty = False
                for item in plan:
                    bid = item["id"]
                    key = item["key"]
                    cached = item["cached"]
                    if cached is not None:
                        st_kb = cached["samtools_rss_kb"]
                        st_cached = True
                    else:
                        st_kb, st_err = _read_rss(mem_dir, item["st_idx"])
                        st_cached = False
                        if st_kb is None:
                            print(f"  {bid}: samtools failed: {st_err}")
                            results[bid] = {"error": True}
                            total_errors += 1
                            continue
                        baseline[key] = {
                            "cmd": item["st_cmd"],
                            "samtools_rss_kb": st_kb,
                            "at": datetime.now().isoformat(timespec="minutes"),
                        }
                        baseline_dirty = True

                    sx_kb, sx_err = _read_rss(mem_dir, item["sx_idx"])
                    if sx_kb is None:
                        print(f"  {bid}: samx failed: {sx_err}")
                        results[bid] = {"error": True}
                        total_errors += 1
                        continue

                    ratio = round(sx_kb / st_kb, 3) if st_kb else None
                    entry: dict = {
                        "samtools_rss_kb": st_kb,
                        "samx_rss_kb": sx_kb,
                        "ratio": ratio,
                    }
                    note = "  (samtools rss cached)" if st_cached else ""
                    if ratio is not None:
                        if worst_1t is None or ratio > worst_1t[0]:
                            worst_1t = (ratio, key, sx_kb, st_kb)
                        if ratio > FLAG_RATIO and sx_kb > FLAG_KB:
                            flagged.append((key, "1t", sx_kb, st_kb, ratio))

                    if item["dflt_idx"] is not None:
                        dflt_kb, dflt_err = _read_rss(mem_dir, item["dflt_idx"])
                        if dflt_kb is None:
                            print(f"  {bid}: samx default-threads failed: {dflt_err}")
                            results[bid] = {"error": True}
                            total_errors += 1
                            continue
                        dflt_ratio = round(dflt_kb / st_kb, 3) if st_kb else None
                        entry["samx_default_rss_kb"] = dflt_kb
                        entry["default_threads_ratio"] = dflt_ratio
                        if dflt_ratio is not None:
                            note += f"  (default threads {_fmt_mb(dflt_kb)} MiB, ratio {dflt_ratio:.2f})"
                            if worst_dflt is None or dflt_ratio > worst_dflt[0]:
                                worst_dflt = (dflt_ratio, key, dflt_kb, st_kb)
                            if dflt_ratio > FLAG_RATIO and dflt_kb > FLAG_KB:
                                flagged.append((key, "default", dflt_kb, st_kb, dflt_ratio))

                    results[bid] = entry
                    r_str = f"{ratio:.2f}" if ratio is not None else "-"
                    print(
                        f"  {bid}: samtools {_fmt_mb(st_kb)} MiB  "
                        f"samx {_fmt_mb(sx_kb)} MiB  ratio {r_str}{note}"
                    )

                if baseline_dirty:
                    base_path.write_text(json.dumps(baseline, indent=1, sort_keys=True) + "\n")

            now = datetime.now().isoformat(timespec="minutes")
            stamped = {k: {**v, "at": now, **prov} for k, v in results.items()}
            if match and s in allm:
                merged = {**allm[s].get("benches", {}), **stamped}
                same_bin = prov.get("bin_sha256") and allm[s].get("bin_sha256") == prov.get("bin_sha256")
                top_prov = prov if same_bin else {}
            else:
                merged = stamped
                top_prov = prov

            ratios = [e["ratio"] for e in merged.values() if e.get("ratio") is not None]
            dflt_ratios = [
                e["default_threads_ratio"]
                for e in merged.values()
                if e.get("default_threads_ratio") is not None
            ]
            sx_kbs = [e["samx_rss_kb"] for e in merged.values() if "samx_rss_kb" in e]
            dflt_kbs = [
                e["samx_default_rss_kb"] for e in merged.values() if "samx_default_rss_kb" in e
            ]
            st_kbs = [e["samtools_rss_kb"] for e in merged.values() if "samtools_rss_kb" in e]

            worst_r = max(ratios) if ratios else None
            worst_dr = max(dflt_ratios) if dflt_ratios else None
            max_sx_mb = round(max(sx_kbs) / 1024, 2) if sx_kbs else None
            max_dflt_mb = round(max(dflt_kbs) / 1024, 2) if dflt_kbs else None
            max_st_mb = round(max(st_kbs) / 1024, 2) if st_kbs else None

            allm[s] = {
                "worst_ratio": worst_r,
                "worst_default_ratio": worst_dr,
                "max_samx_mb": max_sx_mb,
                "max_samx_default_mb": max_dflt_mb,
                "max_samtools_mb": max_st_mb,
                "benches": merged,
                "at": now,
                **top_prov,
            }
            mem_path.write_text(json.dumps(allm, indent=1, sort_keys=True) + "\n")

            summary = f"{s}: worst ratio {worst_r}"
            if worst_dr is not None:
                summary += f"  worst default ratio {worst_dr}"
            summary += f"  (max samtools {max_st_mb} MiB, samx {max_sx_mb} MiB)"
            print(summary, flush=True)

    if total_benches == 0:
        print(f"no benchmarks matched {match!r}")
        return 2

    print("\nmem summary:")
    print(f"  benches: {total_benches}, errors: {total_errors}")
    if worst_1t is not None:
        r, key, sx_kb, st_kb = worst_1t
        print(f"  worst 1t ratio:      {r:.2f}x on {key} ({_fmt_mb(sx_kb)} vs {_fmt_mb(st_kb)} MiB)")
    if worst_dflt is not None:
        r, key, dflt_kb, st_kb = worst_dflt
        print(f"  worst default ratio: {r:.2f}x on {key} ({_fmt_mb(dflt_kb)} vs {_fmt_mb(st_kb)} MiB)")
    if flagged:
        print("  benches >2x samtools and >100 MiB:")
        for key, kind, sx_kb, st_kb, r in flagged:
            print(f"    {key} ({kind}): {_fmt_mb(sx_kb)} MiB vs {_fmt_mb(st_kb)} MiB ({r:.2f}x)")
    else:
        print("  benches >2x samtools and >100 MiB: none")

    return 1 if total_errors else 0
