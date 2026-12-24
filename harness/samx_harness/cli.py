"""`uv run verify` entry point.

    verify run [SUB...] [--case ID] [--bin PATH] [--cross-read] [--no-write]
    verify gen SUB [--case ID] [--check]      (needs Docker + reference image)
    verify scoreboard                          (rebuild metrics/scoreboard.{json,md})
    verify fuzz-record SUB MINUTES [--crashes N] [--target T ...]
    verify perf SUB [--runs N]                 (release build vs samtools, hyperfine in the reference image)
    verify mem [SUB] [--match RE] [--refresh-baseline] [--bin PATH]
                                               (release build vs samtools peak RSS in the reference image)
    verify large-check [SUB...] [--bin PATH]   (large tier vs samtools' cached md5, natively; for Windows)
    verify win-extra [--expect] [--match RE]   (pipes, >4 GB BAM, long paths, end-to-end pipelines vs samtools)
    verify remote HOST VERIFY-ARGS...          (helium = Linux reference runner, win = Windows VM)

Output is deliberately compact: one line per subcommand plus the first few mismatches.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime

from . import cases as casemod
from . import paths, reference, runner, scoreboard
from .paths import METRICS, default_bin, platform_name

MAX_SHOWN = 5


def _raw_summary(res: runner.SuiteResult) -> str:
    """Cases whose BGZF outputs were compared byte for byte with samtools' (runner._raw_check)."""
    checked = [r for r in res.results if r.raw != "not-run"]
    if not checked:
        return ""
    return f", raw bytes {sum(r.raw == 'pass' for r in checked)}/{len(checked)}"


def _run(ns: argparse.Namespace) -> int:
    subs = ns.subcommands or casemod.all_subcommands()
    only = set(ns.case) if ns.case else None
    if ns.match:
        import re

        pat = re.compile(ns.match)
        only = {c.id for s in (ns.subcommands or casemod.all_subcommands())
                for c in casemod.load(s).cases if pat.search(c.id)} | (only or set())
    bin_ = ns.bin or default_bin()
    if not bin_.exists():
        print(f"samx binary not found at {bin_} (cargo build first, or pass --bin)")
        return 2
    print(f"run: {bin_}")
    cross = ns.cross_read
    if cross and not reference.docker_available():
        print("--cross-read needs Docker with the reference image; skipping cross-read")
        cross = False
    suites = []
    failed = False
    for s in subs:
        res = runner.run_suite(s, bin_, only=only, cross_read=cross)
        suites.append(res)
        bad = [r for r in res.results if not r.ok]
        failed |= bool(bad)
        print(f"{s}: {res.passed}/{len(res.results)} cases pass, "
              f"flags {len(res.flags_covered)}/{len(res.flags_total)}"
              + (f", cross-read {scoreboard._cross(res)}" if cross else "")
              + _raw_summary(res))
        for r in bad[:ns.show]:
            print(f"  FAIL {r.id}: {r.detail}")
        if len(bad) > ns.show:
            print(f"  … {len(bad) - ns.show} more failing: {' '.join(r.id for r in bad[ns.show:])}")
        err = [r for r in res.results if r.stderr and r.stderr_known]
        if err:
            print(f"  stderr differs from samtools in {len(err)} approved case(s) "
                  "(KNOWN_DIFFERENCES #6)")
            for r in err[:ns.show_stderr]:
                print(f"  STDERR {r.id}: {r.stderr}")
        stale = [r.id for r in res.results if r.stderr_known and not r.stderr]
        if stale:
            print(f"  stderr now matches samtools, drop from tests/stderr_known.txt: {' '.join(stale)}")
    if not ns.no_write and not only:
        scoreboard.write_platform_results(ns.platform or platform_name(), suites, bin_=bin_)
        scoreboard.write()
    return 1 if failed else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="verify")
    sp = ap.add_subparsers(dest="cmd", required=True)

    r = sp.add_parser("run", help="run cases against samx")
    r.add_argument("subcommands", nargs="*")
    r.add_argument("--case", action="append")
    r.add_argument("--match", help="only case ids matching this regex (e.g. '^(?!.*-bam$)')")
    r.add_argument("--show", type=int, default=MAX_SHOWN, help="failures to print in full")
    r.add_argument("--bin", type=lambda s: __import__("pathlib").Path(s))
    r.add_argument("--cross-read", action="store_true")
    r.add_argument("--show-stderr", type=int, default=0, help="approved stderr differences to print")
    r.add_argument("--no-write", action="store_true", help="don't update metrics/")
    r.add_argument("--platform", help="override platform name in metrics/results")

    g = sp.add_parser("gen", help="generate expected outputs with reference samtools (Docker)")
    g.add_argument("subcommand")
    g.add_argument("--case", action="append")
    g.add_argument("--check", action="store_true", help="verify committed outputs reproduce")

    sp.add_parser("scoreboard")
    f = sp.add_parser("fuzz-record")
    f.add_argument("subcommand")
    f.add_argument("minutes", type=float)
    f.add_argument("--crashes", type=int, default=0)
    f.add_argument("--target", action="append", default=[], help="fuzz target(s) that ran")
    pf = sp.add_parser("perf", help="samx vs samtools wall time (tests/bench/SUB.toml)")
    pf.add_argument("subcommand")
    pf.add_argument("--bin", type=lambda s: __import__("pathlib").Path(s))
    pf.add_argument("--runs", type=int, default=5)
    pf.add_argument("--match", help="only the benches whose id matches this regex")
    pf.add_argument("--refresh-baseline", action="store_true",
                    help="re-time samtools too (its times are cached in metrics/perf-baseline.json)")
    mm = sp.add_parser("mem", help="samx vs samtools peak RSS (tests/bench/SUB.toml)")
    mm.add_argument("subcommand", nargs="?", help="subcommand to measure (omit for all)")
    mm.add_argument("--bin", type=lambda s: __import__("pathlib").Path(s))
    mm.add_argument("--match", help="only the benches whose id matches this regex")
    mm.add_argument("--refresh-baseline", action="store_true",
                    help="re-measure samtools too (its RSS is cached in metrics/mem-baseline.json)")
    lc = sp.add_parser("large-check", help="large-tier stdout checks vs samtools' cached md5, natively")
    lc.add_argument("subcommands", nargs="*")
    lc.add_argument("--bin", type=lambda s: __import__("pathlib").Path(s))
    lc.add_argument("--match", help="only the benches whose id matches this regex")
    wx = sp.add_parser("win-extra", help="pipes, >4 GB output, long paths, end-to-end pipelines vs samtools (largecheck.EXTRA)")
    wx.add_argument("--bin", type=lambda s: __import__("pathlib").Path(s))
    wx.add_argument("--match", help="only the checks whose id matches this regex")
    wx.add_argument("--expect", action="store_true",
                    help="cache samtools' results (helium, reference image) instead of running samx")
    rm = sp.add_parser("remote", help="run verify on a remote host (see harness/remote_hosts.toml)")
    rm.add_argument("host")
    rm.add_argument("verify_args", nargs=argparse.REMAINDER)

    ns = ap.parse_args(argv)
    if ns.cmd == "run":
        bad = paths.portability_problems()
        for b in bad:
            print(f"portability: {b}")
        if bad:
            return 1
        return _run(ns)
    if ns.cmd == "gen":
        if not reference.docker_available():
            print("Docker with image samx-reference:1.25 is required (docker build -t samx-reference:1.25 reference)")
            return 2
        return reference.generate(ns.subcommand, set(ns.case) if ns.case else None, ns.check)
    if ns.cmd == "scoreboard":
        print(scoreboard.render_md(scoreboard.write()), end="")
        return 0
    if ns.cmd == "fuzz-record":
        p = METRICS / "fuzz.json"
        d = json.loads(p.read_text()) if p.exists() else {}
        e = d.setdefault(ns.subcommand, {"minutes": 0, "crashes": 0})
        e["minutes"] += ns.minutes
        e["crashes"] += ns.crashes
        for t in ns.target:
            tm = e.setdefault("targets", {})
            tm[t] = round(tm.get(t, 0) + ns.minutes, 1)
        e["last"] = datetime.now(scoreboard.IST).isoformat(timespec="minutes")
        p.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")
        scoreboard.write()
        return 0
    if ns.cmd == "perf":
        from . import perf

        bin_ = ns.bin or default_bin(prefer="release")
        print(f"perf: {bin_}")
        return perf.run(ns.subcommand, bin_, ns.runs, ns.refresh_baseline, ns.match)
    if ns.cmd == "mem":
        from . import mem

        bin_ = ns.bin or default_bin(prefer="release")
        print(f"mem: {bin_}")
        return mem.run(ns.subcommand, bin_, ns.refresh_baseline, ns.match)
    if ns.cmd == "large-check":
        from . import largecheck

        bin_ = ns.bin or default_bin(prefer="release")
        print(f"large-check: {bin_}")
        return largecheck.run(bin_, ns.subcommands, ns.match)
    if ns.cmd == "win-extra":
        from . import largecheck

        bin_ = ns.bin or default_bin(prefer="release")
        return largecheck.extra(bin_, ns.expect, ns.match)
    if ns.cmd == "remote":
        from . import remote

        args = ns.verify_args[1:] if ns.verify_args[:1] == ["--"] else ns.verify_args
        return remote.main(ns.host, args)
    return 2


if __name__ == "__main__":
    sys.exit(main())
