"""metrics/scoreboard.json + scoreboard.md: generated, never hand-edited.

Inputs (all under metrics/):
    results/<platform>.json   written by `verify run` on each platform
    fuzz.json                 {"<subcommand>": {"minutes": N, "crashes": N, "date": ...}} via `verify fuzz-record`
    perf.json                 {"<subcommand>": {"ratio": x, ...}} via `verify perf`
    mem.json                  {"<subcommand>": {"worst_ratio": x, ...}} via `verify mem`
    ci.json                   {"<platform>": "green|red|unknown"} via `verify ci-status`
"""

from __future__ import annotations

import json
from datetime import datetime, timezone, timedelta
from pathlib import Path

from .paths import METRICS, provenance


def _preserve_cross_read(old: dict | None, new_cross: str, prov: dict) -> str:
    """Keep a recorded `cross_read` outcome (`pass`/`fail`) across non-cross reruns only for the exact same binary."""
    if new_cross != "not-run" or not old:
        return new_cross
    sha = prov.get("bin_sha256")
    if old.get("cross_read") in ("pass", "fail") and sha and old.get("bin_sha256") == sha:
        return old["cross_read"]
    return new_cross

IST = timezone(timedelta(hours=5, minutes=30))


def _load(p: Path) -> dict:
    return json.loads(p.read_text()) if p.exists() else {}


def write_platform_results(platform: str, suites: list, bin_: Path | None = None) -> Path:
    out = METRICS / "results" / f"{platform}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    prev = _load(out)
    prov = provenance(bin_)
    for s in suites:
        prev[s.subcommand] = {
            "pass": s.passed,
            "total": len(s.results),
            "failed": [r.id for r in s.results if not r.ok],
            "flags_covered": s.flags_covered,
            "flags_total": s.flags_total,
            "cross_read": _preserve_cross_read(prev.get(s.subcommand), _cross(s), prov),
            "stderr_differs": [r.id for r in s.results if r.stderr],
            "at": datetime.now(IST).isoformat(timespec="minutes"),
            **prov,
        }
    out.write_text(json.dumps(prev, indent=1, sort_keys=True) + "\n")
    return out


def _cross(s) -> str:
    vals = {r.cross_read for r in s.results}
    if "fail" in vals:
        return "fail"
    if "pass" in vals:
        return "pass"
    return "not-run"


def _perf_ratio(entry: dict) -> float | None:
    benches = entry.get("benches") or {}
    ratios = [b["ratio"] for b in benches.values() if "ratio" in b]
    return max(ratios) if ratios else entry.get("ratio")


def _mem_summary(entry: dict) -> dict:
    benches = entry.get("benches") or {}
    ratios = [b["ratio"] for b in benches.values() if b.get("ratio") is not None]
    dflt_ratios = [
        b["default_threads_ratio"]
        for b in benches.values()
        if b.get("default_threads_ratio") is not None
    ]
    sx_kbs = [b["samx_rss_kb"] for b in benches.values() if "samx_rss_kb" in b]
    dflt_kbs = [
        b["samx_default_rss_kb"] for b in benches.values() if "samx_default_rss_kb" in b
    ]
    st_kbs = [b["samtools_rss_kb"] for b in benches.values() if "samtools_rss_kb" in b]
    return {
        "mem_ratio": max(ratios) if ratios else entry.get("worst_ratio"),
        "mem_default_ratio": max(dflt_ratios) if dflt_ratios else entry.get("worst_default_ratio"),
        "mem_max_samx_mb": round(max(sx_kbs) / 1024, 2) if sx_kbs else entry.get("max_samx_mb"),
        "mem_max_samx_default_mb": (
            round(max(dflt_kbs) / 1024, 2) if dflt_kbs else entry.get("max_samx_default_mb")
        ),
        "mem_max_samtools_mb": (
            round(max(st_kbs) / 1024, 2) if st_kbs else entry.get("max_samtools_mb")
        ),
    }


def _fmt_mb(mb: float | None) -> str:
    if mb is None:
        return "-"
    return f"{mb:.1f}M" if mb < 10 else f"{mb:.0f}M"


def build() -> dict:
    # <platform>.json are the case results; <platform>-large.json / -extra.json (verify
    # large-check / win-extra) have their own shape and are not per-subcommand.
    platforms = {p.stem: _load(p) for p in sorted((METRICS / "results").glob("*.json"))
                 if "-" not in p.stem}
    fuzz, perf, mem, ci = (
        _load(METRICS / "fuzz.json"),
        _load(METRICS / "perf.json"),
        _load(METRICS / "mem.json"),
        _load(METRICS / "ci.json"),
    )
    subs = sorted({s for r in platforms.values() for s in r})
    # metrics/gates.json: {"<platform>": {"status": "deferred", "reason": "..."}} for a required
    # platform that cannot run yet. It shows as deferred (never green) until real results exist.
    gates = _load(METRICS / "gates.json")
    deferred = {p: (g.get("status", "deferred"), g.get("reason", "")) for p, g in gates.items()}
    board: dict = {
        "subcommands": {},
        "gates": {p: {"status": v, "reason": why} for p, (v, why) in deferred.items()},
    }
    for s in subs:
        per = {p: r[s] for p, r in platforms.items() if s in r}
        best = max(per.values(), key=lambda r: (r["total"], r["at"]))
        covered = sorted({f for r in per.values() for f in r["flags_covered"]})
        cross = [r["cross_read"] for r in per.values() if r["cross_read"] != "not-run"]
        board["subcommands"][s] = {
            "cases": {"pass": best["pass"], "total": best["total"]},
            "flags": {
                "covered": len(covered),
                "total": len(best["flags_total"]),
                "missing": sorted(set(best["flags_total"]) - set(covered)),
            },
            "platforms": {
                **{p: v for p, (v, _) in deferred.items()},
                **{p: ("green" if r["pass"] == r["total"] and r["total"] else "red") for p, r in per.items()},
            },
            "ci": ci.get(s, ci.get("_all", {})),
            "cross_read": "fail" if "fail" in cross else ("pass" if cross else "not-run"),
            "fuzz_minutes": fuzz.get(s, {}).get("minutes", 0),
            "perf_ratio": _perf_ratio(perf.get(s, {})),
            **_mem_summary(mem.get(s, {})),
        }
    return board


def render_md(board: dict) -> str:
    lines = [
        "# samx scoreboard",
        "",
        "Generated by `uv run verify scoreboard`. Do not edit.",
        "",
        "| subcommand | cases | flags | cross-read | fuzz min | perf (x samtools) | mem (1t) | mem (dflt) | peak rss | local platforms | CI |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for s, b in board["subcommands"].items():
        plats = " ".join(f"{p}:{v}" for p, v in b["platforms"].items())
        ci = " ".join(f"{p}:{v}" for p, v in b["ci"].items()) if b["ci"] else "-"
        perf = f'{b["perf_ratio"]:.2f}' if b["perf_ratio"] is not None else "-"
        mem_1t = f'{b["mem_ratio"]:.2f}' if b.get("mem_ratio") is not None else "-"
        mem_dflt = f'{b["mem_default_ratio"]:.2f}' if b.get("mem_default_ratio") is not None else "-"
        sx_peak = max(
            (x for x in (b.get("mem_max_samx_mb"), b.get("mem_max_samx_default_mb")) if x is not None),
            default=None,
        )
        st_peak = b.get("mem_max_samtools_mb")
        if sx_peak is not None and st_peak is not None:
            peak_rss = f"{_fmt_mb(sx_peak)}/{_fmt_mb(st_peak)}"
        elif sx_peak is not None:
            peak_rss = _fmt_mb(sx_peak)
        else:
            peak_rss = "-"
        lines.append(
            f'| {s} | {b["cases"]["pass"]}/{b["cases"]["total"]} | {b["flags"]["covered"]}/{b["flags"]["total"]} '
            f'| {b["cross_read"]} | {b["fuzz_minutes"]} | {perf} | {mem_1t} | {mem_dflt} | {peak_rss} | {plats} | {ci} |'
        )
    for p, g in board.get("gates", {}).items():
        lines.append(f"\n{p}: {g['status']} ({g['reason']})")
    for s, b in board["subcommands"].items():
        if b["flags"]["missing"]:
            lines.append(f"\n{s} flags not yet covered: {' '.join(b['flags']['missing'])}")
    return "\n".join(lines) + "\n"


def write() -> dict:
    board = build()
    (METRICS / "scoreboard.json").write_text(json.dumps(board, indent=1, sort_keys=True) + "\n")
    (METRICS / "scoreboard.md").write_text(render_md(board))
    return board
