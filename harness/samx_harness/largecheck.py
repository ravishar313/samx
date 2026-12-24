"""`verify large-check [SUB...]`: the large tier's conformance checks run natively, without Docker
(for Windows, where there is no samtools to time against).

Every benchmark in tests/bench/ with `check = "stdout"` runs samx once with the arguments `verify
perf` gates on, and the md5 of its stdout (after the same filter) must equal samtools' md5 cached
in metrics/perf-baseline.json. The arguments keep the reference container's paths (`/large/...`,
`/data/small/...`, `/out/...`): on Windows those are relative to the current drive's root, so the
inputs sit in `C:\\large` (scripts/fetch-large.sh's files) and `C:\\data\\small` (a junction to
tests/data/small, made here), outputs go to `C:\\out`, and the paths samx prints match Linux's.
Results go to metrics/results/<platform>-large.json.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shlex
import subprocess
import time
import tomllib
from datetime import datetime
from pathlib import Path

from . import perf
from .paths import DATA, METRICS, ROOT, platform_name, provenance, scratch

# Python versions of perf.STDOUT_FILTER (lines dropped before hashing).
DROP = {
    "stats": re.compile(rb"^# The command line was:"),
    "ampliconstats": re.compile(rb"^SS.Command line:"),
}


# On Windows the absolute paths samx prints carry the drive (`dict`'s `UR:file://C:\large\x.fa`);
# compared as the Linux path, as the suites' normalize.win_paths does.
_WIN_UR = re.compile(rb"UR:file://[A-Za-z]:([^\t\r\n]*)")


def _win_ur(line: bytes) -> bytes:
    return _WIN_UR.sub(lambda m: b"UR:file://" + m.group(1).replace(b"\\", b"/"), line)


REWRITE = {"dict": _win_ur} if os.name == "nt" else {}


def _prepare() -> str | None:
    """Make /data/small, /out and /tmp exist; None when ready, else what is missing."""
    if not Path("/large").is_dir():
        return "no /large (copy scripts/fetch-large.sh's directory there)"
    small = Path("/data/small")
    if not small.exists():
        Path("/data").mkdir(exist_ok=True)
        if os.name == "nt":
            subprocess.run(["cmd", "/c", "mklink", "/J", str(small.resolve()), str(DATA / "small")],
                           check=True, capture_output=True)
        else:
            small.symlink_to(DATA / "small")
    for d in ("/out", "/tmp"):
        Path(d).mkdir(exist_ok=True)
    return None


def _md5(argv: list[str], drop: re.Pattern | None, cwd: Path, rewrite=None) -> tuple[str | None, float]:
    h = hashlib.md5()
    t = time.monotonic()
    with subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                          stdin=subprocess.DEVNULL, cwd=cwd) as p:
        assert p.stdout is not None
        if drop is None and rewrite is None:
            while chunk := p.stdout.read(1 << 20):
                h.update(chunk)
        else:
            for line in p.stdout:
                if drop is None or not drop.match(line):
                    h.update(rewrite(line) if rewrite else line)
        rc = p.wait()
    return (h.hexdigest() if rc == 0 else None), time.monotonic() - t


def run(bin_: Path, subs: list[str], match: str | None) -> int:
    problem = _prepare()
    if problem:
        print(f"large-check: {problem}")
        return 2
    baseline = json.loads((METRICS / "perf-baseline.json").read_text())
    pat = re.compile(match) if match else None
    files = sorted((ROOT / "tests" / "bench").glob("*.toml"))
    if subs:
        files = [f for f in files if f.stem in subs]
    results: dict[str, dict] = {}
    failed: list[str] = []
    no_baseline: list[str] = []
    cwd = Path(scratch())
    for f in files:
        sub = f.stem
        cmd = sub.replace("_", "-")
        for b in tomllib.loads(f.read_text()).get("bench", []):
            if b.get("check") != "stdout" or (pat and not pat.search(b["id"])):
                continue
            key = f"{sub}/{b['id']}"
            args, sx_args = perf.bench_args(sub, b)
            cached = baseline.get(key) or {}
            st_cmd = " ".join(shlex.quote(x) for x in ["samtools", cmd, *args])
            if not cached.get("md5") or cached.get("cmd") != st_cmd:
                no_baseline.append(key)
                continue
            md5, secs = _md5([str(bin_), cmd, *sx_args], DROP.get(sub), cwd, REWRITE.get(sub))
            ok = md5 == cached["md5"]
            results[key] = {"ok": ok, "samx_s": round(secs, 2)}
            if not ok:
                failed.append(key + ("" if md5 else " (exit status)"))
            print(f"{'ok  ' if ok else 'FAIL'} {key} {secs:.1f}s", flush=True)
    total = len(results)
    print(f"large-check: {total - len(failed)}/{total} match samtools"
          + (f"; {len(no_baseline)} without a samtools md5: {', '.join(no_baseline)}" if no_baseline else ""))
    for k in failed:
        print(f"  FAIL {k}")
    out = METRICS / "results" / f"{platform_name()}-large.json"
    prov = provenance(bin_)
    now = datetime.now().isoformat(timespec="minutes")
    stamped = {k: {**v, "at": now, **prov} for k, v in results.items()}
    out.write_text(json.dumps({"at": now, **prov,
                               "pass": total - len(failed), "total": total, "benches": stamped},
                              indent=1, sort_keys=True) + "\n")
    return 0 if not failed and not no_baseline and total else 1


# --- `verify win-extra`: what the suites and benches don't reach on Windows ------------------------
# Each check runs samx commands natively; `{t}` is its own directory under /out (on Windows a path
# over 260 characters with spaces and non-ASCII letters when `long` is set). Its stdouts and files
# are hashed and must equal what samtools gives for the same commands on Linux, cached in
# metrics/win-extra-expected.json by `verify win-extra --expect` (on helium, in the reference image).
EXTRA = [
    {   # Binary BAM through OS pipes between samx processes.
        "id": "pipe-view-sort-view",
        "pipe": [["view", "-u", "-@", "0", "/large/chr20_2M.bam"],
                 ["sort", "-l", "1", "-@", "0", "-o", "-", "-"],
                 ["view", "-@", "0", "-"]],
    },
    {   # CRAM in, BAM through a pipe, stats out.
        "id": "pipe-cram-bam-flagstat",
        "pipe": [["view", "-b", "-@", "0", "-T", "/large/GRCh38_full_analysis_set_plus_decoy_hla.fa",
                  "/large/chr20_2M.cram"],
                 ["flagstat", "-@", "0", "-"]],
    },
    {   # A BAM over 4 GB written, indexed and queried near its end (virtual offsets past 2^32).
        "id": "big-bam-write",
        "steps": [["view", "-1", "-@", "0", "--no-PG", "-o", "{t}/big.bam",
                   "/large/HG002.GRCh38.300x_chr20.bam"],
                  ["index", "-@", "0", "{t}/big.bam"]],
        # Decoded content: samx's BGZF block layout differs from htslib's (records split across
        # blocks), on every platform, so the file and index bytes are not compared.
        "stdout": [["idxstats", "{t}/big.bam"],
                   ["view", "-@", "0", "{t}/big.bam", "chr20:64000000-64050000"],
                   ["view", "-@", "0", "-c", "{t}/big.bam"]],
    },
    {   # Long paths (no LongPathsEnabled needed), spaces and non-ASCII: outputs, temp files, indexes.
        "id": "long-path",
        "long": True,
        "steps": [["@copy", "/large/chr20_2M.bam", "{t}/in.bam"],
                  ["@copy", "/large/chr20.fa", "{t}/ref.fa"],
                  ["sort", "-n", "-l", "1", "-@", "0", "-m", "20M", "-T", "{t}/tmp", "--no-PG",
                   "-o", "{t}/byname.bam", "{t}/in.bam"],
                  ["index", "-@", "0", "{t}/in.bam"],
                  ["faidx", "{t}/ref.fa"]],
        "stdout": [["view", "-@", "0", "{t}/in.bam", "chr20:30500000-30510000"],
                   ["faidx", "{t}/ref.fa", "chr20:30500000-30500500"],
                   ["view", "-@", "0", "-c", "{t}/byname.bam"]],
        "files": ["byname.bam", "in.bam.bai", "ref.fa.fai"],
    },
]
# End to end (HANDOFF "Verification" 6): a typical duplicate-marking pipeline with samx in place of
# samtools, intermediate BAMs included (byte-identical since samx follows htslib's BGZF layout).
EXTRA += [
    {   # Streamed, as the samtools markdup docs suggest: collate | fixmate -m | sort | markdup.
        "id": "e2e-markdup-pipe",
        "pipe": [["collate", "-O", "-u", "-@", "0", "--no-PG", "/large/chr20_2M.bam"],
                 ["fixmate", "-m", "-u", "-@", "0", "--no-PG", "-", "-"],
                 ["sort", "-u", "-@", "0", "--no-PG", "-"],
                 ["markdup", "-@", "0", "--no-PG", "-", "-"]],
    },
    {   # Through files: fixmate, sort, markdup, index, then the usual summaries.
        "id": "e2e-markdup-files",
        "steps": [["@copy", "/large/chr20.fa", "{t}/ref.fa"],  # mpileup builds ref.fa.fai
                  ["fixmate", "-m", "-@", "0", "--no-PG", "/large/chr20_2M.byname.bam", "{t}/fm.bam"],
                  ["sort", "-@", "0", "-m", "100M", "-T", "{t}/srt", "--no-PG", "-o", "{t}/sorted.bam",
                   "{t}/fm.bam"],
                  ["markdup", "-@", "0", "--no-PG", "{t}/sorted.bam", "{t}/md.bam"],
                  ["index", "-@", "0", "{t}/md.bam"]],
        "stdout": [["flagstat", "-@", "0", "{t}/md.bam"],
                   ["idxstats", "{t}/md.bam"],
                   ["depth", "-@", "0", "-a", "-r", "chr20:30000000-30100000", "{t}/md.bam"],
                   ["coverage", "{t}/md.bam"],
                   ["view", "-@", "0", "-c", "-F", "1024", "{t}/md.bam"],
                   ["mpileup", "-f", "{t}/ref.fa", "-r", "chr20:30500000-30501000", "{t}/md.bam"]],
        "files": ["fm.bam", "sorted.bam", "md.bam", "md.bam.bai"],
    },
]
LONG_TOP = "/out/a dir with spaces ü 出力"
LONG = LONG_TOP + "/" + "/".join(["d" * 60] * 5)


def _os_path(p: str) -> str:
    """`p` for the harness' own file operations. Python on Windows is not long-path aware without
    LongPathsEnabled, so there it uses the verbatim `\\\\?\\` form; samx gets the plain path, which
    is what the check tests."""
    if os.name != "nt":
        return p
    return "\\\\?\\" + os.path.abspath(p)


def _sub(argv: list[str], t: str) -> list[str]:
    return [a.replace("{t}", t) for a in argv]


def _file_md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def _extra_native(bin_: Path, c: dict) -> dict:
    """Run one check with samx; {"stdout": [md5...], "files": {name: md5}} or {"error": ...}."""
    import shutil

    t = LONG if c.get("long") and os.name == "nt" else f"/out/{c['id']}"
    shutil.rmtree(_os_path(t), ignore_errors=True)
    Path(_os_path(t)).mkdir(parents=True)
    cwd = Path(scratch())
    got: dict = {"stdout": [], "files": {}}
    try:
        if "pipe" in c:
            procs: list[subprocess.Popen] = []
            prev = subprocess.DEVNULL
            for argv in c["pipe"]:
                p = subprocess.Popen([str(bin_), *argv], stdin=prev, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, cwd=cwd)
                if procs:
                    procs[-1].stdout.close()  # only the next process holds the read end
                procs.append(p)
                prev = p.stdout
            h = hashlib.md5()
            while chunk := procs[-1].stdout.read(1 << 20):
                h.update(chunk)
            if any(p.wait() != 0 for p in procs):
                return {"error": "a piped samx failed"}
            got["stdout"].append(h.hexdigest())
        for argv in c.get("steps", []):
            argv = _sub(argv, t)
            if argv[0] == "@copy":
                shutil.copyfile(_os_path(argv[1]), _os_path(argv[2]))
                continue
            r = subprocess.run([str(bin_), *argv], cwd=cwd, stdout=subprocess.DEVNULL,
                               stderr=subprocess.PIPE)
            if r.returncode:
                return {"error": f"{' '.join(argv[:2])}: exit {r.returncode}: "
                                 + r.stderr.decode(errors="replace").strip()[:300]}
        for argv in c.get("stdout", []):
            md5, _ = _md5([str(bin_), *_sub(argv, t)], None, cwd)
            if md5 is None:
                return {"error": f"{argv[0]}: non-zero exit"}
            got["stdout"].append(md5)
        for name in c.get("files", []):
            got["files"][name] = _file_md5(Path(_os_path(f"{t}/{name}")))
    finally:
        shutil.rmtree(_os_path(t), ignore_errors=True)
        if c.get("long") and os.name == "nt":
            shutil.rmtree(_os_path(LONG_TOP), ignore_errors=True)
    return got


def _extra_container(c: dict, bin_: Path | None = None) -> dict:
    """The check's commands in the reference image (helium): samtools, or the samx binary `bin_`
    (mounted at /samx/samx) for the Linux run."""
    t = "/out/x"
    q = shlex.quote
    tool = "/samx/samx" if bin_ else "samtools"
    lines = ["set -eo pipefail", f"mkdir -p {t}"]
    if "pipe" in c:
        lines.append(" | ".join(" ".join(q(a) for a in [tool, *argv]) for argv in c["pipe"])
                     + " | md5sum | sed 's/^/S /'")
    for argv in c.get("steps", []):
        argv = _sub(argv, t)
        if argv[0] == "@copy":
            lines.append(f"cp {q(argv[1])} {q(argv[2])}")
        else:
            lines.append(" ".join(q(a) for a in [tool, *argv]) + " > /dev/null")
    for argv in c.get("stdout", []):
        lines.append(" ".join(q(a) for a in [tool, *_sub(argv, t)]) + " | md5sum | sed 's/^/S /'")
    for name in c.get("files", []):
        lines.append(f"md5sum {q(t + '/' + name)} | sed 's|^|F {name} |'")
    import tempfile

    with tempfile.TemporaryDirectory(prefix="winx-", dir=scratch()) as tmp:
        mount = []
        if bin_:
            # A private copy: a concurrent cargo build must not replace the binary mid-run.
            frozen = Path(tmp) / "samx-under-test"
            import shutil

            shutil.copy2(bin_, frozen)
            mount = ["-v", f"{frozen}:/samx/samx:ro"]
        out = Path(tmp) / "out"
        out.mkdir()
        r = subprocess.run(["docker", "run", "--rm", "--network=none", "-v", f"{perf.LARGE}:/large:ro",
                            "-v", f"{out}:/out", *mount, perf.REFERENCE_IMAGE, "bash", "-c",
                            "\n".join(lines)],
                           capture_output=True, text=True)
    if r.returncode:
        return {"error": r.stderr.strip()[:300]}
    got: dict = {"stdout": [], "files": {}}
    for line in r.stdout.splitlines():
        f = line.split()
        if f[0] == "S":
            got["stdout"].append(f[1])
        elif f[0] == "F":
            got["files"][f[1]] = f[2]
    return got


def extra(bin_: Path, expect: bool, only: str | None) -> int:
    exp_path = METRICS / "win-extra-expected.json"
    checks = [c for c in EXTRA if not only or re.search(only, c["id"])]
    if expect:
        d = json.loads(exp_path.read_text()) if exp_path.exists() else {}
        for c in checks:
            t = time.monotonic()
            d[c["id"]] = _extra_container(c)
            print(f"{c['id']}: {d[c['id']]} ({time.monotonic() - t:.0f}s)", flush=True)
        exp_path.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")
        return 0 if all("error" not in d[c["id"]] for c in checks) else 1
    native = os.name == "nt"
    if native:
        problem = _prepare()
        if problem:
            print(f"win-extra: {problem}")
            return 2
    want = json.loads(exp_path.read_text())
    results = {}
    for c in checks:
        t = time.monotonic()
        got = _extra_native(bin_, c) if native else _extra_container(c, bin_)
        ok = "error" not in got and got == want.get(c["id"])
        results[c["id"]] = {"ok": ok, "samx_s": round(time.monotonic() - t, 1)}
        print(f"{'ok  ' if ok else 'FAIL'} {c['id']} {time.monotonic() - t:.0f}s"
              + ("" if ok else f"\n  got  {got}\n  want {want.get(c['id'])}"), flush=True)
    n = sum(r["ok"] for r in results.values())
    print(f"win-extra: {n}/{len(results)} match samtools")
    # A --match run updates its checks in the record and keeps the others.
    out = METRICS / "results" / f"{platform_name()}-extra.json"
    prov = provenance(bin_)
    now = datetime.now().isoformat(timespec="minutes")
    stamped = {k: {**v, "at": now, **prov} for k, v in results.items()}
    prev_doc = json.loads(out.read_text()) if only and out.exists() else {}
    old = prev_doc.get("checks", {})
    merged = {k: v for k, v in {**old, **stamped}.items() if k in {c["id"] for c in EXTRA}}
    same_bin = not only or (prov.get("bin_sha256") and prev_doc.get("bin_sha256") == prov.get("bin_sha256"))
    top_prov = prov if same_bin else {}
    out.write_text(json.dumps({"at": now, **top_prov,
                               "pass": sum(r["ok"] for r in merged.values()), "total": len(merged),
                               "checks": merged}, indent=1, sort_keys=True) + "\n")
    return 0 if n == len(results) else 1
