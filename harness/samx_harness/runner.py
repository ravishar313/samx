"""Run cases against the samx binary and compare with expected outputs."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from . import cases as casemod
from . import normalize
from .paths import DATA, EXPECTED, ROOT, scratch

STDERR_KNOWN_FILE = ROOT / "tests" / "stderr_known.txt"
# Windows: samx gets native paths; what it prints of them is compared with `/` (normalize.win_paths).
WINDOWS = os.sep == "\\"
SMALL = (DATA / "small").as_posix()
TEXT_KINDS = ("text", "paths", "sam", "stats", "samstats")


def stderr_known() -> set[str]:
    """`suite/case` ids whose stderr may differ from samtools (KNOWN_DIFFERENCES #6)."""
    if not STDERR_KNOWN_FILE.exists():
        return set()
    lines = (l.strip() for l in STDERR_KNOWN_FILE.read_text().splitlines())
    return {l for l in lines if l and not l.startswith("#")}

# Parallel cases per suite (SAMX_JOBS overrides).
JOBS = int(os.environ.get("SAMX_JOBS", "0")) or min(16, os.cpu_count() or 1)


@dataclass
class CaseResult:
    id: str
    ok: bool
    detail: str = ""
    cross_read: str = "not-run"  # pass | fail | not-run
    stderr: str = ""  # first stderr difference from samtools ("" = same)
    stderr_known: bool = False  # listed in tests/stderr_known.txt (KNOWN_DIFFERENCES #6): not gated
    raw: str = "not-run"  # raw-bytes check of BGZF outputs (_raw_check): pass | fail | not-run


@dataclass
class SuiteResult:
    subcommand: str
    results: list[CaseResult] = field(default_factory=list)
    flags_total: list[str] = field(default_factory=list)
    flags_covered: list[str] = field(default_factory=list)

    @property
    def passed(self) -> int:
        return sum(r.ok for r in self.results)


def _decode_with_samx(bin_: Path, path: Path) -> bytes | None:
    r = subprocess.run([str(bin_), "view", "-h", "--no-PG", str(path)], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def _gunzip(data: bytes) -> bytes | None:
    import gzip

    try:
        return gzip.decompress(data)
    except (OSError, EOFError):
        return None


BGZF_EOF = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"


def _is_index(data: bytes) -> str | None:
    if data[:4] == b"BAI\x01":
        return "bai"
    if _is_bgzf(data):
        dec = _gunzip(data)
        if dec is not None and dec[:4] == b"CSI\x01":
            return "csi"
    return None


def _bgzf_block_ends(bgzf: bytes) -> dict[int, int]:
    """Map end-of-block virtual offset `(caddr << 16) | ulen` to `(next_caddr << 16)`."""
    ends: dict[int, int] = {}
    pos = 0
    while pos + 18 <= len(bgzf) and _is_bgzf(bgzf[pos:pos + 18]):
        bsize = int.from_bytes(bgzf[pos + 16:pos + 18], "little") + 1
        if pos + bsize > len(bgzf) or bsize < 26:
            break
        ulen = int.from_bytes(bgzf[pos + bsize - 4:pos + bsize], "little")
        ends[(pos << 16) | ulen] = (pos + bsize) << 16
        pos += bsize
    return ends


def _normalize_idx_voffs(raw: bytes, is_csi: bool, ends: dict[int, int]) -> bytes | None:
    """Normalize unamended end-of-block chunk virtual offsets in a BAI/CSI index."""
    import struct
    if not ends:
        return None
    buf = bytearray(raw)
    try:
        pos = 4
        if is_csi:
            pos += 8  # min_shift, depth
            l_aux = struct.unpack_from("<i", buf, pos)[0]
            pos += 4 + l_aux
        n_ref = struct.unpack_from("<i", buf, pos)[0]
        pos += 4
        for _ in range(n_ref):
            n_bin = struct.unpack_from("<i", buf, pos)[0]
            pos += 4
            for _ in range(n_bin):
                pos += 4  # bin
                if is_csi:
                    loff = struct.unpack_from("<Q", buf, pos)[0]
                    if loff in ends:
                        struct.pack_into("<Q", buf, pos, ends[loff])
                    pos += 8  # loffset
                n_chunk = struct.unpack_from("<i", buf, pos)[0]
                pos += 4
                for _ in range(n_chunk):
                    beg, end = struct.unpack_from("<QQ", buf, pos)
                    if beg in ends:
                        struct.pack_into("<Q", buf, pos, ends[beg])
                    if end in ends:
                        struct.pack_into("<Q", buf, pos + 8, ends[end])
                    pos += 16
            if not is_csi:
                n_intv = struct.unpack_from("<i", buf, pos)[0]
                pos += 4
                for _ in range(n_intv):
                    ioff = struct.unpack_from("<Q", buf, pos)[0]
                    if ioff in ends:
                        struct.pack_into("<Q", buf, pos, ends[ioff])
                    pos += 8
    except struct.error:
        return None
    return bytes(buf)


def _check_inline_index(
    bin_: Path,
    out_dir: Path,
    idx_name: str,
    expected: bytes,
    actual: bytes,
    cross_read: bool = False,
) -> bool:
    """When libdeflate 1.27+ compresses a tiny output BAM/SAM.gz differently from 1.14, its
    on-the-fly BAI/CSI carries shifted BGZF virtual offsets. Verify it matches re-indexing the
    actual paired output file (using reference `samtools index` when `cross_read=True`, or
    `samx index` otherwise)."""
    from . import reference

    ek, ak = _is_index(expected), _is_index(actual)
    if ek is None or ek != ak:
        return False
    if ek == "csi" and expected.endswith(BGZF_EOF) != actual.endswith(BGZF_EOF):
        return False
    # Find the paired BAM/SAM.gz file in out_dir.
    candidates: list[Path] = []
    for suf in (".csi", ".bai", ".idx"):
        if idx_name.endswith(suf):
            stem = idx_name[: -len(suf)]
            for ext in ("", ".bam", ".sam.gz"):
                p = out_dir / f"{stem}{ext}"
                if p.is_file() and p.name != idx_name:
                    candidates.append(p)
    if not candidates:
        candidates = sorted(
            p for p in out_dir.iterdir()
            if p.is_file() and p.name != idx_name and (p.name.endswith(".bam") or p.name.endswith(".sam.gz"))
        )
    if not candidates:
        return False
    for target in candidates:
        if not _is_bgzf(target.read_bytes()):
            continue
        if cross_read:
            re_bytes = reference.samtools_index_bytes(target, ek)
            if re_bytes is None:
                continue
        else:
            with tempfile.TemporaryDirectory(dir=out_dir) as td:
                reidx = Path(td) / f"re.{ek}"
                flag = "-b" if ek == "bai" else "-c"
                r = subprocess.run([str(bin_), "index", flag, str(target), str(reidx)], capture_output=True)
                if r.returncode != 0 or not reidx.exists():
                    continue
                re_bytes = reidx.read_bytes()
        re_dec = re_bytes if ek == "bai" else _gunzip(re_bytes)
        act_dec = actual if ek == "bai" else _gunzip(actual)
        if re_dec is not None and re_dec == act_dec:
            return True
        # Unthreaded SAM.gz --write-index omits end-of-block offset amending (matching htslib).
        if target.name.endswith(".sam.gz") and re_dec is not None and act_dec is not None:
            ends = _bgzf_block_ends(target.read_bytes())
            norm_act = _normalize_idx_voffs(act_dec, ek == "csi", ends)
            norm_re = _normalize_idx_voffs(re_dec, ek == "csi", ends)
            if norm_act is not None and norm_act == norm_re:
                return True
    return False


def _cram_after_header_container(data: bytes) -> bytes | None:
    """Return all bytes strictly after CRAM container 0 (the SAM header container)."""
    if len(data) < 30 or data[:4] != b"CRAM":
        return None
    major = data[4]
    if major < 3:
        return None
    pos = 26  # CRAM file definition
    body_len = int.from_bytes(data[pos:pos + 4], "little", signed=True)
    if body_len < 0:
        return None
    pos += 4

    def itf8() -> int | None:
        nonlocal pos
        if pos >= len(data):
            return None
        b = data[pos]
        if b < 0x80:
            pos += 1
            return b
        if b < 0xC0:
            n = 2
        elif b < 0xE0:
            n = 3
        elif b < 0xF0:
            n = 4
        else:
            n = 5
        if pos + n > len(data):
            return None
        v = b & ((1 << (8 - n)) - 1) if n < 5 else (b & 0x0F)
        for i in range(1, n):
            v = (v << (8 if i < 4 else 4)) | data[pos + i]
        pos += n
        return v

    def ltf8() -> int | None:
        nonlocal pos
        if pos >= len(data):
            return None
        b = data[pos]
        n = 1
        mask = 0x80
        while mask and (b & mask):
            n += 1
            mask >>= 1
        if pos + n > len(data):
            return None
        pos += n
        return 0

    for fn in (itf8, itf8, itf8, itf8, ltf8, ltf8, itf8):
        if fn() is None:
            return None
    n_land = itf8()
    if n_land is None:
        return None
    for _ in range(n_land):
        if itf8() is None:
            return None
    pos += 4  # container header CRC32 (CRAM >= 3.0)
    end = pos + body_len
    return data[end:] if end <= len(data) else None


def _compare_cram(
    bin_: Path,
    out_dir: Path,
    exp_file: Path,
    actual_path: Path,
    cross_read: bool = False,
) -> bool:
    """When libdeflate 1.27+ compresses a CRAM header block differently from 1.14, compare
    both files decoded to SAM (using reference `samtools view -h --no-PG` when `cross_read=True`,
    or `samx view -h --no-PG` otherwise), or — when a test fixture intentionally lacks a
    reference — verify the decoded headers match and all bytes after container 0 are identical."""
    if cross_read:
        from . import reference

        re_out = reference.samtools_decode_cram(exp_file, out_dir)
        ra_out = reference.samtools_decode_cram(actual_path, out_dir)
        if re_out is not None or ra_out is not None:
            if re_out is None or ra_out is None:
                return False
            return _compare("sam", re_out, ra_out) is None
        he_out = reference.samtools_header_cram(exp_file, out_dir)
        ha_out = reference.samtools_header_cram(actual_path, out_dir)
        if he_out is None or ha_out is None or he_out != ha_out:
            return False
        te = _cram_after_header_container(exp_file.read_bytes())
        ta = _cram_after_header_container(actual_path.read_bytes())
        return te is not None and ta is not None and te == ta
    re = subprocess.run([str(bin_), "view", "-h", "--no-PG", str(exp_file)], cwd=out_dir, capture_output=True)
    ra = subprocess.run([str(bin_), "view", "-h", "--no-PG", str(actual_path)], cwd=out_dir, capture_output=True)
    if re.returncode == 0 or ra.returncode == 0:
        if re.returncode != 0 or ra.returncode != 0:
            return False
        return _compare("sam", re.stdout, ra.stdout) is None
    he = subprocess.run([str(bin_), "view", "-H", "--no-PG", str(exp_file)], cwd=out_dir, capture_output=True)
    ha = subprocess.run([str(bin_), "view", "-H", "--no-PG", str(actual_path)], cwd=out_dir, capture_output=True)
    if he.returncode != 0 or ha.returncode != 0 or he.stdout != ha.stdout:
        return False
    te = _cram_after_header_container(exp_file.read_bytes())
    ta = _cram_after_header_container(actual_path.read_bytes())
    return te is not None and ta is not None and te == ta


def _compare(kind: str, expected: bytes, actual: bytes) -> str | None:
    if kind == "gz" or (kind == "text" and _is_bgzf(expected) and _is_bgzf(actual)):
        if _is_bgzf(expected) and _is_bgzf(actual):
            if expected.endswith(BGZF_EOF) != actual.endswith(BGZF_EOF):
                return "BGZF EOF marker mismatch"
        # Deflate streams legitimately differ between compressors: compare what they decode to.
        e, a = _gunzip(expected), _gunzip(actual)
        if e is None or a is None:
            return "not decodable as gzip" + (" (expected)" if e is None else " (actual)")
        expected, actual, kind = e, a, "text"
    if kind == "paths":
        # Standard output arrives with the local data directory already turned into /data/small
        # (`run_suite`); output files do not.
        a = normalize.paths(actual, SMALL.encode())
        e, a = normalize.paths(expected, b"/data/small"), normalize.paths(a, b"/data/small")
        return None if e == a else normalize.first_diff(e, a)
    norm = {"sam": normalize.sam, "bam": normalize.sam, "stats": normalize.stats,
            "samstats": normalize.samstats}.get(kind, normalize.text)
    e, a = norm(expected), norm(actual)
    if e == a:
        return None
    return normalize.first_diff(e, a)


def _is_bgzf(data: bytes) -> bool:
    return data[:4] == b"\x1f\x8b\x08\x04" and data[12:14] == b"BC"


def _raw_check(kind: str, exp_dir: Path, name: str, raw: bytes, decoded_equal: bool) -> bool | None:
    """Raw-bytes check of a BGZF output (BAM, SAM.gz, FASTQ.gz...).

    Gated behind SAMX_CHECK_RAW_BGZF=1 because samx uses libdeflate 1.27+, which writes smaller
    tiny blocks and level-9 streams than Debian bookworm's libdeflate 1.14 while preserving
    100% decompressed parity (and raw-identical bytes on large BAMs at levels 0/1/6)."""
    if os.environ.get("SAMX_CHECK_RAW_BGZF") != "1":
        return None
    if not decoded_equal or not _is_bgzf(raw):
        return None
    if kind == "gz":
        exp = (exp_dir / name).read_bytes()
        return exp == raw if _is_bgzf(exp) else None
    md5 = exp_dir / f"{name}.rawmd5"
    if kind != "bam" or not md5.exists():
        return None
    import hashlib

    return hashlib.md5(raw).hexdigest() == md5.read_text().strip()


def run_suite(name: str, bin_: Path, only: set[str] | None = None,
              cross_read: bool = False) -> SuiteResult:
    from . import reference

    suite = casemod.load(name)
    xread_suite = name.endswith("_xread")
    subcommand = suite.subcommand
    res = SuiteResult(name, flags_total=list(suite.in_scope_flags))
    covered: set[str] = set()
    exp_root = EXPECTED / name
    selected = [c for c in suite.cases if not only or c.id in only]
    known = stderr_known()
    with tempfile.TemporaryDirectory(prefix="run-", dir=scratch()) as tmp:
        def one(c: casemod.Case) -> CaseResult:
            exp = exp_root / c.id
            if not (exp / "exit").exists():
                return CaseResult(c.id, False, "no expected output (run `verify gen`)")
            out_dir = Path(tmp) / c.id / "files"
            out_dir.mkdir(parents=True)
            for src, dst in c.copy:
                shutil.copyfile(casemod.data_file(src), out_dir / dst)
            argv = [str(bin_), subcommand, *c.render(str(DATA / "small"), str(out_dir), sep=os.sep)]
            stdin = open(casemod.data_file(c.stdin), "rb") if c.stdin else subprocess.DEVNULL
            try:
                # The reference container has no COLUMNS or LINES (tview reads COLUMNS).
                env = {k: v for k, v in os.environ.items() if k not in ("COLUMNS", "LINES")}
                env.update(c.env)
                p = subprocess.run(argv, cwd=out_dir, stdin=stdin, capture_output=True,
                                   timeout=300, env=env)
            finally:
                if c.stdin:
                    stdin.close()
            roots = [str(DATA / "small"), str(out_dir)]
            if WINDOWS:
                if c.stdout not in ("bam", "gz"):
                    p.stdout = normalize.win_paths(p.stdout, roots)
                p.stderr = normalize.win_paths(p.stderr, roots)
            problems: list[str] = []
            if c.stdout not in ("bam", "gz"):
                # Input paths a command prints (e.g. `quickcheck -v`) as the reference saw them.
                p.stdout = p.stdout.replace(SMALL.encode(), b"/data/small")
            exp_exit = int((exp / "exit").read_text().strip())
            if (p.returncode == 0) != (exp_exit == 0) or (exp_exit != 0 and p.returncode != exp_exit):
                err = p.stderr.decode("utf-8", "replace").strip().splitlines()[:2]
                problems.append(f"exit {p.returncode} (expected {exp_exit}) {' | '.join(err)}")
            cross = "not-run"
            raw_state = "not-run"
            if (c.stdout_on_error and exp_exit != 0 and p.returncode == exp_exit
                    and c.stdout != "none"):
                # What a failing command printed before it failed (e.g. `quickcheck -v`, or the
                # records `head` printed before a truncated one).
                exp_file = exp / "stdout"
                diff = _compare(c.stdout, exp_file.read_bytes() if exp_file.exists() else b"",
                                p.stdout)
                if diff:
                    problems.append(f"stdout: {diff}")
            if exp_exit == 0 and p.returncode == 0:
                checks: list[tuple[str, str, bytes | None, Path | None]] = []
                if c.stdout != "none":
                    raw_path = Path(tmp) / c.id / "stdout"
                    raw_path.write_bytes(p.stdout)
                    checks.append(("stdout", c.stdout, p.stdout, raw_path))
                for f in c.files:
                    fp = out_dir / f.name
                    data = fp.read_bytes() if fp.exists() else None
                    if WINDOWS and data is not None and f.compare in TEXT_KINDS:
                        data = normalize.win_paths(data, roots)
                    checks.append((f.name, f.compare, data, fp))
                for name, kind, data, path in checks:
                    exp_file = exp / name
                    if not exp_file.exists():
                        if data is not None and (name != "stdout" or len(data) > 0):
                            problems.append(f"{name}: samtools wrote nothing but samx did")
                        continue
                    if data is None:
                        problems.append(f"{name}: not written")
                        continue
                    if kind == "none":
                        continue
                    raw = data
                    if kind == "bam":
                        decoded = _decode_with_samx(bin_, path)
                        if decoded is None:
                            problems.append(f"{name}: samx cannot decode its own output")
                            continue
                        data = decoded
                        if cross_read:
                            st = reference.samtools_decode(path)
                            ok = st is not None and _compare("sam", exp_file.read_bytes(), st) is None
                            cross = "pass" if ok and cross != "fail" else "fail"
                            if not ok:
                                problems.append(f"{name}: samtools reads samx output differently")
                    exp_data = exp_file.read_bytes()
                    diff = _compare(kind, exp_data, data)
                    if diff and kind == "text" and os.environ.get("SAMX_CHECK_RAW_BGZF") != "1":
                        stdout_raw = Path(tmp) / c.id / "stdout"
                        if exp_data[:4] == b"CRAM" and data[:4] == b"CRAM" and path is not None:
                            ok_cram = _compare_cram(bin_, out_dir, exp_file, path, cross_read=cross_read)
                            if cross_read:
                                cross = "pass" if ok_cram and cross != "fail" else "fail"
                            if ok_cram:
                                diff = None
                        elif _check_inline_index(bin_, out_dir, name, exp_data, data, cross_read=cross_read):
                            if cross_read and cross != "fail":
                                cross = "pass"
                            diff = None
                        elif stdout_raw.is_file() and _check_inline_index(
                            bin_,
                            stdout_raw.parent,
                            "stdout.csi" if _is_index(data) == "csi" else "stdout.bai",
                            exp_data,
                            data,
                            cross_read=cross_read,
                        ):
                            if cross_read and cross != "fail":
                                cross = "pass"
                            diff = None
                    if diff:
                        problems.append(f"{name}: {diff}")
                    same = not diff and (kind != "bam" or exp_data == data)
                    rc = _raw_check(kind, exp, name, raw, same)
                    if rc is not None:
                        if not rc:
                            problems.append(f"{name}: raw bytes differ from samtools' (BGZF block "
                                            "layout or compression)")
                        raw_state = "pass" if rc and raw_state != "fail" else "fail"
            ok = not problems
            exp_err = exp / "stderr"
            e_err = normalize.mask_pid(exp_err.read_bytes()) if exp_err.exists() else b""
            a_err = normalize.stderr(p.stderr, SMALL, out_dir.as_posix(), c.id)
            stderr_diff = "" if e_err == a_err else normalize.first_diff(e_err, a_err)
            if xread_suite:
                # Cross-read suites (samtools reads samx output and vice versa inside the case
                # itself): the case result is the cross-read result.
                cross = "pass" if ok else "fail"
            # stderr is gated (Ravi, 2026-12-11) except for the approved cases.
            is_known = f"{res.subcommand}/{c.id}" in known
            if stderr_diff and not is_known:
                problems.append(f"stderr: {stderr_diff}")
                ok = False
            return CaseResult(c.id, ok, "\n  ".join(problems), cross, stderr_diff, is_known,
                              raw_state)

        # Cases are independent (own output dir), so they run in parallel; results keep case order.
        with ThreadPoolExecutor(max_workers=JOBS) as pool:
            for c, r in zip(selected, pool.map(one, selected)):
                if r.ok:
                    covered.update(c.flags)
                res.results.append(r)
    res.flags_covered = sorted(f for f in covered if f in set(suite.in_scope_flags))
    return res
