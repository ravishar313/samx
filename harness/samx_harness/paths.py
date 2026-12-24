from __future__ import annotations

import hashlib
import os
import platform
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "data"
CASES = ROOT / "tests" / "cases"
EXPECTED = ROOT / "tests" / "expected"
METRICS = ROOT / "metrics"
REFERENCE = ROOT / "reference"
REFERENCE_IMAGE = "samx-reference:1.25"


def platform_name() -> str:
    s = platform.system().lower()
    return {"darwin": "macos", "windows": "windows", "linux": "linux"}.get(s, s)


def default_bin(prefer: str = "") -> Path:
    """The samx binary to test. SAMX_BIN wins. Perf uses release. Otherwise the newest-built of
    debug/release (a stale debug build must not shadow a fresh release build); prints the choice."""
    env = os.environ.get("SAMX_BIN")
    if env:
        return Path(env)
    exe = "samx.exe" if os.name == "nt" else "samx"
    target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
    order = ("release",) if prefer == "release" else ("debug", "release")
    found = [target / p / exe for p in order if (target / p / exe).exists()]
    if not found:
        return target / "debug" / exe
    best = max(found, key=lambda p: p.stat().st_mtime)
    if len(found) > 1:
        other = [p for p in found if p != best][0]
        print(f"note: using {best.parent.name} build (newer than {other.parent.name}); set SAMX_BIN to override")
    return best


# Scratch space inside the repo (gitignored): Docker on macOS (Colima) only mounts $HOME.
SCRATCH = ROOT / ".tmp"


def scratch() -> str:
    SCRATCH.mkdir(exist_ok=True)
    return str(SCRATCH)


def provenance(bin_: Path | None = None) -> dict[str, object]:
    """Best-effort git SHA/dirty state, binary SHA-256, and `samx --version` for metrics provenance."""
    info: dict[str, object] = {}
    try:
        r = subprocess.run(
            ["git", "rev-parse", "--short=12", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=5,
        )
        if r.returncode == 0 and r.stdout.strip():
            info["git_sha"] = r.stdout.strip()
        st = subprocess.run(
            ["git", "status", "--porcelain", "--", ".", ":!metrics/"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=5,
        )
        if st.returncode == 0:
            info["git_dirty"] = bool(st.stdout.strip())
    except (OSError, subprocess.SubprocessError):
        pass
    if bin_ is not None and bin_.exists():
        try:
            h = hashlib.sha256()
            with open(bin_, "rb") as f:
                while chunk := f.read(1 << 20):
                    h.update(chunk)
            info["bin_sha256"] = h.hexdigest()
        except OSError:
            pass
        try:
            r = subprocess.run(
                [str(bin_), "--version"],
                capture_output=True,
                text=True,
                timeout=5,
            )
            if r.returncode == 0 and r.stdout.strip():
                info["samx_version"] = r.stdout.splitlines()[0].strip()
        except (OSError, subprocess.SubprocessError):
            pass
    return info


_WIN_RESERVED = {"con", "prn", "aux", "nul", "conin$", "conout$"} | {
    f"{d}{i}" for d in ("com", "lpt") for i in "123456789\u00b9\u00b2\u00b3"
}


def portability_problems() -> list[str]:
    """Paths under tests/ that break a checkout on Windows or macOS: reserved device names
    (`aux.sam` too: the extension doesn't help), characters Windows forbids, a trailing dot or
    space, and names that differ only by letter case."""
    problems = []
    seen: dict[str, str] = {}
    for p in sorted((ROOT / "tests").rglob("*")):
        rel = p.relative_to(ROOT).as_posix()
        name = p.name
        if name.split(".")[0].lower() in _WIN_RESERVED:
            problems.append(f"{rel}: reserved device name on Windows")
        if any(c in name for c in '<>:"|?*\\') or name.endswith((".", " ")):
            problems.append(f"{rel}: not a valid Windows file name")
        key = rel.lower()
        if key in seen and seen[key] != rel:
            problems.append(f"{rel}: differs from {seen[key]} only by case")
        seen.setdefault(key, rel)
    return problems
