"""Generate expected outputs with the pinned samtools reference image (Docker).

Expected outputs are produced only here, never edited by hand. Layout:
    tests/expected/<sub>/<case-id>/stdout        raw stdout (or decoded SAM if stdout kind is bam)
    tests/expected/<sub>/<case-id>/<file>        raw output file (decoded SAM for bam files)
    tests/expected/<sub>/<case-id>/<file>.rawmd5 md5 of samtools' raw bytes, for bam files and
                                                  stdout (raw-bytes check, runner._raw_check)
    tests/expected/<sub>/<case-id>/exit          exit code
    tests/expected/<sub>/<case-id>/stderr        stderr, when samtools wrote any
    tests/expected/<sub>/MANIFEST.json            reference identity + sha256 of every file
"""

from __future__ import annotations

import hashlib
import json
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

from . import cases as casemod
from .paths import DATA, EXPECTED, REFERENCE_IMAGE, ROOT, scratch


def docker_available() -> bool:
    if shutil.which("docker") is None:
        return False
    r = subprocess.run(["docker", "image", "inspect", REFERENCE_IMAGE], capture_output=True)
    return r.returncode == 0


def image_identity() -> dict:
    out = subprocess.run(
        ["docker", "run", "--rm", REFERENCE_IMAGE, "samtools", "--version"],
        capture_output=True, check=True, text=True,
    ).stdout.splitlines()
    lock = json.loads((ROOT / "reference" / "lock.json").read_text())
    return {"samtools": out[0], "htslib": out[1], "lock": lock}


def _script(suite: casemod.Suite, only: set[str] | None) -> str:
    lines = ["set -u", "cd /work"]
    for c in suite.cases:
        if only and c.id not in only:
            continue
        d = f"/out/{c.id}"
        args = c.render("/data/small", f"{d}/files")
        env = [f"{k}={v}" for k, v in c.env.items()]
        cmd = " ".join(shlex.quote(a) for a in [*(["env", *env] if env else []),
                                                "samtools", suite.subcommand, *args])
        stdin = f" < {shlex.quote('/data/small/' + c.stdin)}" if c.stdin else " < /dev/null"
        lines.append(f"mkdir -p {d}/files")
        for src, dst in c.copy:
            lines.append(f"cp {shlex.quote('/data/small/' + src)} {shlex.quote(d + '/files/' + dst)}")
        lines.append(f"( cd {d}/files && {cmd}{stdin} > {d}/stdout 2> {d}/stderr ); echo $? > {d}/exit")
        if c.stdout == "bam":
            # The raw bytes' md5 first (raw-bytes check, runner._raw_check), then the decoded SAM.
            lines.append(f"md5sum < {d}/stdout | cut -c1-32 > {d}/stdout.rawmd5")
            lines.append(f"samtools view -h --no-PG {d}/stdout > {d}/stdout.sam 2>/dev/null && mv {d}/stdout.sam {d}/stdout")
        for f in c.files:
            p = f"{d}/files/{f.name}"
            if f.compare == "bam":
                lines.append(f"[ -f {p} ] && md5sum < {p} | cut -c1-32 > {p}.rawmd5")
                lines.append(f"[ -f {p} ] && samtools view -h --no-PG {p} > {p}.sam && mv {p}.sam {p}")
    return "\n".join(lines) + "\n"


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def generate(name: str, only: set[str] | None = None, check: bool = False) -> int:
    """Run samtools for every case and store outputs. With check=True, compare instead of writing."""
    suite = casemod.load(name)
    with tempfile.TemporaryDirectory(prefix="ref-", dir=scratch()) as tmp:
        tmp_p = Path(tmp)
        (tmp_p / "run.sh").write_text(_script(suite, only), newline="\n")
        subprocess.run(
            [
                "docker", "run", "--rm", "--network=none",
                "-v", f"{DATA}:/data:ro", "-v", f"{tmp_p}:/out",
                REFERENCE_IMAGE, "sh", "/out/run.sh",
            ],
            check=True,
        )
        dest_root = EXPECTED / name
        manifest_path = dest_root / "MANIFEST.json"
        manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {"files": {}}
        mismatches: list[str] = []
        for c in suite.cases:
            if only and c.id not in only:
                continue
            src = tmp_p / c.id
            produced = {"exit": src / "exit", "stderr": src / "stderr"}
            if c.stdout != "none":
                produced["stdout"] = src / "stdout"
            if c.stdout == "bam":
                produced["stdout.rawmd5"] = src / "stdout.rawmd5"
            for f in c.files:
                produced[f.name] = src / "files" / f.name
                if f.compare == "bam":
                    produced[f"{f.name}.rawmd5"] = src / "files" / f"{f.name}.rawmd5"
            dest = dest_root / c.id
            for fname, p in produced.items():
                key = f"{c.id}/{fname}"
                data = p.read_bytes() if p.exists() else None
                if fname == "stderr" and not data:
                    data = None  # no stderr: no file
                if check:
                    target = dest / fname
                    have = target.read_bytes() if target.exists() else None
                    if have != data:
                        mismatches.append(key)
                    continue
                if data is None:
                    manifest["files"].pop(key, None)
                    continue
                dest.mkdir(parents=True, exist_ok=True)
                (dest / fname).write_bytes(data)
                manifest["files"][key] = hashlib.sha256(data).hexdigest()
        if check:
            if mismatches:
                print(f"[gen --check] {name}: {len(mismatches)} expected files differ from samtools: "
                      + ", ".join(mismatches[:10]))
                return 1
            print(f"[gen --check] {name}: expected outputs reproduce exactly")
            return 0
        # Drop manifest entries for cases that no longer exist.
        ids = {c.id for c in suite.cases}
        manifest["files"] = {k: v for k, v in sorted(manifest["files"].items()) if k.split("/")[0] in ids}
        for d in dest_root.iterdir():
            if d.is_dir() and d.name not in ids:
                shutil.rmtree(d)
        manifest["reference"] = image_identity()
        manifest_path.write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n")
        print(f"[gen] {name}: wrote expected outputs for "
              f"{len(only) if only else len(suite.cases)} cases")
        return 0


def samtools_decode(path: Path) -> bytes | None:
    """Decode an alignment file with the reference samtools (cross-reading check)."""
    r = subprocess.run(
        ["docker", "run", "--rm", "--network=none", "-v", f"{path.parent}:/x:ro",
         REFERENCE_IMAGE, "samtools", "view", "-h", "--no-PG", f"/x/{path.name}"],
        capture_output=True,
    )
    return r.stdout if r.returncode == 0 else None


def _samtools_view_cram(path: Path, cwd: Path, flag: str) -> bytes | None:
    """Run `samtools view <flag> --no-PG` on a CRAM file with `cwd` and `/data/small` mounted
    so relative `@SQ UR:` / reference fixtures resolve as they did during generation."""
    mounts = ["-v", f"{DATA}:/data:ro", "-v", f"{cwd}:/work:ro"]
    try:
        rel = path.resolve().relative_to(cwd.resolve()).as_posix()
        target = f"/work/{rel}"
    except ValueError:
        mounts += ["-v", f"{path.parent}:/x:ro"]
        target = f"/x/{path.name}"
    r = subprocess.run(
        ["docker", "run", "--rm", "--network=none", *mounts, "-w", "/work",
         REFERENCE_IMAGE, "samtools", "view", flag, "--no-PG", target],
        capture_output=True,
    )
    return r.stdout if r.returncode == 0 else None


def samtools_decode_cram(path: Path, cwd: Path) -> bytes | None:
    """Decode a CRAM file to SAM via reference samtools 1.25."""
    return _samtools_view_cram(path, cwd, "-h")


def samtools_header_cram(path: Path, cwd: Path) -> bytes | None:
    """Decode a CRAM file's SAM header via reference samtools 1.25."""
    return _samtools_view_cram(path, cwd, "-H")


def samtools_index_bytes(target: Path, kind: str) -> bytes | None:
    """Build a `.bai` or `.csi` index for `target` with reference samtools 1.25."""
    flag = "-b" if kind == "bai" else "-c"
    with tempfile.TemporaryDirectory(prefix="refidx-", dir=scratch()) as td:
        r = subprocess.run(
            ["docker", "run", "--rm", "--network=none",
             "-v", f"{target.parent}:/x:ro", "-v", f"{td}:/out",
             REFERENCE_IMAGE, "samtools", "index", flag, f"/x/{target.name}", f"/out/re.{kind}"],
            capture_output=True,
        )
        out = Path(td) / f"re.{kind}"
        return out.read_bytes() if r.returncode == 0 and out.exists() else None
