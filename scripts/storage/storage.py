#!/usr/bin/env python3
"""
Move the project's data to the storage area safely (front CM-15 of the monitor).

Four steps, each its own command. Only the standard library; nothing here deletes or
changes a source, and `inventory` writes nothing except its --out file.

  inventory PATH... [--depth N] --out FILE
      Read only. For every path and its sub-folders down to N levels: files, folders,
      links, bytes, bytes not shared by hard link with an earlier path of the same command,
      last change, unreadable entries. Also the running processes of this user that use the paths.

  speed --source DIR --dest DIR [--n 3000] [--max-seconds 600]
      Copies real files of the store to a new test folder in DIR, reads them back, reads
      them inside one tar, tries hard links, and removes the test folder it made.

  copy SRC DST --journal FILE [--max-mb-s X] [--exclude REL ...]
      Copies one file at a time to `name.part`, then renames it. The journal gets one line
      per file (sha256 of the bytes read from the source, size, mtime, path), so the same command goes on
      where it stopped. A file already in DST that the journal does not know, with other
      content, is an error: nothing is overwritten.

  verify SRC DST --journal FILE [--exclude REL ...] [--manifest FILE [--prefix P]]
      Reads every copied file again and compares its sha256 with the journal; compares the
      lists of files of both sides and the source's size and date. With --manifest, files whose
      path (P + path) is in that sha256sum-style list must have that sha256 too. Exit 0 only if all agree.

Links: a symbolic link is never followed. `copy` stops if the source has one, so that a person decides.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import shutil
import sys
import tarfile
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

BLOCK = 1 << 20


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def walk(top: Path, exclude: tuple[str, ...] = (), errors: list | None = None):
    """(relative path, DirEntry) of every file and link, sorted, not following links."""
    def scan(folder: Path, rel: str):
        try:
            with os.scandir(folder) as it:
                entries = sorted(it, key=lambda e: e.name)
        except OSError as e:
            if errors is None:
                raise
            errors.append(f"{folder}: {e.strerror}")
            return
        for e in entries:
            r = f"{rel}{e.name}"
            if r in exclude:
                continue
            if e.is_dir(follow_symlinks=False):
                yield r + "/", e
                yield from scan(Path(e.path), r + "/")
            else:
                yield r, e
    yield from scan(top, "")


# --- inventory ---------------------------------------------------------------------------

def inventory(paths: list[Path], depth: int) -> dict:
    seen: set[tuple[int, int]] = set()
    rows, links, errors = [], [], []
    for top in paths:
        if not top.exists():
            rows.append({"path": str(top), "exists": False})
            continue
        groups: dict[str, dict] = {}

        def add(key: str, **values):
            g = groups.setdefault(key, dict(files=0, dirs=0, links=0, bytes=0, new_bytes=0, small_files=0, newest=0))
            for k, v in values.items():
                g[k] = max(g[k], v) if k == "newest" else g[k] + v

        add("")
        for rel, e in ([("", None)] if top.is_file() else walk(top, errors=errors)):
            parts = rel.rstrip("/").split("/") if rel else []
            folders = parts if rel.endswith("/") else parts[:-1]
            keys = ["/".join(folders[:d]) for d in range(min(depth, len(folders)) + 1)]
            try:
                st = top.stat() if e is None else e.stat(follow_symlinks=False)
            except OSError as err:
                errors.append(f"{top}/{rel}: {err.strerror}")
                continue
            if rel.endswith("/"):
                values = {"dirs": 1}
            elif e is not None and e.is_symlink():
                values = {"links": 1}
                if len(links) < 200:
                    links.append(f"{e.path} -> {os.readlink(e.path)}")
            else:
                inode = (st.st_dev, st.st_ino)
                values = {"files": 1, "bytes": st.st_size, "new_bytes": 0 if inode in seen else st.st_size,
                          "small_files": int(st.st_size < 200_000), "newest": st.st_mtime}
                if st.st_nlink > 1:
                    seen.add(inode)
            for k in keys:
                add(k, **values)
        for key, g in sorted(groups.items()):
            g["newest"] = datetime.fromtimestamp(g["newest"], timezone.utc).isoformat(timespec="minutes") if g["newest"] else None
            rows.append({"path": str(top / key) if key else str(top), "exists": True, **g})
    return {"at": now(), "rows": rows, "links": links, "errors": errors[:200], "n_errors": len(errors),
            "processes": users_of(paths)}


def users_of(paths: list[Path], proc: Path = Path("/proc")) -> list[dict]:
    """Processes of this user whose command, folder or open files are under one of the paths."""
    wanted = [str(p.resolve()) for p in paths]
    under = lambda s: any(s == w or s.startswith(w + "/") for w in wanted)  # noqa: E731
    found = []
    for d in proc.glob("[0-9]*"):
        if int(d.name) in (os.getpid(), os.getppid()):
            continue
        try:
            if d.stat().st_uid != os.getuid():
                continue
            cmd = (d / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace").strip()
            cwd = os.readlink(d / "cwd")
            files = set()
            for f in (d / "fd").iterdir():
                try:
                    files.add(os.readlink(f))
                except OSError:
                    pass
        except OSError:
            continue
        hits = sorted(f for f in files if under(f))[:5]
        if hits or under(cwd) or any(w in cmd for w in wanted):
            found.append({"pid": int(d.name), "command": cmd[:300], "cwd": cwd, "open": hits})
    return found


def inventory_table(result: dict) -> str:
    lines = ["| Path | Files | Folders | Links | GB | GB not counted above | Files < 200 kB | Last change (UTC) |",
             "|---|---:|---:|---:|---:|---:|---:|---|"]
    for r in result["rows"]:
        if not r["exists"]:
            lines.append(f"| `{r['path']}` | absent | | | | | | |")
        else:
            lines.append(f"| `{r['path']}` | {r['files']:,} | {r['dirs']:,} | {r['links']:,} | {r['bytes'] / 1e9:.3f} | "
                         f"{r['new_bytes'] / 1e9:.3f} | {r['small_files']:,} | {r['newest'] or ''} |")
    return "\n".join(lines)


# --- speed -------------------------------------------------------------------------------

def drop_cache(path: Path) -> None:
    """Ask the system to forget the file, so that the next read comes from the disk (best effort)."""
    with open(path, "rb") as f:
        os.fsync(f.fileno())
        if hasattr(os, "posix_fadvise"):
            os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)


def speed(source: Path, dest: Path, n: int, max_seconds: float, seed: int = 15) -> dict:
    files = [source / rel for rel, e in walk(source) if not rel.endswith("/") and not e.is_symlink()]
    if not files:
        raise SystemExit(f"no files in {source}")
    sample = random.Random(seed).sample(files, min(n, len(files)))
    work = Path(tempfile.mkdtemp(prefix="cm15_speed_", dir=dest))
    out = {"at": now(), "source": str(source), "dest": str(dest), "sample_files": len(sample)}

    def rate(t0: float, k: int, size: int) -> dict:
        s = max(time.perf_counter() - t0, 1e-6)
        return {"files": k, "seconds": round(s, 2), "files_per_s": round(k / s, 1), "mb_per_s": round(size / s / 1e6, 2)}

    try:
        t0, size, made, sums = time.perf_counter(), 0, [], []
        for i, f in enumerate(sample):
            data = f.read_bytes()
            target = work / "files" / f"{i % 40:02d}" / f"{i}.bin"
            target.parent.mkdir(parents=True, exist_ok=True)
            with open(target, "wb") as g:
                g.write(data)
                g.flush()
                os.fsync(g.fileno())
            size += len(data)
            made.append(target)
            sums.append(hashlib.sha256(data).digest())
            if time.perf_counter() - t0 > max_seconds:
                break
        out["write"] = rate(t0, len(made), size)
        out["mean_kb"] = round(size / len(made) / 1e3, 1)
        for f in made:
            drop_cache(f)
        t0 = time.perf_counter()
        same = all(hashlib.sha256(f.read_bytes()).digest() == s for f, s in zip(made, sums))
        out["read"] = {**rate(t0, len(made), size), "identical": same}
        t0 = time.perf_counter()
        for f in made:
            f.stat()
        out["stat"] = rate(t0, len(made), 0)
        t0 = time.perf_counter()
        try:
            for i, f in enumerate(made[:1000]):
                os.link(f, work / f"link{i}")
            out["hard_link"] = {**rate(t0, min(len(made), 1000), 0), "works": os.path.samefile(made[0], work / "link0")}
        except OSError as e:
            out["hard_link"] = {"works": False, "error": str(e)}
        t0 = time.perf_counter()
        with tarfile.open(work / "all.tar", "w") as tar:
            for i, f in enumerate(sample[:len(made)]):
                tar.add(f, arcname=f"{i}.bin")
        with open(work / "all.tar", "rb") as g:
            os.fsync(g.fileno())
        out["write_tar"] = rate(t0, len(made), size)
    finally:
        shutil.rmtree(work)  # the folder made above by mkdtemp, nothing else
    out["test_folder_removed"] = not work.exists()
    return out


# --- copy and verify ---------------------------------------------------------------------

def read_journal(path: Path) -> dict[str, tuple[str, int, int]]:
    known = {}
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            parts = line.split("  ", 3)
            if len(parts) == 4 and len(parts[0]) == 64:  # an interrupted last line is ignored
                known[parts[3]] = (parts[0], int(parts[1]), int(parts[2]))
    return known


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(BLOCK):
            h.update(block)
    return h.hexdigest()


def source_files(src: Path, exclude: tuple[str, ...]):
    for rel, e in walk(src, exclude):
        if rel.endswith("/"):
            continue
        if e.is_symlink() or not e.is_file(follow_symlinks=False):
            raise SystemExit(f"{e.path}: a link or special file; exclude it or decide what to do with it")
        if "\n" in rel:
            raise SystemExit(f"{rel!r}: line break in a name")
        yield rel, e.stat(follow_symlinks=False)


def copy(src: Path, dst: Path, journal: Path, max_mb_s: float, exclude: tuple[str, ...]) -> dict:
    src, dst = src.resolve(), dst.resolve()
    if src == dst or src in dst.parents or dst in src.parents:
        raise SystemExit("source and destination overlap")
    if not src.is_dir():
        raise SystemExit(f"{src}: not a folder")
    known = read_journal(journal)
    journal.parent.mkdir(parents=True, exist_ok=True)
    if journal.exists() and journal.stat().st_size and not journal.read_bytes().endswith(b"\n"):
        with open(journal, "a", encoding="utf-8") as j:
            j.write("\n")
    todo = list(source_files(src, exclude))
    total = sum(st.st_size for _, st in todo)
    t0, done, size, skipped, last = time.monotonic(), 0, 0, 0, 0.0
    with open(journal, "a", encoding="utf-8") as j:
        for rel, st in todo:
            target = dst / rel
            have = known.get(rel)
            if have and have[1:] == (st.st_size, st.st_mtime_ns) and target.exists() and target.stat().st_size == st.st_size:
                skipped += 1
                continue
            digest = hashlib.sha256()
            target.parent.mkdir(parents=True, exist_ok=True)
            part = target.with_name(target.name + ".part")
            with open(src / rel, "rb") as f, open(part, "wb") as g:
                while block := f.read(BLOCK):
                    digest.update(block)
                    g.write(block)
                    size += len(block)
                    if max_mb_s and (ahead := size / (max_mb_s * 1e6) - (time.monotonic() - t0)) > 0:
                        time.sleep(ahead)
            if target.exists() and sha256_of(target) != digest.hexdigest():
                part.unlink()
                raise SystemExit(f"{target}: already there with other content; nothing overwritten")
            os.utime(part, ns=(st.st_atime_ns, st.st_mtime_ns))
            os.replace(part, target)
            j.write(f"{digest.hexdigest()}  {st.st_size}  {st.st_mtime_ns}  {rel}\n")
            j.flush()
            done += 1
            if time.monotonic() - last > 60:
                last = time.monotonic()
                left = len(todo) - done - skipped
                print(json.dumps({"at": now(), "copied": done, "already_there": skipped, "left": left, "gb": round(size / 1e9, 2),
                                  "eta_hours": round((last - t0) / done * left / 3600, 2)}), flush=True)
    return {"at": now(), "src": str(src), "dst": str(dst), "files": len(todo), "bytes": total,
            "copied": done, "already_there": skipped, "seconds": round(time.monotonic() - t0)}


def verify(src: Path, dst: Path, journal: Path, exclude: tuple[str, ...], manifest: Path | None, prefix: str) -> dict:
    known = read_journal(journal)
    listed = {}
    if manifest:
        for line in manifest.read_text(encoding="utf-8").splitlines():
            digest, name = line.split(maxsplit=1)
            listed[name.lstrip("*").removeprefix("./")] = digest
    source = dict(source_files(src, exclude))
    problems: list[str] = []
    in_manifest = size = 0
    for rel, st in source.items():
        have = known.get(rel)
        target = dst / rel
        if have is None:
            problems.append(f"not in the journal: {rel}")
        elif have[1:] != (st.st_size, st.st_mtime_ns):
            problems.append(f"source changed after the copy: {rel}")
        elif not target.is_file():
            problems.append(f"missing in the destination: {rel}")
        else:
            drop_cache(target)
            if sha256_of(target) != have[0]:
                problems.append(f"different content: {rel}")
            size += st.st_size
            expected = listed.get(prefix + rel)
            if expected:
                in_manifest += 1
                if expected != have[0]:
                    problems.append(f"different from the manifest: {rel}")
    extra = [rel for rel, _ in walk(dst, exclude) if not rel.endswith("/") and rel not in source]
    problems += [f"only in the destination: {rel}" for rel in extra]
    return {"at": now(), "src": str(src), "dst": str(dst), "files": len(source), "bytes": size,
            "compared_with_manifest": in_manifest, "problems": len(problems), "first_problems": problems[:20],
            "pass": bool(source) and not problems and (not manifest or in_manifest > 0)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("inventory")
    p.add_argument("paths", nargs="+", type=Path)
    p.add_argument("--depth", type=int, default=1)
    p.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("speed")
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--dest", type=Path, required=True)
    p.add_argument("--n", type=int, default=3000)
    p.add_argument("--max-seconds", type=float, default=600)
    for name in ("copy", "verify"):
        p = sub.add_parser(name)
        p.add_argument("src", type=Path)
        p.add_argument("dst", type=Path)
        p.add_argument("--journal", type=Path, required=True)
        p.add_argument("--exclude", nargs="*", default=[], help="paths relative to SRC (a file or a whole folder)")
        if name == "copy":
            p.add_argument("--max-mb-s", type=float, default=0)
        else:
            p.add_argument("--manifest", type=Path)
            p.add_argument("--prefix", default="")
    a = ap.parse_args()
    if a.command == "inventory":
        result = inventory(a.paths, a.depth)
        a.out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
        print(inventory_table(result))
        print(json.dumps({k: result[k] for k in ("at", "links", "n_errors", "errors", "processes")}, indent=1))
        return 0
    if a.command == "speed":
        result = speed(a.source, a.dest, a.n, a.max_seconds)
        print(json.dumps(result, indent=1))
        return 0 if result["read"]["identical"] else 1
    exclude = tuple(x.strip("/") for x in a.exclude)
    if a.command == "copy":
        print(json.dumps(copy(a.src, a.dst, a.journal, a.max_mb_s, exclude)))
        return 0
    result = verify(a.src, a.dst, a.journal, exclude, a.manifest, a.prefix)
    print(json.dumps(result, indent=1))
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
