"""Copy to the storage area (CM-15): nothing lost, resumable, nothing overwritten."""
import hashlib
import importlib.util
import os
from pathlib import Path

import pytest

from sacatalogue import paths

spec = importlib.util.spec_from_file_location(
    "storage", Path(__file__).resolve().parents[1] / "scripts" / "storage" / "storage.py")
storage = importlib.util.module_from_spec(spec)
spec.loader.exec_module(storage)


@pytest.fixture
def tree(tmp_path):
    src = tmp_path / "src"
    for i in range(6):
        f = src / "a" / str(i % 2) / f"{i}.bin"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(bytes([i]) * (1000 + i))
    (src / "work").mkdir()
    (src / "work" / "log.txt").write_text("x")
    return src, tmp_path / "dst", tmp_path / "journal.txt"


def test_copy_verify_and_resume(tree):
    src, dst, journal = tree
    assert storage.copy(src, dst, journal, 0, ("work",))["copied"] == 6
    assert storage.verify(src, dst, journal, ("work",), None, "")["pass"]
    # the journal's last line cut in the middle: only that file is copied again
    text = journal.read_text()
    journal.write_text(text[:-20])
    again = storage.copy(src, dst, journal, 0, ("work",))
    assert (again["copied"], again["already_there"]) == (1, 5)
    assert storage.verify(src, dst, journal, ("work",), None, "")["pass"]
    assert not list(dst.rglob("*.part"))
    assert (dst / "a/0/0.bin").stat().st_mtime_ns == (src / "a/0/0.bin").stat().st_mtime_ns


@pytest.mark.parametrize("damage, message", [
    (lambda s, d: (d / "a/0/0.bin").write_bytes(b"\1" * 1000), "different content"),
    (lambda s, d: (d / "a/0/0.bin").unlink(), "missing in the destination"),
    (lambda s, d: (d / "extra").write_text("x"), "only in the destination"),
    (lambda s, d: (s / "new").write_text("x"), "not in the journal"),
    (lambda s, d: (s / "a/0/0.bin").write_bytes(b"\7" * 9), "source changed"),
])
def test_verify_finds_damage(tree, damage, message):
    src, dst, journal = tree
    storage.copy(src, dst, journal, 0, ())
    damage(src, dst)
    result = storage.verify(src, dst, journal, (), None, "")
    assert not result["pass"] and message in result["first_problems"][0]


def test_manifest(tree, tmp_path):
    src, dst, journal = tree
    storage.copy(src, dst, journal, 0, ("work",))
    good = hashlib.sha256((src / "a/0/0.bin").read_bytes()).hexdigest()
    manifest = tmp_path / "m.txt"
    manifest.write_text(f"{good}  ./data/a/0/0.bin\n")
    result = storage.verify(src, dst, journal, ("work",), manifest, "data/")
    assert result["pass"] and result["compared_with_manifest"] == 1
    manifest.write_text(f"{'0' * 64}  data/a/0/0.bin\n")
    assert not storage.verify(src, dst, journal, ("work",), manifest, "data/")["pass"]
    # a manifest that matches no file proves nothing
    assert not storage.verify(src, dst, journal, ("work",), manifest, "other/")["pass"]


def test_copy_refuses(tree):
    src, dst, journal = tree
    (dst / "a/0").mkdir(parents=True)
    (dst / "a/0/0.bin").write_text("someone else's")
    with pytest.raises(SystemExit, match="nothing overwritten"):
        storage.copy(src, dst, journal, 0, ())
    assert (dst / "a/0/0.bin").read_text() == "someone else's"
    with pytest.raises(SystemExit, match="overlap"):
        storage.copy(src, src / "inside", journal, 0, ())
    os.symlink("/etc", src / "zz")
    with pytest.raises(SystemExit, match="link"):
        storage.copy(src, dst, journal, 0, ())


def test_inventory_counts_hard_links_once(tree, tmp_path):
    src, _, _ = tree
    other = tmp_path / "build"
    other.mkdir()
    os.link(src / "a/0/0.bin", other / "0.bin")
    os.symlink(src, other / "s")
    result = storage.inventory([src, other, tmp_path / "absent"], 1)
    rows = {r["path"]: r for r in result["rows"]}
    assert rows[str(src)]["files"] == 7 and rows[str(src / "a")]["files"] == 6
    assert (rows[str(other)]["bytes"], rows[str(other)]["new_bytes"], rows[str(other)]["links"]) == (1000, 0, 1)
    assert not rows[str(tmp_path / "absent")]["exists"]
    assert "absent" in storage.inventory_table(result)


def test_speed_leaves_nothing(tree, tmp_path):
    src, dst, _ = tree
    dst.mkdir()
    result = storage.speed(src, dst, 5, 60)
    assert result["read"]["identical"] and result["hard_link"]["works"] and result["write"]["files"] == 5
    assert not list(dst.iterdir())


def test_data_root(monkeypatch, tmp_path):
    monkeypatch.delenv("SACAT_DATA", raising=False)
    assert paths.data_root().is_absolute()
    monkeypatch.setenv("SACAT_DATA", str(tmp_path))
    assert paths.data_root() == tmp_path
    monkeypatch.setenv("SACAT_DATA", "data")
    assert paths.data_root() == paths.ROOT / "data"
