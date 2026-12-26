"""Offline integrity tests. No research modules or optional libraries are loaded."""

import hashlib
import stat
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

import verify_frozen as archive


def sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def test_checked_in_files():
    root = Path(archive.__file__).resolve().parent
    assert archive.verify_all(root) == 15
    assert sum(name.endswith(".pt") for name in archive.PINS) == 1


@pytest.mark.parametrize("separator", [b"\n", b"\r\n"])
def test_text_accepts_checkout_endings(tmp_path, separator):
    content = b"first\nsecond\nthird\n"
    path = tmp_path / "source.txt"
    raw = b"first" + separator + b"second\nthird\r\n"
    path.write_bytes(raw)
    archive.verify_file(tmp_path, path.name, len(content), sha(content))
    assert path.read_bytes() == raw


@pytest.mark.parametrize(
    "corrupt", [b"", b"x", b"d\n", b"\xef\xbb\xbfc\n", b"c\r\r\n", b"c\n" * 100]
)
def test_text_mutations(tmp_path, corrupt):
    path = tmp_path / "record.json"
    path.write_bytes(corrupt)
    with pytest.raises(ValueError):
        archive.verify_file(tmp_path, path.name, 2, sha(b"c\n"))


def test_opaque_binary_and_truncation(tmp_path):
    original = b"\x00\xff\r\n\x00\x1a"
    path = tmp_path / "opaque.pt"
    path.write_bytes(original)
    archive.verify_file(tmp_path, path.name, len(original), sha(original))
    for content in [
        original[:-1],
        original.replace(b"\r\n", b"\n"),
        original + b"\x00",
        original[::-1],
    ]:
        path.write_bytes(content)
        with pytest.raises(ValueError):
            archive.verify_file(tmp_path, path.name, len(original), sha(original))


def test_missing_and_swapped_files(tmp_path):
    with pytest.raises(FileNotFoundError):
        archive.verify_all(tmp_path)
    a = tmp_path / "one.md"
    b = tmp_path / "two.md"
    a.write_bytes(b"two")
    b.write_bytes(b"one")
    with pytest.raises(ValueError, match="Changed content"):
        archive.verify_file(tmp_path, a.name, 3, sha(b"one"))


@pytest.mark.parametrize(
    "name", ["..", ".", "/absolute", "C:/etc", "a:b", "x\\y", "résumé", "", "dir."]
)
def test_invalid_paths(tmp_path, name):
    with pytest.raises(ValueError, match="component"):
        archive.checked_path(tmp_path, name)


@pytest.mark.parametrize(
    ("kind", "attributes"),
    [
        (stat.S_IFLNK, 0),
        (stat.S_IFIFO, 0),
        (stat.S_IFREG, stat.FILE_ATTRIBUTE_REPARSE_POINT),
    ],
)
def test_reject_special_files_without_opening(tmp_path, kind, attributes):
    meta = SimpleNamespace(st_mode=kind, st_file_attributes=attributes)
    with (
        patch.object(Path, "lstat", return_value=meta),
        patch.object(Path, "open") as opened,
    ):
        with pytest.raises(ValueError, match="ordinary"):
            archive.verify_file(tmp_path, "item", 1, sha(b"a"))
        opened.assert_not_called()


def test_reject_parent_junction(tmp_path):
    meta = SimpleNamespace(
        st_mode=stat.S_IFDIR, st_file_attributes=stat.FILE_ATTRIBUTE_REPARSE_POINT
    )
    with (
        patch.object(Path, "lstat", return_value=meta),
        pytest.raises(ValueError, match="ordinary"),
    ):
        archive.checked_path(tmp_path, "sub/file")


@pytest.mark.parametrize(
    ("size", "digest"),
    [
        (True, sha(b"a")),
        (1, b"bad"),
        (1, "0" * 63),
        (1, "A" * 64),
        (0, "0" * 64),
        (2**50, "0" * 64),
    ],
)
def test_bad_inventory(tmp_path, size, digest):
    with pytest.raises(ValueError, match="inventory"):
        archive.verify_file(tmp_path, "record", size, digest)


def test_cli_signals_incomplete_directory(capsys):
    with patch.object(archive, "verify_all", side_effect=FileNotFoundError("missing")):
        assert archive.main() == 1
    output = capsys.readouterr()
    assert "missing" in output.err
    assert output.out == ""
