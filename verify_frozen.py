"""Check protected checkout files against local revision 3e2109f. Read only."""

from __future__ import annotations

import hashlib
import re
import stat
import sys
from pathlib import Path

# Sizes and digests of the Git blobs. Do not import or deserialize any payload.
PINS: dict[str, tuple[int, str]] = {
    ".github/ISSUE_TEMPLATE/independent-trial.md": (
        562,
        "112598a1cbcc8d26af7810c02e5fb1c3cae2b5f012b5c39790dd97f58f9e0e20",
    ),
    ".github/workflows/benchmark.yml": (
        931,
        "56d125cd6b76654341be4726e91e59b4cc4bd1edb701023ce467d99af8189559",
    ),
    "benchmark.json": (
        4387,
        "b5505d2cef5be398045b19d9a2591128f9274daaaa8d17db88f8d18bccb25e2e",
    ),
    "benchmarks/2jdi_anp.pt": (
        1156313,
        "c4cab08cbf561eb0801f543929f6ef854faf484a1c23725761ce8a9eddf831f6",
    ),
    "benchmarks/ablation.json": (
        108045,
        "9c51fcf5107a773ec10eb456c00ed63afb220e93acf83edb2f946540904d02a4",
    ),
    "benchmarks/ablation_summary.json": (
        206,
        "4edb5f791b3b8cdc440cbc8abbf0d98a4652c433afe27a06a2e0669c7ad3197f",
    ),
    "benchmarks/manifest.json": (
        2483,
        "fb5001557c4beffb7ae8c4930b122a704b521480f12529a4bdc69f9cb0204dca",
    ),
    "benchmarks/rcsb50.json": (
        1951,
        "9a661a73b184605f5ef66111c36cdc38571aa6942756356a73b12e3846035399",
    ),
    "benchmarks/rcsb50_graph_checks.json": (
        2565,
        "a5faf10bc32c849f975f6d580d6f951cca8babff0b5651dcb57c083a797d4579",
    ),
    "benchmarks/rcsb50_pose.json": (
        1082,
        "1ff743cb2d94995b4adb746d052334bb86a7f36f9e5071f13182e1f1136f063e",
    ),
    "benchmarks/rcsb50_results.json": (
        2176753,
        "0bdabc0801df8da5a7258e422dd62b0c008d151ea34677890dc523561b595b6a",
    ),
    "blinded_evaluation.md": (
        2575,
        "252a04a7a78a7652a84dfebb43a9aef49d158be0d7c4dfcbfea71514381d8561",
    ),
    "kinase_benchmark.json": (
        575,
        "a51980cf0a9f10af0014102a4bb09cae6e0fcebad98e0100f8a528b7442c7ac6",
    ),
    "kinome_schema.json": (
        1887,
        "e97934b138b96ea94e093e52b1224362345ec9c729d106899f2bff7a0eb3cb20",
    ),
    "requirements-cif.txt": (
        13,
        "1902887c80d3ec10deed82c33eac89273aba0acd820849680745b97e9b8794b5",
    ),
}


def checked_path(root: Path, name: str) -> Path:
    """Accept only the relative ASCII paths used in this inventory."""
    path = root
    parts = name.split("/")
    for i, part in enumerate(parts):
        if not re.fullmatch(r"[\w.-]+", part, re.ASCII) or part.endswith("."):
            raise ValueError(f"Invalid component in {name!r}")
        path /= part
        meta = path.lstat()
        reparse = (
            getattr(meta, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
        )
        expected = stat.S_ISREG if i == len(parts) - 1 else stat.S_ISDIR
        if reparse or not expected(meta.st_mode):
            raise ValueError(f"Expected ordinary checkout path for {name}")
    return path


def verify_file(root: Path, name: str, length: int, digest: str) -> None:
    if (
        type(length) is not int
        or not 0 < length <= 8 * 1024 * 1024
        or not isinstance(digest, str)
        or not re.fullmatch(r"[0-9a-f]{64}", digest)
    ):
        raise ValueError("Malformed inventory entry")
    path = checked_path(root, name)
    binary = path.suffix == ".pt"
    limit = length if binary else 2 * length
    with path.open("rb") as handle:
        raw = handle.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"Too long for deposited file {name}")
    canonical = raw if binary else raw.replace(b"\r\n", b"\n")
    if len(canonical) != length or hashlib.sha256(canonical).hexdigest() != digest:
        raise ValueError(f"Changed content in {name}")


def verify_all(root: Path) -> int:
    for name, (length, digest) in PINS.items():
        verify_file(root, name, length, digest)
    return len(PINS)


def main() -> int:
    try:
        count = verify_all(Path(__file__).resolve().parent)
    except (OSError, ValueError) as exc:
        print(f"Checkout verification failed. {exc}", file=sys.stderr)
        return 1
    print(f"Verified {count} protected files against revision 3e2109f.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
