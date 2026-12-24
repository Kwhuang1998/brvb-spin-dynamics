"""Validate the data catalogue, source links and row shape without scientific dependencies."""

from pathlib import Path
import csv
import hashlib
import math

ROOT = Path(__file__).resolve().parents[1]


def records(name):
    with (ROOT / "docs" / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify():
    catalogue = records("data_index.tsv")
    sources = records("source_index.tsv")
    ids = {row["id"] for row in sources}
    if len(ids) != len(sources):
        raise ValueError("duplicate source IDs")
    data = ROOT / "data"
    paths = {p.relative_to(data).as_posix() for p in data.rglob("*.dat")}
    if paths != {row["file"] for row in catalogue} or len(paths) != len(catalogue):
        raise ValueError("catalogue and file inventory differ")
    for row in catalogue:
        path = data / row["file"]
        if not set(row["source_ids"].split(",")) <= ids:
            raise ValueError(f"unknown source for {path.name}")
        count = 0
        with path.open(encoding="utf-8") as fp:
            for lineno, line in enumerate(fp, 1):
                if line.startswith("#"):
                    continue
                values = line.split()
                if len(values) != int(row["columns"]):
                    raise ValueError(f"wrong column count in {path.name}:{lineno}")
                if not all(
                    math.isfinite(float(x)) or x.lower() == "nan" for x in values
                ):
                    raise ValueError(f"non-numeric value in {path.name}:{lineno}")
                count += 1
        if count != int(row["rows"]):
            raise ValueError(f"wrong row count in {path.name}")
    hashes = dict()
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if name in hashes:
            raise ValueError(f"duplicate hash for {name}")
        hashes[name] = digest
    if set(hashes) != {"data/" + p for p in paths}:
        raise ValueError("incomplete manifest")
    for name, digest in hashes.items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"checksum error in {name}")
    print(f"{len(paths)} numerical tables checked against the catalogue and checksums.")


if __name__ == "__main__":
    verify()
