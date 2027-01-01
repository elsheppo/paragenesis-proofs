"""Record a decision with evidence. Run without arguments to check the entire chain."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import subprocess
import fcntl

ROOT = Path(__file__).resolve().parent
HEADER = "iteration utc parent_commit source_sha256 gate change command evidence diagnosis next previous_sha256 row_sha256".split()


def digest(data):
    return sha256(data).hexdigest()


def source():
    paths = set(ROOT.glob("Cargo.*")) | {ROOT / "govern.py"}
    for folder in ["src", "examples", "tests", "scripts"]:
        paths.update(p for p in (ROOT / folder).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    return digest(b"".join(str(p.relative_to(ROOT)).encode() + b"\0" +
                            sha256(p.read_bytes()).digest() for p in sorted(paths)))


def validate(lines):
    if not lines or lines[0] != "\t".join(HEADER):
        raise ValueError("missing TSV header")
    previous = "0" * 64
    for i, row in enumerate(lines[1:], 1):
        fields = row.split("\t")
        if (len(fields) != len(HEADER) or int(fields[0]) != i or fields[-2] != previous or
                fields[-1] != digest(row.rsplit("\t", 1)[0].encode())):
            raise ValueError(f"invalid entry {i}")
        previous = fields[-1]
    return previous


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gate", choices=["keep", "reject", "hold", "freeze", "check"], nargs="?", default="check")
    parser.add_argument("details", metavar="change/command/evidence/diagnosis/next", nargs="*")
    args = parser.parse_args()
    path = ROOT / "climb.tsv"
    append = args.gate != "check"
    if len(args.details) != (5 if append else 0) or any(
            not x.strip() or "\t" in x or x.splitlines() != [x] for x in args.details):
        parser.error("supply five nonempty single-line fields to append")
    with path.open("a+" if append else "r", encoding="utf8") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX if append else fcntl.LOCK_SH)
        stream.seek(0)
        data = stream.read()
        if not data and append:
            data = "\t".join(HEADER) + "\n"
            stream.write(data)
        if not data.endswith("\n"):
            raise ValueError("truncated log")
        lines = data.splitlines()
        previous = validate(lines)
        if append:
            parent = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
            row = "\t".join([str(len(lines)), datetime.now(timezone.utc).isoformat(), parent,
                             source(), args.gate, *args.details, previous])
            stream.write(row + "\t" + digest(row.encode()) + "\n")
            stream.flush()
            stream.seek(0)
            lines = stream.read().splitlines()
        print("rows", len(lines)-1, "head", validate(lines), "current source", source())


if __name__ == "__main__":
    main()
