"""Reconstruct the tested headers locally from a separately obtained dependency."""
import argparse
import hashlib
import io
from pathlib import Path
import subprocess
import zipfile
from bmd_edits import EDITS

ROOT = Path(__file__).resolve().parents[1]
REV = "a570b4f44ba0af58783ab977ae9691489a382955"
URL = "https://codeload.github.com/nbonneel/network_simplex/zip/" + REV
HEADER = "network_simplex_simple.h"
EXPECTED = {
    HEADER: "b25155ed2334256897eb27450eff6221e6ccedd898cb101015c55d4de8cca42f",
    "full_bipartitegraph.h": "544c408d9375dcebbf7b7f8a782972a8f0969ac1bdcb5db94f583f3438ca360c",
}

def check(name, data, expected):
    if hashlib.sha256(data).hexdigest() != expected:
        raise SystemExit("Unexpected SHA-256 for " + name + ". Check revision and line endings.")

def prepare(source):
    if source:
        data = {name: (source / name).read_bytes() for name in EXPECTED}
    else:
        blob = subprocess.check_output(["curl", "--fail", "--silent", "--show-error",
                                        "--proto", "=https", "--location", "--max-time", "120", URL])
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            data = {name: z.read("network_simplex-" + REV + "/" + name) for name in EXPECTED}
    for name, digest in EXPECTED.items():
        check(name, data[name], digest)
    lines = data[HEADER].splitlines(keepends=True)
    for start, stop, replacement in reversed(EDITS):
        lines[start:stop] = [replacement]
    data[HEADER] = b"".join(lines)
    target = ROOT / "network_simplex"
    check(HEADER, data[HEADER], "c83807b124a7915b03ccd9683e52070575e2d353b228d7ed20c4e2675b3ab35e")
    data["LICENSE"] = (b"LEMON terms for the original LEMON portions only. See ../THIRD_PARTY_NOTICES.md"
                       b" for the separate Bonneel adaptation.\n\n" +
                       (ROOT / "licenses/LEMON-1.3.1.txt").read_bytes())
    for name, content in data.items():
        dest = target / name
        if dest.exists() and dest.read_bytes() != content:
            raise SystemExit("Refusing to overwrite " + str(dest))
    target.mkdir(exist_ok=True)
    for name, content in data.items():
        dest = target / name
        if not dest.exists():
            with dest.open("xb") as f:
                f.write(content)
    print("Prepared the pinned solver dependency locally. Keep network_simplex/ out of distributions.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--source", type=Path, help="directory with the two unmodified upstream headers")
    group.add_argument("--fetch", action="store_true", help="download the pinned upstream ZIP after reviewing THIRD_PARTY_NOTICES.md")
    prepare(parser.parse_args().source)
