"""Build and verify the deterministic second-registration archive from a Git revision."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile

from .purchase_pipeline import canonical

REPO = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def pack(revision, inputs, protocol, output):
    revision = git("rev-parse", "--verify", revision + "^{commit}").decode().strip()
    files = (
        git("ls-tree", "-r", "--name-only", "-z", revision)
        .decode()
        .strip("\0")
        .split("\0")
    )
    allowed = [
        f
        for f in files
        if f.startswith(("kinase_study/", "tests/", "fixtures/", "registration/"))
        or f in ("README.md", "requirements.lock", ".python-version")
        or (
            f.startswith("inventory/")
            and (
                f.endswith("-summary.json")
                or f.endswith("-model.json.gz")
                or f
                in (
                    "inventory/site-coverage.csv",
                    "inventory/ordered-ids.csv",
                    "inventory/acquisition-math-checks.json",
                )
            )
        )
    ]
    entries = {
        "repository/" + name: git("show", revision + ":" + name) for name in allowed
    }
    entries["masked-inputs.json.gz"] = inputs.read_bytes()
    entries["original-protocol.pdf"] = protocol.read_bytes()
    parsed = json.loads(gzip.decompress(entries["masked-inputs.json.gz"]))
    sites = list(parsed["sites"].values())
    if len(sites) != 11 or any(
        r["partition"] != "test" for site in sites for r in site["rows"]
    ):
        raise ValueError("Wrong masked roster")
    meta = dict(
        source_commit=revision,
        contents={
            name: hashlib.sha256(data).hexdigest()
            for name, data in sorted(entries.items())
        },
        scope="second registration before test purchases",
    )
    entries["MANIFEST.json"] = canonical(meta)
    with zipfile.ZipFile(output, "w") as z:
        for name, data in sorted(entries.items()):
            info = zipfile.ZipInfo(name, date_time=(2000, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(output) as z:
        if z.testzip() or any(
            hashlib.sha256(z.read(name)).hexdigest() != sha
            for name, sha in meta["contents"].items()
        ):
            raise ValueError("Archive verification failed")
    print(
        json.dumps(
            dict(
                source_commit=revision,
                sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                files=len(entries),
                bytes=output.stat().st_size,
            )
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision")
    for field in ("inputs", "protocol", "output"):
        parser.add_argument(field, type=Path)
    a = parser.parse_args()
    pack(a.revision, a.inputs, a.protocol, a.output)
