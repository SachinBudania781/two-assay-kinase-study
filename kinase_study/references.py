"""Sequence and construct references for the two human kinase panels."""
import json
import re
import uuid
from pathlib import Path

from .fetch import download
from .storage import digest, save_json

LOCK = json.loads(Path(__file__).with_name("references.lock.json").read_text())


def run(root):
    cache = root / "references"
    receipts = [download(cache, item) for item in LOCK.items()]
    folder = cache / "receipts"
    folder.mkdir(parents=True, exist_ok=True)
    save_json(folder / (uuid.uuid4().hex + ".json"), receipts)
    return {"verified_reference_files": len(receipts)}


def read(root):
    canonicals, originals = {}, {}
    for name, pin in LOCK.items():
        path = root / "references" / "raw" / name
        if path.stat().st_size != pin["bytes"] or digest(path) != pin["sha256"]:
            raise ValueError(f"Reference checksum mismatch: {name}")
        if name.endswith(".fasta"):
            header, *lines = path.read_text().splitlines()
            accession = name.removesuffix(".fasta")
            if header.split()[0] != ">" + accession or "[Homo sapiens]" not in header:
                raise ValueError(f"Unexpected source sequence: {name}")
            originals[accession] = "".join(lines)
        elif name.endswith(".txt"):
            text = path.read_text(encoding="utf-8")
            accession = name.removesuffix(".txt")
            if not re.search(r"^OX   NCBI_TaxID=9606;", text, re.M) or not re.search(
                    r"^AC   " + re.escape(accession) + ";", text, re.M):
                raise ValueError(f"Unexpected canonical entry: {name}")
            gene = re.search(r"^GN   Name=([A-Za-z0-9-]+)", text, re.M)[1]
            body = text.split("\nSQ   ", 1)[1].split("\n", 1)[1].split("//", 1)[0]
            if gene in canonicals:
                raise ValueError(f"Ambiguous canonical accession for {gene}")
            canonicals[gene] = dict(accession=accession, sequence="".join(body.split()),
                                    gene_ids=set(re.findall(r"ENSG\d+", text)),
                                    version=re.search(r"entry version (\d+)\.", text)[1])
    return canonicals, originals
