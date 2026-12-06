"""Extract frozen last-layer ESM-2 mutation deltas at canonical human residues."""

import argparse
import gzip
from pathlib import Path
from time import perf_counter

import numpy as np

from kinase_study.purchase_pipeline import canonical
from kinase_study.references import read
from kinase_study.storage import digest, read_rows, save_json

FOLDER = Path(__file__).resolve().parent
REVISION = "c731040fcd8d73dceaa04b0a8e6329b345b0f5df"
HASHES = {
    "config.json": "facb9355e8252149f6f99dff5fd1e32e890c3c655362b261d0c81cd6b5839c85",
    "model.safetensors": "24c5fa474c48f3b754b86efe752d5f189d2bcd88190fa2270fc92b2ef3034189",
    "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
}


def window(sequence, mutation):
    index = int(mutation[1:-1]) - 1
    if not 0 <= index < len(sequence) or sequence[index] != mutation[0] or mutation[0] == mutation[-1]:
        raise ValueError(f"Substitution mismatch at {mutation}")
    start = max(0, min(index - 255, len(sequence) - 511))
    wt = sequence[start : start + 511]
    i = index - start
    return wt, wt[:i] + mutation[-1] + wt[i + 1 :], i, start


def resources(start):
    import psutil
    import sys

    memory = psutil.Process().memory_info()
    if hasattr(memory, "peak_wset"):
        peak = memory.peak_wset
    else:
        import resource

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
            1 if sys.platform == "darwin" else 1024
        )
    return {"wall_seconds": perf_counter() - start, "peak_process_mib": peak / 2**20}


def run(root, checkpoint):
    import torch
    import transformers
    from safetensors import safe_open
    from transformers import EsmModel

    start = perf_counter()
    for name, expected in HASHES.items():
        if digest(checkpoint / name) != expected:
            raise ValueError(f"Checkpoint digest mismatch for {name}")
    vocab = {v: i for i, v in enumerate((checkpoint / "vocab.txt").read_text().splitlines())}
    torch.set_num_threads(2)
    model, info = EsmModel.from_pretrained(
        checkpoint,
        add_pooling_layer=False,
        local_files_only=True,
        output_loading_info=True,
        use_safetensors=True,
    )
    if info["missing_keys"] or info["mismatched_keys"] or info["error_msgs"]:
        raise ValueError(f"Incomplete encoder load: {info}")
    model.requires_grad_(False).eval()
    with safe_open(checkpoint / "model.safetensors", framework="pt") as tensors:
        checkpoint_elements = sum(tensors.get_tensor(k).numel() for k in tensors.keys())
    refs, _ = read(root)
    embeddings = {}

    @torch.inference_mode()
    def delta(wt, mutant, i):
        ids = torch.tensor(
            [[vocab["<cls>"], *[vocab[a] for a in seq], vocab["<eos>"]] for seq in (wt, mutant)]
        )
        h = model(input_ids=ids, attention_mask=torch.ones_like(ids)).last_hidden_state[:, i + 1]
        return (h[1] - h[0]).numpy().copy()

    for row in read_rows(FOLDER.parent / "inventory" / "site-coverage.csv"):
        if row["scope"] != "measured" or row["status"] != "eligible":
            continue
        site = row["site"]
        gene, mut = site.split(":")
        ref = refs[gene]
        wt, mutant, i, offset = window(ref["sequence"], mut)
        value = delta(wt, mutant, i)
        if not embeddings:
            np.testing.assert_allclose(delta(mutant, wt, i), -value, atol=2e-5)
            np.testing.assert_allclose(delta(wt, wt, i), 0, atol=2e-5)
        if value.shape != (320,) or not np.isfinite(value).all() or np.linalg.norm(value) == 0:
            raise ValueError(f"Invalid residue delta at {site}")
        embeddings[site] = dict(
            delta=value.tolist(),
            partition=row["partition"],
            accession=ref["accession"],
            entry_version=ref["version"],
            start=offset + 1,
            end=offset + len(wt),
            residue_token=i + 1,
        )
    payload = dict(
        sites=embeddings,
        revision=REVISION,
        encoder_parameters=sum(p.numel() for p in model.parameters()),
        checkpoint_tensor_elements=checkpoint_elements,
        torch=str(torch.__version__),
        transformers=transformers.__version__,
        checkpoint_sha256=HASHES,
    )
    (FOLDER / "embeddings.json.gz").write_bytes(gzip.compress(canonical(payload), mtime=0))
    save_json(FOLDER / "encoding-resources.json", resources(start))
    print(f"Encoded {len(embeddings)} sites")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("checkpoint", type=Path)
    args = parser.parse_args()
    run(args.data, args.checkpoint)
