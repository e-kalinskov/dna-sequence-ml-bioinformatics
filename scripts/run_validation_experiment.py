"""Evaluate fixed models across grouped holdouts and held-out reference assemblies."""

import json
import platform
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import sklearn

from scripts import run_real_genome_experiment as reference
from src.evaluation import LABELS
from src.real_genome import build_labeled_windows
from src.validation import SPLIT_SEEDS, external_validation, repeated_grouped_validation


def ref_files(stem, directory):
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{directory}/{stem}"
    return {"fasta": f"{base}/{stem}_genomic.fna.gz", "gff": f"{base}/{stem}_genomic.gff.gz"}


REFERENCES = {
    "ecoli_k12_mg1655": {
        "assembly": reference.ASSEMBLY, "replicon": reference.CHROMOSOME,
        "files": reference.FILES, "hashes": reference.REFERENCE_HASHES,
    },
    "ecoli_k12_w3110": {
        "assembly": "GCF_000010245.2", "replicon": "NC_007779.1",
        "files": ref_files("GCF_000010245.2_ASM1024v1", "000/010/245"),
        "hashes": {
            "fasta": "3406446fee02bd947de0c3d834814c4450c3522ea796bbf3c1655b961969b14e",
            "gff": "1501e3787567e224ccd03e81b3467f00e1bad7db719b1e41db5200d46edce4f3",
        },
    },
    "bsubtilis_168": {
        "assembly": "GCF_000009045.1", "replicon": "NC_000964.3",
        "files": ref_files("GCF_000009045.1_ASM904v1", "000/009/045"),
        "hashes": {
            "fasta": "1a9e4f66533db783e9ecb6727355993a16a00ef36fa512dcac2de39eff1ae8c5",
            "gff": "a3e6d29c34ac0d4b7581e17902f9efc1d7737726ec3d5c1896d8ed40eaa0a881",
        },
    },
}


def load_reference(spec):
    paths, provenance = {}, {}
    for kind, url in spec["files"].items():
        path = reference.DATA / url.rsplit("/", 1)[1]
        reference.download(url, path)
        digest = reference.sha256(path)
        if digest != spec["hashes"][kind]:
            raise RuntimeError(f"Reference checksum mismatch for {spec['assembly']} {kind}")
        paths[kind] = path
        provenance[kind] = {"url": url, "sha256": digest}
    genome = reference.read_chromosome_fasta(paths["fasta"], spec["replicon"])
    cds, genes = reference.read_gff_intervals(paths["gff"], spec["replicon"])
    frame = pd.DataFrame(build_labeled_windows(genome, cds, genes, window_size=reference.WINDOW,
                                               block_size=reference.BLOCK, purity=reference.PURITY))
    if frame.empty or set(frame["label"]) != set(LABELS):
        raise RuntimeError(f"Both labels required for {spec['assembly']}")
    return genome, frame, {"assembly": spec["assembly"], "replicon": spec["replicon"],
                           "provenance": provenance, "chromosome_length": len(genome)}


def main():
    datasets = {name: load_reference(spec) for name, spec in REFERENCES.items()}
    genome, source, _ = datasets["ecoli_k12_mg1655"]
    targets = {name: values[1] for name, values in datasets.items() if name != "ecoli_k12_mg1655"}
    repeated = repeated_grouped_validation(source)
    external = external_validation(source, genome, targets)
    report = {
        "validation_protocol_version": 1,
        "reference_protocol_version": 2,
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "window_size": reference.WINDOW, "genomic_block_size": reference.BLOCK,
        "purity_threshold": reference.PURITY, "split_seeds": list(SPLIT_SEEDS),
        "confusion_matrix_labels": LABELS,
        "references": {name: values[2] for name, values in datasets.items()},
        "source_revision": reference.source_revision(),
        "source_file_hashes": {name: reference.sha256(reference.ROOT / name) for name in (
            "src/validation.py", "src/evaluation.py", "src/real_genome.py", "src/features.py",
            "scripts/run_real_genome_experiment.py", "scripts/run_validation_experiment.py",
        )},
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "pandas": pd.__version__, "scikit_learn": sklearn.__version__},
        "repeated_grouped_holdouts": repeated,
        "external_validation": external,
        "notes": [
            "Five distinct 80/20 grouped holdouts on MG1655; seed 42 repeats protocol v2.",
            "Test sets may overlap between runs; population SD summarizes split sensitivity, not CIs.",
            "External models trained once on all MG1655 windows; no fitting on target genomes.",
            "Targets are a close K-12 reference and a different model bacterial species.",
            ("Sensitivity subset excludes any exact full-length match on either source strand, including"
             " circular boundary; near matches and homologs can remain."),
            "These two reference assemblies do not establish population-wide generalization.",
        ],
    }
    reference.OUT.mkdir(parents=True, exist_ok=True)
    output = reference.OUT / "cross_reference_validation.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Saved {output.relative_to(reference.ROOT)}", flush=True)


if __name__ == "__main__":
    main()
