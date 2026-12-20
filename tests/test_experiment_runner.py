"""Offline integration tests using artificial reference files."""

import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import run_real_genome_experiment as runner


class TestExperimentRunner(unittest.TestCase):
    def test_reference_pipeline_and_integrity_check(self):
        with tempfile.TemporaryDirectory() as temp:
            data = Path(temp) / "data"
            out = Path(temp) / "out"
            data.mkdir()
            local = {key: data / url.rsplit("/", 1)[1] for key, url in runner.FILES.items()}
            # Two artificial 24-base blocks, each with annotated and unannotated windows.
            with gzip.open(local["fasta"], "wt") as stream:
                stream.write(f">{runner.CHROMOSOME}\n" + "GGGGGGCCCCCCAAAAAATTTTTT" * 2 + "\n")
            with gzip.open(local["gff"], "wt") as stream:
                for start, end in [(1, 12), (25, 36)]:
                    for feature in ["gene", "CDS"]:
                        stream.write(
                            f"{runner.CHROMOSOME}\ttoy\t{feature}\t{start}\t{end}\t.\t+\t0\tID=x\n"
                        )
            hashes = {key: runner.sha256(path) for key, path in local.items()}
            with patch.multiple(runner, ROOT=Path(temp), DATA=data, OUT=out, WINDOW=6, BLOCK=24,
                                REFERENCE_HASHES=hashes):
                runner.main()
                report = json.loads((out / "ecoli_k12_model_comparison.json").read_text())
                self.assertEqual(report["n_windows"], 8)
                self.assertEqual(len(report["models"]), 4)
                self.assertFalse(set(report["train_groups"]) & set(report["test_groups"]))
                self.assertEqual(report["provenance"]["fasta"]["sha256"], hashes["fasta"])
                with local["fasta"].open("ab") as stream:
                    stream.write(b"changed")
                with self.assertRaisesRegex(RuntimeError, "checksum mismatch"):
                    runner.main()
