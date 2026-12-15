import csv
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
BUNDLE = REPOSITORY_ROOT / "analysis" / "02-sra-mining" / "expanded-2026"
EXPERIMENT = BUNDLE / "experiment-32783"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class ExpandedSraBundleTests(unittest.TestCase):
    def test_rayan_chikhi_is_a_coauthor_with_affiliation(self):
        manuscript = (REPOSITORY_ROOT / "README.md").read_text(encoding="utf-8")
        masthead = manuscript.split("## Introduction", 1)[0]

        self.assertIn("Rayan Chikhi", masthead)
        self.assertIn("Institut Pasteur", masthead)
        self.assertIn("Université Paris Cité", masthead)
        self.assertIn("CNRS UMR3525", masthead)

    def test_bundle_contains_core_reproduction_artifacts(self):
        required = (
            BUNDLE / "README.md",
            EXPERIMENT / "COMPLETION_SUMMARY.md",
            EXPERIMENT / "VERIFICATION.md",
            EXPERIMENT / "pixi.toml",
            EXPERIMENT / "pixi.lock",
            EXPERIMENT / "container" / "Apptainer.def",
            EXPERIMENT / "manifests" / "sra-runs.tsv",
            EXPERIMENT / "manifests" / "strong-densovirus-sentinel.tsv",
            EXPERIMENT / "provenance" / "logan-input.json",
            EXPERIMENT / "inputs" / "densovirus.sam.gz",
            EXPERIMENT / "provenance" / "strong-densovirus-reference-lock.json",
            EXPERIMENT / "references" / "densovirus.fasta",
            EXPERIMENT / "worker" / "map_sra_run.sh",
            EXPERIMENT / "worker" / "run_strong_densovirus_follow_up.sh",
            EXPERIMENT / "tests" / "fixtures" / "logan.sam",
            EXPERIMENT / "results" / "sra-densovirus-metadata.tsv",
            EXPERIMENT
            / "results"
            / "strong-densovirus-follow-up"
            / "run-summary.tsv",
        )

        missing = [str(path.relative_to(REPOSITORY_ROOT)) for path in required if not path.is_file()]
        self.assertEqual(missing, [])

    def test_expanded_metadata_accounts_for_all_selected_runs(self):
        rows = read_tsv(EXPERIMENT / "results" / "sra-densovirus-metadata.tsv")
        self.assertEqual(len(rows), 1151)
        self.assertEqual(len({row["sra_accession"] for row in rows}), 1151)

    def test_logan_source_is_archived_with_frozen_identity(self):
        source = EXPERIMENT / "inputs" / "densovirus.sam.gz"
        provenance = json.loads(
            (EXPERIMENT / "provenance" / "logan-input.json").read_text(encoding="utf-8")
        )

        self.assertEqual(provenance["input_path"], "inputs/densovirus.sam.gz")
        self.assertEqual(provenance["input_bytes"], source.stat().st_size)
        self.assertEqual(
            provenance["input_sha256"],
            hashlib.sha256(source.read_bytes()).hexdigest(),
        )
        self.assertEqual(provenance["selected_run_count"], 1151)

    def test_follow_up_accounts_for_successes_and_unresolved_runs(self):
        rows = read_tsv(
            EXPERIMENT
            / "results"
            / "strong-densovirus-follow-up"
            / "run-summary.tsv"
        )
        self.assertEqual(len(rows), 125)
        self.assertEqual(
            Counter(row["result_state"] for row in rows),
            Counter({"validated": 118, "invalid": 5, "missing": 2}),
        )
        self.assertEqual(
            Counter(row["interpretation"] for row in rows),
            Counter(
                {
                    "host_associated_sequence_candidate": 51,
                    "shared_region_pattern_requires_batch_explanation": 37,
                    "low_or_narrow_support_sequence_signal": 21,
                    "source_reference_control_not_independent": 6,
                    "negative_control_linked_sequence_background": 2,
                    "negative_control_background": 1,
                    "unresolved": 7,
                }
            ),
        )

    def test_bundle_excludes_large_read_and_alignment_payloads(self):
        forbidden_suffixes = {
            ".bam",
            ".bai",
            ".cram",
            ".fastq",
            ".fq",
            ".sra",
            ".sif",
        }
        forbidden = [
            str(path.relative_to(REPOSITORY_ROOT))
            for path in BUNDLE.rglob("*")
            if path.is_file()
            and (
                path.suffix.lower() in forbidden_suffixes
                or path.name.endswith((".fastq.gz", ".fq.gz"))
            )
        ]
        self.assertEqual(forbidden, [])


if __name__ == "__main__":
    unittest.main()
