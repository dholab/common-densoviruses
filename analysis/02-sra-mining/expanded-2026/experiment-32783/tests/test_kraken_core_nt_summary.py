import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

from densovirus_sra.kraken_core_nt_summary import read_package, summarize_directories


def _write_fixture(tmp_path: Path, *, status_run: str = "ERR1") -> tuple[Path, Path]:
    archive = tmp_path / "ERR1.core-nt-20251015.kraken-package-v1.method.tar.gz"
    report = (
        "100.00\t80\t0\tR\t1\troot\n"
        "75.00\t60\t0\tD\t2759\t  Eukaryota\n"
        "68.75\t55\t55\tS\t9606\t    Homo sapiens\n"
        "25.00\t20\t0\tD\t10239\t  Viruses\n"
        "12.50\t10\t10\tS\t3060057\t    Iteradensovirus incertum2\n"
    ).encode()
    with tarfile.open(archive, "w:gz") as tf:
        info = tarfile.TarInfo("ERR1_core_nt/classification.bracken.kreport")
        info.size = len(report)
        tf.addfile(info, io.BytesIO(report))
    status = tmp_path / "ERR1.core-nt-20251015.kraken.status.json"
    status.write_text(
        json.dumps(
            {
                "run_accession": status_run,
                "state": "complete",
                "outcome": "classified_with_bracken",
                "database_id": "core-nt-20251015",
                "method_id": "method",
                "counts": {"input": 100, "classified": 80, "unclassified": 20},
            }
        )
    )
    return archive, status


def test_read_package_normalizes_bracken_report_against_all_input_reads(tmp_path: Path):
    archive, status = _write_fixture(tmp_path)

    run, taxa = read_package(archive, status, source="production")

    assert run.run_accession == "ERR1"
    assert run.input_reads == 100
    assert run.classified_reads == 80
    assert run.classified_fraction == pytest.approx(0.8)
    assert run.human_reads == 55
    assert run.human_fraction == pytest.approx(0.55)
    assert run.viral_reads == 20
    assert run.viral_fraction == pytest.approx(0.2)
    assert run.report_type == "bracken"
    densovirus = next(row for row in taxa if row.taxid == "3060057")
    assert densovirus.name == "Iteradensovirus incertum2"
    assert densovirus.is_viral is True
    assert densovirus.clade_reads == 10
    assert densovirus.fraction_input == pytest.approx(0.1)
    assert densovirus.fraction_classified == pytest.approx(0.125)


def test_read_package_rejects_status_accession_mismatch(tmp_path: Path):
    archive, status = _write_fixture(tmp_path, status_run="ERR2")

    with pytest.raises(ValueError, match="accession"):
        read_package(archive, status, source="production")


def test_summarize_directories_writes_sorted_run_and_taxon_tables(tmp_path: Path):
    archive, _ = _write_fixture(tmp_path)
    run_output = tmp_path / "run-summary.tsv"
    taxon_output = tmp_path / "taxon-summary.tsv"
    viral_output = tmp_path / "viral-summary.tsv"

    summarize_directories(
        [("smoke", tmp_path)],
        run_output=run_output,
        taxon_output=taxon_output,
        viral_output=viral_output,
    )

    run_lines = run_output.read_text().splitlines()
    assert run_lines[0].startswith("run_accession\tsource\tinput_reads")
    assert run_lines[1].split("\t")[:5] == ["ERR1", "smoke", "100", "80", "20"]
    taxon_lines = taxon_output.read_text().splitlines()
    assert taxon_lines[0].startswith("run_accession\tsource\trank_code")
    assert [line.split("\t")[4] for line in taxon_lines[1:]] == [
        "root",
        "Eukaryota",
        "Homo sapiens",
        "Viruses",
        "Iteradensovirus incertum2",
    ]
    assert [line.split("\t")[4] for line in viral_output.read_text().splitlines()[1:]] == [
        "Viruses",
        "Iteradensovirus incertum2",
    ]
    assert archive.name in run_lines[1]


def test_summary_cli_accepts_named_source_directories(tmp_path: Path):
    _write_fixture(tmp_path)
    run_output = tmp_path / "cli-runs.tsv"
    taxon_output = tmp_path / "cli-taxa.tsv"
    viral_output = tmp_path / "cli-viral.tsv"
    script = Path(__file__).parents[1] / "scripts" / "summarize_kraken_core_nt.py"

    completed = subprocess.run(
        [
            sys.executable,
            str(script),
            "--source",
            f"smoke={tmp_path}",
            "--run-output",
            str(run_output),
            "--taxon-output",
            str(taxon_output),
            "--viral-output",
            str(viral_output),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stderr
    assert "summarized 1 runs" in completed.stdout
    assert run_output.exists()
    assert taxon_output.exists()
    assert viral_output.exists()
