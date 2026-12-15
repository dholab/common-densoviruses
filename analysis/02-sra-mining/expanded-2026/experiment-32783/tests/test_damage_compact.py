from pathlib import Path
import subprocess
import sys

from densovirus_sra.damage_compact import summarize_canonical_damage


def test_summarize_canonical_damage_collapses_terminal_and_background_rows(tmp_path: Path):
    density = tmp_path / "virus-density.tsv"
    density.write_text(
        "run_accession\tpass\tName\tAccession\n"
        "ERR1\thost_filtered\tHuman CSF-associated densovirus\tNC_076998.1\n"
        "ERR1\tsensitivity\tHuman CSF-associated densovirus [tax adj: Iteradensovirus]\tNC_076998.1\n"
    )
    damage = tmp_path / "damage-summary.tsv"
    damage.write_text(
        "run_accession\tpass\tentity_type\tentity_id\tscreen\tend\tposition\t"
        "reference_base\tread_base\tcount\topportunities\tfrequency\n"
        "ERR1\thost_filtered\taccession\tNC_076998.1\tcoordinate_deduplicated\t5p\t1\tC\tT\t3\t10\t0.3\n"
        "ERR1\thost_filtered\taccession\tNC_076998.1\tcoordinate_deduplicated\t3p\t1\tG\tA\t2\t10\t0.2\n"
        "ERR1\thost_filtered\taccession\tNC_076998.1\tcoordinate_deduplicated\t5p\t2\tC\tT\t1\t20\t0.05\n"
        "ERR1\thost_filtered\taccession\tNC_076998.1\tcoordinate_deduplicated\t3p\t5\tG\tA\t1\t20\t0.05\n"
        "ERR1\tsensitivity\taccession\tNC_076998.1\tcoordinate_deduplicated\t5p\t1\tC\tT\t99\t100\t0.99\n"
        "ERR1\thost_filtered\taccession\tNC_076998.1\traw\t5p\t1\tC\tT\t99\t100\t0.99\n"
        "ERR1\thost_filtered\taccession\tNC_076998.1\tcoordinate_deduplicated\t5p\t1\tC\tA\t99\t100\t0.99\n"
    )
    by_run = tmp_path / "by-run.tsv"
    by_virus = tmp_path / "by-virus.tsv"

    summary = summarize_canonical_damage(damage, density, by_run, by_virus)

    assert summary == {"runs": 1, "viruses": 1}
    run_fields = by_run.read_text().splitlines()[1].split("\t")
    assert run_fields[:4] == [
        "ERR1",
        "NC_076998.1",
        "Human CSF-associated densovirus | Human CSF-associated densovirus [tax adj: Iteradensovirus]",
        "5",
    ]
    assert run_fields[4:7] == ["20", "2", "40"]
    assert float(run_fields[7]) == 0.25
    assert float(run_fields[8]) == 0.05
    assert float(run_fields[9]) == 5.0
    virus_fields = by_virus.read_text().splitlines()[1].split("\t")
    assert virus_fields[0:3] == [
        "NC_076998.1",
        "Human CSF-associated densovirus | Human CSF-associated densovirus [tax adj: Iteradensovirus]",
        "1",
    ]
    assert virus_fields[3:9] == ["5", "20", "2", "40", "0.25", "0.05"]


def test_compact_damage_cli_writes_both_tables(tmp_path: Path):
    density = tmp_path / "density.tsv"
    density.write_text(
        "run_accession\tpass\tName\tAccession\n"
        "ERR1\thost_filtered\tVirus one\tV1\n"
    )
    damage = tmp_path / "damage.tsv"
    damage.write_text(
        "run_accession\tpass\tentity_type\tentity_id\tscreen\tend\tposition\t"
        "reference_base\tread_base\tcount\topportunities\tfrequency\n"
        "ERR1\thost_filtered\taccession\tV1\tcoordinate_deduplicated\t5p\t1\tC\tT\t1\t4\t0.25\n"
    )
    by_run = tmp_path / "run.tsv"
    by_virus = tmp_path / "virus.tsv"
    script = Path(__file__).parents[1] / "scripts" / "summarize_esviritu_damage_compact.py"

    completed = subprocess.run(
        [
            sys.executable,
            str(script),
            "--damage",
            str(damage),
            "--density",
            str(density),
            "--by-run",
            str(by_run),
            "--by-virus",
            str(by_virus),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stderr
    assert "summarized 1 run-virus pairs and 1 viruses" in completed.stdout
    assert by_run.exists()
    assert by_virus.exists()
