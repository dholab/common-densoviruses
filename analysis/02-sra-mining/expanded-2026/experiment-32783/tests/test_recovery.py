from densovirus_sra.recovery import recovery_disk_kib, select_recovery_rows


GIB = 1024**3


def row(run: str, disk_gib: int = 20) -> dict[str, str]:
    return {
        "run_accession": run,
        "preset": "sr",
        "layout": "PE",
        "cpus": "2",
        "memory_mb": "4096",
        "disk_kib": str(disk_gib * GIB // 1024),
        "expected_bytes": "1000",
        "preset_flag": "",
        "resource_flag": "",
    }


def test_recovery_disk_uses_bases_with_original_floor_and_ceiling() -> None:
    assert recovery_disk_kib(20 * GIB // 1024, 10 * GIB) == 80 * GIB // 1024
    assert recovery_disk_kib(100 * GIB // 1024, 10 * GIB) == 100 * GIB // 1024
    assert recovery_disk_kib(20 * GIB // 1024, 500 * GIB) == 2048 * GIB // 1024


def test_select_recovery_rows_excludes_completed_and_active_runs() -> None:
    queue = [row("SRR1"), row("SRR2"), row("SRR3"), row("SRR4")]
    selected = select_recovery_rows(
        queue,
        bases_by_run={"SRR1": 10 * GIB, "SRR2": 1, "SRR3": 1, "SRR4": 1},
        candidate_runs={"SRR1", "SRR2", "SRR3", "SRR4"},
        completed_runs={"SRR2"},
        active_runs={"SRR3"},
    )

    assert [item["run_accession"] for item in selected] == ["SRR1", "SRR4"]
    assert selected[0]["disk_kib"] == str(80 * GIB // 1024)
    assert selected[0]["resource_flag"] == "recovery_base_aware_disk"


def test_select_recovery_rows_rejects_unknown_candidate() -> None:
    try:
        select_recovery_rows(
            [row("SRR1")],
            bases_by_run={"SRR1": 1},
            candidate_runs={"SRR404"},
            completed_runs=set(),
            active_runs=set(),
        )
    except ValueError as error:
        assert "SRR404" in str(error)
    else:
        raise AssertionError("unknown recovery candidate was accepted")
