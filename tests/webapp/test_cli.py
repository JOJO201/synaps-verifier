from __future__ import annotations

import json

from webapp.cli import main


def test_cli_run_example_resume_export_status(tmp_path, capsys):
    run_dir = tmp_path / "cli_demo"

    exit_code = main(
        [
            "run-example",
            "--out",
            str(run_dir),
            "--mode",
            "mock",
            "--limit",
            "2",
            "--force",
        ]
    )
    assert exit_code == 0
    assert (run_dir / "synaps_verifier_manifest.json").exists()
    assert (run_dir / "verification_results.json").exists()
    assert (run_dir / "verification_overview.tsv").exists()
    assert (run_dir / "verification_static_report.html").exists()
    payload = json.loads((run_dir / "verification_results.json").read_text())
    assert len(payload) == 2

    exit_code = main(["status", "--run", str(run_dir)])
    assert exit_code == 0
    assert "Proteins: 2" in capsys.readouterr().out

    exit_code = main(["resume", "--run", str(run_dir), "--mode", "mock"])
    assert exit_code == 0
    resumed_payload = json.loads((run_dir / "verification_results.json").read_text())
    assert len(resumed_payload) == 2

    exit_code = main(["export", "--run", str(run_dir)])
    assert exit_code == 0
    assert (run_dir / "verification_followup_actions.tsv").exists()
