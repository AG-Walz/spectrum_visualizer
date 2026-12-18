"""CLI tests on the synthetic dataset: plot switches, idXML index cache, deduplication (#122, #124).
They run in-process with click's CliRunner, so they need no fixture files from examples/.
"""
import logging

import pandas as pd
import pytest
import yaml
from click.testing import CliRunner

import cli.main as cli_main
from tests.synthetic_dataset import PEPTIDE, build_dataset


@pytest.fixture
def dataset(tmp_path):
    return build_dataset(tmp_path / "data")


def _config(tmp_path, dataset, **extra):
    config = {
        "idxml_files": dataset["idxmls"], "mzml_files": dataset["mzmls"],
        "peptide_source": [PEPTIDE], "reference_substring": "syn",
        "export_directory": str(tmp_path / "exports"), "workers": 1,
        "idxml_index_dir": str(tmp_path / "index"), **extra,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_load_config_plot_switches(tmp_path, dataset):
    config = cli_main._load_config(str(_config(tmp_path, dataset)))
    assert (config.mirror_plots, config.summary_plots) == (True, True)
    config = cli_main._load_config(str(_config(tmp_path, dataset, mirror_plots=False)))
    assert (config.mirror_plots, config.summary_plots) == (False, True)
    config = cli_main._load_config(str(_config(tmp_path, dataset, no_plots=True, mirror_plots=True)))
    assert (config.mirror_plots, config.summary_plots) == (False, False)


def test_run_without_mirror_plots_uses_index_and_removes_duplicates(tmp_path, dataset, caplog):
    config_path = _config(tmp_path, dataset, mirror_plots=False, summary_plots=True)
    with caplog.at_level(logging.INFO):
        result = CliRunner().invoke(cli_main.main, [str(config_path)], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    messages = " ".join(record.getMessage() for record in caplog.records)
    assert "Removed 1 duplicate PSMs" in messages
    assert "intermediate files" in messages
    # The index cache holds one index file per distinct idXML file (the symlink is skipped)
    assert len(list((tmp_path / "index").glob("*.parquet"))) == 3
    export_root = next((tmp_path / "exports").iterdir())
    comparison = pd.read_csv(export_root / "comparison_summary.csv")
    assert len(comparison) == 6
    assert not list(export_root.rglob("*_vs_*.png"))  # no mirror plots
    summary_files = [path for path in export_root.rglob("*.png") if "_vs_" not in path.name]
    assert summary_files  # summary plots are written

    # A second run reads the cached index and gives the same table
    caplog.clear()
    result = CliRunner().invoke(cli_main.main, [str(config_path)], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert "Indexing" not in " ".join(record.getMessage() for record in caplog.records)


def test_run_without_index_gives_the_same_table(tmp_path, dataset):
    with_index = _config(tmp_path, dataset, no_plots=True)
    assert CliRunner().invoke(cli_main.main, [str(with_index)]).exit_code == 0
    first = next((tmp_path / "exports").iterdir())
    no_index = _config(tmp_path, dataset, no_plots=True, use_idxml_index=False,
                       export_directory=str(tmp_path / "exports2"))
    assert CliRunner().invoke(cli_main.main, [str(no_index)]).exit_code == 0
    second = next((tmp_path / "exports2").iterdir())
    a = pd.read_csv(first / "comparison_summary.csv")
    b = pd.read_csv(second / "comparison_summary.csv")
    pd.testing.assert_frame_equal(a, b)
