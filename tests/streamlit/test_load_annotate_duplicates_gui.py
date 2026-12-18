"""AppTest of the Load & Annotate page with duplicate idXML inputs (#122)."""
import json
from pathlib import Path

from streamlit.testing.v1 import AppTest

import streamlit_app.utils.state as state
from core.idxml_index import ensure_idxml_index
from tests.synthetic_dataset import PEPTIDE, build_dataset

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SETTINGS_PATH = PROJECT_ROOT / "streamlit_app" / "config" / "settings.json"
PAGE = PROJECT_ROOT / "streamlit_app" / "views" / "load_annotate" / "load_annotate_page.py"


def test_page_reports_duplicates_and_offers_final_results_only(tmp_path, monkeypatch):
    dataset = build_dataset(tmp_path / "data")
    index_dir = tmp_path / "index"
    ensure_idxml_index(dataset["idxmls"], index_dir)
    monkeypatch.setattr(state, "IDXML_INDEX_DIR", index_dir)
    workspace = tmp_path / "workspaces" / "dup"
    workspace.mkdir(parents=True)
    (workspace / "params.json").write_text(json.dumps({
        "selected_idxmls": dataset["idxmls"], "selected_mzmls": dataset["mzmls"],
        "target_peptides": PEPTIDE, "reference_substring": "syn",
    }))

    at = AppTest.from_file(str(PAGE), default_timeout=60)
    with open(SETTINGS_PATH) as handle:
        at.session_state.settings = {**json.load(handle), "workspaces_dir": str(tmp_path / "workspaces")}
    at.query_params["workspace"] = "dup"
    at.run()
    assert not at.exception

    texts = " ".join(element.value for element in [*at.info, *at.warning, *at.caption])
    assert "1 selected idXML path(s) point to a file that is already selected" in texts
    assert "1 of the 4 selected idXML files have no 'filtered' in the name" in texts
    assert "Removed 1 duplicate PSMs" in texts
    assert "5 unique PSMs across 1 peptidoform(s)" in texts

    button = next(b for b in at.button if "filtered" in b.label)
    button.click().run()
    assert not at.exception
    kept = at.session_state["selected_idxmls"]
    assert all("filtered" in Path(path).name for path in kept)
    assert len(kept) == 3
    # The full selection is kept in params.json, so the restore also works after a reload
    saved = json.loads((workspace / "params.json").read_text())
    assert saved["idxml_selection_backup"] == dataset["idxmls"]

    # A new session (page reload) still offers the restore
    reloaded = AppTest.from_file(str(PAGE), default_timeout=60)
    reloaded.session_state.settings = at.session_state.settings
    reloaded.query_params["workspace"] = "dup"
    reloaded.run()
    assert not reloaded.exception
    assert [b for b in reloaded.button if b.label.startswith("Restore the 1 removed")]

    restore = next(b for b in at.button if b.label.startswith("Restore the 1 removed"))
    restore.click().run()
    assert not at.exception
    assert at.session_state["selected_idxmls"] == dataset["idxmls"]
    assert "idxml_selection_backup" not in json.loads((workspace / "params.json").read_text())
    assert not [b for b in at.button if b.label.startswith("Restore")]
