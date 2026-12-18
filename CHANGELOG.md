# MSpecViz: Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### New Features

- Retention times of every match surfaced wherever matches are tabulated (#113):
  `query_rt`, `ref_rt` and the new `rt_delta` (query minus reference, blank for
  predicted references) in the Explore comparison summary and its per-peptide
  statistics and in `comparison_summary.{csv,xlsx}`; an RT column in the
  Explorer's PSM table and in the exported `psm.parquet`.
- Download buttons under the Explore mirror plot: PNG and SVG rendered by the
  same static backend the Export tab uses, plus the interactive plot as
  standalone HTML (#107).
- Load & Annotate is one page with one *Run analysis* button: it shows the inputs,
  a live preview of the target peptides found (and those not found), then indexes,
  looks up, loads and annotates in one run. The run continues in the background
  when you change pages (progress in the sidebar), can be cancelled, and each page
  reloads the new results by itself when it ends.
- *Find the mzML files* button: when PSMs have no matching selected mzML, the app
  searches the Setup mzML folder and the folders next to the idXML files and adds
  the files it finds.
- A warning on Load & Annotate, Explore and Export names the settings that changed
  after the last run, so outdated results are never shown silently.

### Performance

- idXML files are indexed once into `cache/idxml_index/` (shared by all
  workspaces, rebuilt only when a file changes). Peptide counts and lookups read
  the index instead of parsing every file again, also after a page reload.
- mzML spectra load without the whole-file metadata pass: 62 spectra from four
  2 GB example files load in 9 s instead of 90 s, with identical peaks,
  annotations and metrics. The CLI benefits too.
- The Setup page stays fast with hundreds of selected files (one click: 2.6 s to
  0.5 s with 767 files); `params.json` is written only when it changes.
- Explore summary plots are drawn at screen resolution and cached: unchanged
  reruns of the Comparison Metrics view drop from 12 s (one measure) or 86 s
  (seven measures) to under 0.1 s.
- Export history shows a run's plots only on request, and download buttons read
  their file only when clicked.
- Large Load & Annotate runs no longer stay at "Reading mzML files: 0/N" (#120).
  The grouping of PSMs by mzML file resolved each path once per PSM; it now
  resolves each distinct path once. For 294,000 PSMs: 2 s instead of hours.
- The query/reference comparison prepares each spectrum once and does only numpy
  work per pair (#125): 0.24 ms instead of 3.6 ms per pair, with the same values to
  the last bit.
- Duplicate inputs are removed before loading (#122): idXML paths that point to
  an already selected file, and PSMs of the same spectrum in several idXML files
  (the PSM from a `*filtered*` idXML is kept). The run summary and the CLI log
  tell how many were removed and why. A warning tells when the selection mixes
  `*filtered*` idXMLs with intermediate files of the same search, and a button
  keeps only the `*filtered*` files.
- The CLI reads the idXML index cache of the app, and has the new keys
  `mirror_plots` and `summary_plots` (`no_plots` stays as a short form) (#124).

### Fixes

- Mirror plots now span 0 m/z to the highest peak of the whole peptide group
  instead of just their own first and last peak, in the Explore view and in every
  exported PNG/SVG/PDF/HTML alike — so a peptide's plots can be flipped through,
  and compared against each other, without the axis rescaling underneath (#114).
- A failed or cancelled Load & Annotate run keeps the previous results instead of
  deleting them first.
- Opening the app in a new tab no longer clears the caches of every other user.
- openms_insight component caches moved from `exports/` to
  `<workspace>/component_cache/`, so the export ZIP holds only real exports.
- The Streamlit page smoke tests run again on Streamlit 1.6x (absolute
  `AppTest` paths).
- Switching workspace no longer shows "Calling st.rerun() within a callback is a
  no-op." (Streamlit 1.5x printed it on every switch).
- R² no longer stops the analysis with a ValueError when all matched intensities
  of a spectrum are identical; the value is NaN (#125).
- The Load & Annotate progress shows a "Grouping PSMs by mzML file" stage and the
  time of the last update (#121). The annotation stage counts query spectra, so
  the bar now reaches its end.
- Koina prediction is off in new workspaces, as `core/defaults.py` intends (it
  calls a web service). The Setup page fell back to "on", so runs called Koina
  without the user choosing it. Workspaces that saved a choice keep it.

### Usability

- The Setup file browsers list every sub-folder in one searchable dropdown,
  instead of 16 buttons with the rest reachable only by typing a path; hidden
  folders are left out, and the Up button is labelled.
- An empty folder explains how to find files (open a sub-folder, or include
  subdirectories).
- The sidebar names the active workspace ("Workspace: demo").
- Setup ends with what is still missing, or with the next step once all is set.
- Plain-language messages for empty Explore and Export pages, for peptides
  without a reference in Mirror Plots, and for not-yet-indexed idXML files.

### Removed

- The sidebar "image export format" setting, which no code read.
- The duplicate "Max peak labels" field on Setup (it stays on Explore and Export).
- Keys the app no longer reads are pruned from each workspace's `params.json`.

## v1.0.2 - [2026-07-01]

### New Features

- Summary plots sortable six ways — peptide name, PSM count, or median metric,
  each ascending or descending — driven by one shared options control shown
  identically on the Explore and Export tabs (#88) (`bc88e5f`).
- Per-peptide guide line across each summary-plot row so a label traces to its
  own box/ridge (#88) (`bc88e5f`).
- Individual file removal in the Setup file browser, with the current selection
  collapsed into a "Selected files" toggle so it stays compact (#88) (`aaf8b48`,
  `43b66f5`).
- Self-refreshing CPU/RAM usage chip pinned to the top-right header, visible on
  every page and while scrolling (#97) (`4724188`, `89ebe7e`).
- Entered peptide sequences revealed under the counter via a "Show peptides"
  toggle, so a precomputed workspace shows *which* peptides are loaded, not just
  how many (#90) (`7a0736d`).
- Parallel-workers slider capped at the host's available core count instead of a
  fixed maximum (#91) (`62d6c4a`).

### Fixes

- Mirror-plot PNG filenames are now unique per PSM (scan IDs embedded), so the
  number of exported plots per peptide matches the boxplot point count (#88)
  (`0f34a92`).
- CI environment now solves under strict channel priority: `conda-forge` is
  listed before `bioconda` and the Anaconda `defaults` channel is dropped, so
  `pyopenms`'s `libsvm`/`coinmp` dependencies resolve (`<pending>`).
- CI no longer errors on teardown: the `setup-micromamba` post-cleanup step
  (which failed with `ENOENT … micromamba-shell`) is disabled (`<pending>`).

## v1.0.1 - [2026-06-30]

### Features

- Sidebar bug-report and feature-request buttons; GitHub issue forms prefilled
  with a workspace/page/error snapshot (`3e89785`, `6e303c4`, `2ed6440`).
- Summary plots rendered per selected measure, with explore and export
  dispatching through one shared `SUMMARY_RENDERERS` source (#82) (`609721e`,
  `93bc4d0`).
- Source-aware file identity so same-basename idXML/mzML files can coexist (#72)
  (`cd4d2cb`).

### Fixes

- Stale/duplicate mzML paths no longer silently drop PSMs (dedupe by
  `(stem, size)`; hardened stem-fallback resolution) (`c15b61d`, `a027ff6`).
- Removed the deprecated dual-axis summary plot; deduped ridgeline/boxplot via a
  shared `_summary_panel` and relabeled the count axis (`7f84c27`, `6041fe9`).
- Dropped the internal sources column from the lookup results table (`cb40e0a`).

## v1.0.0 - [2026-06-17]

Initial release of MSpecViz is a peptide-spectrum match (PSM) analysis and visualization toolkit.
A pure-Python `core/` backend is shared by two interchangeable front ends: an
interactive Streamlit UI and a YAML-driven command line interface (CLI).

### `Added`

#### Architecture

- Pure-Python `core/` package with no front-end dependencies, consumed by both
  `streamlit_app/` and `cli/`.
- psm_utils `PSM`/`PSMList`-native data model streamed end-to-end.
- spectrum_utils ProForma annotation engine.
- Polars `LazyFrame`s feeding `openms_insight` components.
- Single-source `__version__` in `core/__init__.py`.

#### Peptide lookup & spectrum loading

- idXML peptide lookup with per-peptide PSM counting.
- Streaming mzML loader with native-ID resolution and `SpectrumLookup` fallback
  (handles 1-based Bruker/timsTOF native IDs).
- Best-spectrum selection by precursor m/z and retention-time proximity.
- Recursive directory scanning for idXML and mzML inputs.
- Parallel loading/search across all pipeline stages via joblib.

#### Annotation & metrics

- Theoretical fragment generation with internal-fragment ion support.
- 7 quantitative comparison metrics (cosine, R², spectral entropy, …) plus
  ion-match statistics.

#### Koina AI prediction

- Koina spectrum prediction (14 models) as fallback reference for unpaired
  spectra, with configurable model, collision energy, and instrument.

#### Visualization

- Plotly interactive mirror / single-spectrum plots via pyopenms-viz.
- Matplotlib static plots for batch export.
- Summary plots: dual-axis, ridgeline (seaborn/joypy), heatmap.
- Per-peak coloring from a shared `ION_COLORS` palette.

#### Export

- Versioned export directories with `run_settings.json` fingerprinting.
- Output formats: Parquet, CSV/XLSX, PNG/SVG/PDF, and interactive HTML.
- Parallel plot generation with RAM-backed tmpfs staging.
- Resumable Parquet caching at multiple pipeline stages.
- Plot gallery browser (grouped by peptidoform → reference), export-history
  browser, and ZIP download.

#### Streamlit UI (4-tab workflow)

- **Setup**: directory file browser, peptide picker with PSM count and min-PSM
  filter, annotation/Koina/performance settings.
- **Load & Annotate**: lookup, streaming annotation, metric computation.
- **Explore**: linked Interactive Explorer (Table + SequenceView + LinePlot +
  Heatmap), peptide-scoped Mirror Plots picker, Comparison Metrics view.
- **Export**: versioned exports, gallery, and history.
- Workspace persistence via `params.json`; `@st.fragment` isolation to minimize
  reruns; multi-instance support.

#### CLI

- Headless pipeline driven by a single YAML config (`config_example.yaml`).
- click-based interface with tqdm progress bars.
- idXML/mzML filter flags, `--no-plots`, and `--workers`.

#### Filtering

- `--idxml-filter` / `--mzml-filter` (and UI equivalents) matching against full
  paths to subset inputs.

#### Testing & CI

- pytest suite nested under `tests/core`, `tests/streamlit`, `tests/cli`,
  including GUI (`AppTest`) and pipeline characterization tests.
- GitHub Actions CI workflow.

#### Documentation

- `docs/` set (architecture, cli, export, metrics, settings) and a README with
  table of contents.

### `Dependencies`

| Dependency       | Note                                          |
| ---------------- | --------------------------------------------- |
| Python           | 3.11                                          |
| openms_insight   | 0.1.13 — linked Table/SequenceView/LinePlot   |
| streamlit        | >=1.48.0 — front-end UI                        |
| polars           | LazyFrame data model                          |
| psm_utils        | native PSM/PSMList model                       |
| spectrum_utils   | ProForma annotation                           |
| pyopenms         | spectrum I/O and lookup                        |
| pyopenms-viz     | Plotly mirror-plot rendering                   |
| koina            | AI spectrum prediction                        |
| joblib           | parallel pipeline stages                       |
| click / tqdm     | CLI interface and progress                    |
| seaborn / joypy  | summary plots                                 |
| ms_entropy       | spectral-entropy metric                       |
