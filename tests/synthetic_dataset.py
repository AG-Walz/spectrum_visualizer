"""Small synthetic search output on disk: mzML and idXML files written with pyopenms.

The layout copies a real search pipeline with duplicate inputs (#122):

- mzml/syn_ref.mzML: 3 reference spectra (scan=1..3) of PEPTIDEK/2.
- mzml/query.mzML: 2 query spectra (scan=1..2) of PEPTIDEK/2.
- search/query_comet.idXML: intermediate file with both query PSMs.
- search/query_pout_filtered.idXML: final result with query scan=1 only.
- search/syn_ref_pout_filtered.idXML: the 3 reference PSMs.
- results/query_pout_filtered.idXML: symlink to the search/ file.

After the deduplication there are 2 query spectra and 3 references: 6 comparisons.
"""
from pathlib import Path

import numpy as np
import pyopenms as oms

PEPTIDE = "PEPTIDEK"
CHARGE = 2


def _fragment_mzs(sequence: str) -> list[float]:
    """Singly charged b and y ion m/z values of sequence."""
    generator = oms.TheoreticalSpectrumGenerator()
    spectrum = oms.MSSpectrum()
    generator.getSpectrum(spectrum, oms.AASequence.fromString(sequence), 1, 1)
    return [peak.getMZ() for peak in spectrum]


def write_mzml(path: Path, scan_count: int, seed: int) -> None:
    """Write scan_count MS2 spectra of PEPTIDE with random intensities and noise peaks."""
    rng = np.random.default_rng(seed)
    fragments = _fragment_mzs(PEPTIDE)
    precursor_mz = oms.AASequence.fromString(PEPTIDE).getMZ(CHARGE)
    experiment = oms.MSExperiment()
    for scan in range(1, scan_count + 1):
        mz = np.concatenate([fragments, rng.uniform(150.0, 900.0, 10)])
        intensity = rng.uniform(10.0, 1000.0, len(mz))
        order = np.argsort(mz)
        spectrum = oms.MSSpectrum()
        spectrum.setNativeID(f"scan={scan}")
        spectrum.setMSLevel(2)
        spectrum.setRT(60.0 * scan)
        precursor = oms.Precursor()
        precursor.setMZ(precursor_mz)
        precursor.setCharge(CHARGE)
        spectrum.setPrecursors([precursor])
        spectrum.set_peaks((mz[order], intensity[order]))
        experiment.addSpectrum(spectrum)
    oms.MzMLFile().store(str(path), experiment)


def write_idxml(path: Path, mzml_name: str, scans: list[int]) -> None:
    """Write one PSM of PEPTIDE/CHARGE for each scan; the run is mzml_name."""
    protein = oms.ProteinIdentification()
    protein.setIdentifier("run0")
    protein.setSearchEngine("Comet")
    protein.setPrimaryMSRunPath([mzml_name.encode()])
    peptides = []
    for scan in scans:
        identification = oms.PeptideIdentification()
        identification.setIdentifier("run0")
        identification.setMetaValue("spectrum_reference", f"scan={scan}")
        identification.setScoreType("q-value")
        identification.setHigherScoreBetter(False)
        identification.setRT(60.0 * scan)
        identification.setMZ(500.0)
        hit = oms.PeptideHit()
        hit.setSequence(oms.AASequence.fromString(PEPTIDE))
        hit.setCharge(CHARGE)
        hit.setScore(0.01)
        hit.setMetaValue("target_decoy", "target")
        identification.setHits([hit])
        peptides.append(identification)
    oms.IdXMLFile().store(str(path), [protein], peptides)


def build_dataset(root: Path, second_query_run: bool = False) -> dict:
    """Write the dataset under root; return {"idxmls": [...], "mzmls": [...]} as selected by a user.
    second_query_run adds mzml/query2.mzML with the same native IDs (scan=1..2) and
    peptidoform as query.mzML, and its final idXML: 2 more queries, 6 more comparisons (#129).
    """
    for folder in ("mzml", "search", "results"):
        (root / folder).mkdir(parents=True, exist_ok=True)
    write_mzml(root / "mzml" / "syn_ref.mzML", 3, seed=1)
    write_mzml(root / "mzml" / "query.mzML", 2, seed=2)
    write_idxml(root / "search" / "query_comet.idXML", "query.mzML", [1, 2])
    write_idxml(root / "search" / "query_pout_filtered.idXML", "query.mzML", [1])
    write_idxml(root / "search" / "syn_ref_pout_filtered.idXML", "syn_ref.mzML", [1, 2, 3])
    link = root / "results" / "query_pout_filtered.idXML"
    if not link.exists():
        link.symlink_to(root / "search" / "query_pout_filtered.idXML")
    dataset = {
        "idxmls": [str(root / "search" / "query_comet.idXML"),
                   str(root / "search" / "query_pout_filtered.idXML"),
                   str(root / "search" / "syn_ref_pout_filtered.idXML"),
                   str(link)],
        "mzmls": [str(root / "mzml" / "syn_ref.mzML"), str(root / "mzml" / "query.mzML")],
    }
    if second_query_run:
        write_mzml(root / "mzml" / "query2.mzML", 2, seed=3)
        write_idxml(root / "search" / "query2_pout_filtered.idXML", "query2.mzML", [1, 2])
        dataset["idxmls"].append(str(root / "search" / "query2_pout_filtered.idXML"))
        dataset["mzmls"].append(str(root / "mzml" / "query2.mzML"))
    return dataset
