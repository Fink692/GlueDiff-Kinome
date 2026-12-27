> **STATUS: ON ICE / FROZEN** — Preserved intact, paused while focusing on AgriStress Core, wafer-cert, and Hartarsky-Conjecture-Lean4.

# GlueDiff-Kinome
Structural evidence and interface analysis milestone.

Run with Python 3 (standard library only):
```sh
curl -fsSL https://files.rcsb.org/download/4HHB.pdb -o 4HHB.pdb
python interface.py 4HHB.pdb A B > result.json
```
benchmark.json records the input hash and observed alpha/beta hemoglobin contacts. This experimental structure exercises geometry only. The tool reads the first PDB model, ATOM records, alternate locations blank/A, and explicit heavy elements. Chain order determines the order in each residue pair. Distances use deposited coordinates without symmetry expansion. A contact count measures proximity only.

## Check a saved checkout offline

Run `python verify_frozen.py` with Python 3.10 or later. The
[read-only verifier](verify_frozen.py) compares 15 saved files with the byte
counts and SHA-256 digests from Git revision `3e2109f`. It treats the binary
as opaque bytes and converts CRLF to LF for text, including checkouts with
mixed line endings. It requires no optional libraries or network access.
Matching a local inventory checks file integrity only. It cannot establish
the origin of a file, reproduce a score or validate a model.

With pytest installed, run `python -m pytest -q tests` for the
[offline regression tests](tests/test_frozen.py). They exercise the
inventory, truncated and substituted files, unsafe paths and CLI failures.

## Kinome data audit
[EMBL-EBI release](https://www.embl.org/news/science-technology/alphafold-database-to-integrate-kinase-data/) describes kinase-site annotations. A ranked pair needs independent coordinate provenance before use in a 3D dataset. Site trust describes a site ranking. Pair-specific structural confidence requires its own evidence. The proposed filtered corpus size is unverified. [AFDB downloads and licensing](https://www.alphafold.ebi.ac.uk/download) specify CC BY-NC 4.0 for Kinome data.

## Evidence limits
An alanine-created void supplies geometric information. It supplies neither a bound ligand pose nor a measured cooperativity label. Agreement between predicted poses or persistence in a simulation cannot establish phosphorylation, site specificity, or cellular effect. No Kinome training set, trained weights, validated compounds or synthesis routes are included.

## Reproduce a saved report
Run `python verify_report.py benchmark.json 4HHB.pdb` or pass your own report and PDB file. It recomputes contacts using the chains and cutoff recorded in the report. Exit code 0 means the coordinate digest and calculated fields match, 1 lists discrepancies, and 2 indicates unreadable or invalid inputs. The check runs locally. It establishes repeatability under the recorded parameters, not independent validation of the algorithm.

## Experimental kinase geometry benchmark
Download [PDB 1ATP](https://files.rcsb.org/download/1ATP.pdb) and run `python benchmark_kinase.py 1ATP.pdb`. The mouse protein kinase A catalytic subunit (chain E) and inhibitor peptide (chain I) provide an experimental interface. The benchmark compares the grid implementation with exhaustive atom pairs using integer distances in thousandths of an angstrom. It checks exact residue-pair membership and atom-contact counts at four cutoffs. The deposited coordinates and atom inclusion conventions are shared. This tests contact enumeration on this structure. It does not measure phosphorylation or binding affinity.

## Try the kinase benchmark from a fresh checkout
With Git, curl, and Python 3 installed, run the following in a terminal. On Windows PowerShell use `curl.exe` for the download.

```sh
git clone https://github.com/Fink692/GlueDiff-Kinome.git
cd GlueDiff-Kinome
curl -fsSL https://files.rcsb.org/download/1ATP.pdb -o 1ATP.pdb
python benchmark_kinase.py 1ATP.pdb
```

At 6 angstroms the recorded result is 1,429 atom contacts and 101 residue pairs. For a trial on your own structure, substitute your PDB path and chain IDs in the interface command above. Keep private coordinates local. [Report an independent trial](https://github.com/Fink692/GlueDiff-Kinome/issues/new?template=independent-trial.md), including failures or a case where your current workflow was faster.

## PDBx/mmCIF coordinates
Install the optional parser with `python -m pip install -r requirements-cif.txt`. Pass an uncompressed deposited .cif or .mmcif file to either interface.py or verify_report.py. Use author chain identifiers (auth_asym_id). The reader selects the first listed model and ATOM records with alternate ID "." or "A". Reports hash the original file bytes. A PDB and a CIF can therefore reproduce identical geometry while retaining distinct input digests.

[View the automated 1ATP benchmark runs](https://github.com/Fink692/GlueDiff-Kinome/actions/workflows/benchmark.yml). Each run fetches the deposited coordinates and checks the input digest and all four cutoffs against the committed reference.

## Compare coordinate revisions
Run `python compare_interfaces.py before.pdb after.pdb A B --cutoff 6` to list gained and lost residue pairs, retained pair count, both atom-contact totals, and both coordinate hashes. Inputs can also be mmCIF with the optional parser. Use structures with corresponding author chain IDs and residue numbering. The comparison uses residue names, numbers and insertion codes directly. A renumbered residue or one missing from a deposited model can therefore appear as a changed contact.

## Frozen 50-entry retrospective pose pilot
The exact RCSB query and ordered IDs are in `benchmarks/rcsb50.json`. The cohort uses the first page of API results. It is a convenience sample. To repeat the run, install Gemmi, SciPy, RDKit, PyTorch, NumPy, Biopython and scikit-learn. Run:

```sh
python retrospective_pilot.py path/to/coordinate-cache
python retrospective_pose.py path/to/coordinate-cache
```

The pilot excludes entries with any human or unresolved protein source, then evaluates single deposited ligand instances against distinct protein entities in the first asymmetric-unit model. It records the first applicable exclusion for each instance, including incomplete CCD heavy-atom coverage and ambiguous ligand conformers. The two-chain criterion is geometric and can include crystal-packing contacts. The generalized `pocket_extractor.extract_reference(cif, dictionary)` takes a local coordinate file and the corresponding CCD CIF.

The pose test holds out connected entry groups sharing a Murcko scaffold or a protein sequence with at least 30% identity over at least 80% of the longer sequence. Each ligand has six rigid translations of 2 angstroms along Cartesian axes. The logistic regression uses clash fraction, four-angstrom contact fraction, mean capped nearest distance and minimum per-chain five-angstrom contact fraction. Two single-feature comparators use four-angstrom contact fraction and the fraction of atoms with a protein neighbor closer than two angstroms, respectively. Each fold fits on other groups only. This measures discrimination of these artificial translations in fixed coordinates; it does not estimate affinity or performance on realistic docking decoys.

## Second-chain development test

Run `python chain_ablation.py CACHE VINA_EXECUTABLE` against the frozen pilot cache, then `python ablation_summary.py`. This experiment also uses Open Babel Python bindings and the AutoDock Vina 1.2.7 executable. The script retrieves wwPDB validation XML as needed. It requires two contacting chains, ligand RSCC of at least 0.8, and membership of the ligand and protein subchains in a single assembly generation row with operator 1. The code handles the deposited coordinate frame; it does not expand crystallographic symmetry.

Three alternative poses per site are selected from seeded rigid transforms of the observed ligand. The alternatives must differ from the deposited atom coordinates by at least 2.5 angstroms RMSD in the deposited atom order and have no heavy atom closer than 2 angstroms to either selected protein chain. Candidates preserve internal ligand geometry. Chemically equivalent atom permutations, contacts with other cofactors and favorable energetics are not screened. The known crystal pose and preselected contacting chains supply privileged information. Vina re-scores the same rigid poses using local protein residues and Open Babel atom typing. This is a ranking test; none of the scorers here independently docks a ligand.

The primary readout is first place among four choices, with fractional credit for ties. Give each original held-out group with eligible sites equal weight and report both individual-chain comparisons. Small numbers of independent groups limit inference. The separate blinded partner protocol describes the stronger evaluation.
