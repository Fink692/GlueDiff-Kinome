# GlueDiff-Kinome
Structural evidence and interface analysis milestone.

Run with Python 3 (standard library only):
```sh
curl -fsSL https://files.rcsb.org/download/4HHB.pdb -o 4HHB.pdb
python interface.py 4HHB.pdb A B > result.json
```
benchmark.json records the input hash and observed alpha/beta hemoglobin contacts. This experimental structure exercises geometry only. The tool reads the first PDB model, ATOM records, alternate locations blank/A, and explicit heavy elements. Chain order determines the order in each residue pair. Distances use deposited coordinates without symmetry expansion. A contact count measures proximity only.

## Kinome data audit
[EMBL-EBI release](https://www.embl.org/news/science-technology/alphafold-database-to-integrate-kinase-data/) describes kinase-site annotations. A ranked pair needs independent coordinate provenance before use in a 3D dataset. Site trust describes a site ranking. Pair-specific structural confidence requires its own evidence. The proposed filtered corpus size is unverified. [AFDB downloads and licensing](https://www.alphafold.ebi.ac.uk/download) specify CC BY-NC 4.0 for Kinome data.

## Evidence limits
An alanine-created void supplies geometric information. It supplies neither a bound ligand pose nor a measured cooperativity label. Agreement between predicted poses or persistence in a simulation cannot establish phosphorylation, site specificity, or cellular effect. No Kinome training set, trained weights, validated compounds or synthesis routes are included.
