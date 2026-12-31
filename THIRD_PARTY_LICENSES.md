# Third-Party Licenses & Scientific Attributions

Ferrion Software relies on peer-reviewed, open-source scientific and system libraries. All third-party dependencies use permissive licenses compatible with both open-source and commercial distribution.

## Scientific Engines

### RDKit
- **Usage**: SMILES parsing & sanitization, salt/counter-ion stripping (`LargestFragmentChooser`), charge neutralization (`Uncharger`), Lipinski & Wildman-Crippen `MolLogP` / Ertl `TPSA` descriptors, 3D conformer generation (`ETKDGv3` + `MMFF94`), small-molecule optimal 3D RMSD (`rdMolAlign.GetBestRMS`), MDL V2000 `.sdf` export, and 2D `.svg` molecular grid rendering.
- **License**: BSD 3-Clause License
- **Source**: https://www.rdkit.org / https://github.com/rdkit/rdkit

### Biopython
- **Usage**: Optimal 3D protein superposition and Kabsch RMSD (`Bio.PDB.Superimposer`).
- **Citation**: Cock et al. (2009), *Biopython: freely available Python tools for computational molecular biology and bioinformatics*, Bioinformatics 25(11), 1422–1423.
- **License**: Biopython License / BSD 3-Clause License
- **Source**: https://biopython.org / https://github.com/biopython/biopython

### Rust-Bio (`bio`)
- **Usage**: Pairwise local Smith-Waterman alignment (`bio::alignment::pairwise::Aligner`), FASTA/FASTQ parsing (`bio::io`), DNA reverse complement (`bio::alphabets::dna::revcomp`), and GC content calculation (`bio::seq_analysis::gc`).
- **Citation**: Johannes Köster (2016), *Rust-Bio: a fast and safe bioinformatics library*, Bioinformatics 32(3), 444–446.
- **License**: MIT License
- **Source**: https://rust-bio.github.io

### mendeleev
- **Usage**: Official IUPAC atomic weights and periodic table data across all 118 chemical elements.
- **License**: MIT License
- **Source**: https://crates.io/crates/mendeleev

## UI & Core Rust Crates

- **egui / eframe** — MIT OR Apache-2.0 (https://github.com/emilk/egui)
- **rayon** — MIT OR Apache-2.0 (https://github.com/rayon-rs/rayon)
- **serde / serde_json** — MIT OR Apache-2.0 (https://serde.rs)
- **csv** — Unlicense OR MIT (https://github.com/BurntSushi/rust-csv)
- **flate2** — MIT OR Apache-2.0 (https://github.com/rust-lang/flate2-rs)
- **rfd** — MIT (https://github.com/PolyMeilex/rfd)
- **ureq** — MIT OR Apache-2.0 (https://github.com/algesten/ureq)
- **keyring** — MIT OR Apache-2.0 (https://github.com/hwchen/keyring-rs)
