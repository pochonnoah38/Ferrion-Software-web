<p align="center">
  <img src="logo.png" alt="Ferrion Software Logo" width="110" />
</p>

# Ferrion Software

**A fast, local-first, visual bioinformatics & molecular workflow builder written in pure Rust — with a built-in Gemini AI Pipeline Copilot.**

Ferrion Software bridges the gap between **Galaxy** (visual, but web-bound and heavy) and **Nextflow / Snakemake** (powerful, but terminal- and code-only). Design, run, and share reproducible pipelines with a clean **Material Design 3** node-graph interface, let **Gemini AI** build or edit your workflows in natural language, or execute saved `.frp` pipelines headlessly from the CLI.

---

## Built-in Gemini AI Pipeline Copilot

Ferrion Software integrates **Google Gemini (`gemini-2.5-flash`)** directly into the right-side panel so you can **create or modify entire pipelines from plain text**:

- *"Build a complete QC before/after + Q25 strict trimming + local alignment (>=95%) + PDF & CSV export pipeline."*
- *"Add a CSV export node connected to the last operator without removing existing nodes."*
- *"Create a DNA -> 3D B-DNA double helix pipeline from direct sequence input."*

**Privacy & Security by Design:**
- **OS-Encrypted API Key Storage (BYOK)**: Your Gemini API key is stored encrypted in your operating system's native vault (**Windows Credential Manager / macOS Keychain / Linux Secret Service**) — never in plaintext config files, `.frp` files, or logs.
- **Zero Biological Data Sent to the Cloud**: Only the `.frp` graph JSON structure is sent to Gemini. Your `.fastq`, `.fasta`, and `.pdb` files **never leave your machine**.
- **Full `Ctrl+Z` Undo**: Every AI-generated change is instantly reversible.

---

## Screenshots

### Multi-Omics Visual Pipeline & Sub-Pipelines
![Ferrion Software Multi-Omics Canvas](screenshots/bioforge_canvas_multiomics.jpg)

### Native 3D Protein & Molecule Viewer (`.pdb`)
![Ferrion Software 3D Protein Viewer](screenshots/protein_3d_viewer.png)

---

## Features

- **Visual DAG Canvas (Material Design 3 Dark & Light)**
  - Drag & drop nodes, Bézier connectors, pan/zoom, right-click marquee multi-select, group move & copy/cut/paste (`Ctrl+C/V/X`), `Ctrl+Z/Y` undo/redo, live `IN / OUT` flow badges.
  - Multilingual UI out of the box: **English, Français, 中文**.
- **Native Rust Bioinformatics & Molecular Engine (Zero External Dependencies)**
  - **Input Nodes**: File Import (`.fasta`, `.fastq`, `.csv`, `.pdb`, and `.gz` compressed), Direct DNA/FASTA Text Input, Synthetic FASTQ Read Generator (10–5,000 reads), 3D PDB Import.
  - **DNA Operators**: Quality Control (Phred Q20/Q30, N50, GC%, histograms & warnings), Trimming / Filtering (3' Phred trim, length & N% filters), Multi-core Local Alignment (`rayon` parallel k-mer seeding + Smith-Waterman, both strands).
  - **Molecular Chemistry Operators**: Molecular Analysis (Hill formula, IUPAC molar mass in g/mol, bond lengths in Å, 3D diameter), 3D Molecular Filter (strip H / water, filter by chain or B-factor/pLDDT).
  - **Output Nodes**: Export to `.pdf` (embedded TrueType report with vector charts & audit log), `.csv`, `.fasta`, `.pdb` (including automatic 3D B-DNA generation from DNA sequences), plus an **interactive 3D Protein/Molecule Viewer** (*Backbone Cα*, *Ball & Stick*, *Spacefill CPK*, *Rainbow / Element / Chain / B-Factor*).
- **Timestamped Reproducible Runs**: Every run writes outputs into its own `YYYY-MM-DD_HH-MM-SS[_SampleID]/` subfolder so previous runs are never overwritten.
- **Portable `.frp` Format + Headless CLI**: Save any visual workflow as a `.frp` file and execute it from scripts or servers without opening a window.

---

## Download & Quick Start

- **Website**: https://pochonnoah38.github.io/Ferrion-Software-web/
- **Windows Installer (64-bit)**: [Download FerrionSoftware-Setup-0.1.0.exe](downloads/FerrionSoftware-Setup-0.1.0.exe) *(macOS & Linux builds coming soon)*

### CLI Usage (`.frp` pipelines)
```bash
# Open a .frp pipeline in the visual editor
ferrion pipelines/panel_respiratoire_s24.frp

# Execute a .frp pipeline headlessly from the terminal
ferrion execute pipelines/panel_respiratoire_s24.frp

# Run a SMILES -> Lipinski -> 3D -> SDF/SVG cheminformatics pipeline (powered by RDKit)
ferrion execute pipelines/screening_smiles_lipinski_3d.frp
```

---

## Scientific Engines & Licenses

Ferrion Software delegates scientific calculations to peer-reviewed open-source libraries:
- **[RDKit](https://www.rdkit.org)** (BSD 3-Clause) — SMILES standardization, Wildman-Crippen LogP, Ertl TPSA, Lipinski Rule of 5, ETKDGv3 + MMFF94 3D conformers, `rdMolAlign.GetBestRMS`, SDF V2000 & 2D SVG rendering
- **[Biopython](https://biopython.org)** (BSD 3-Clause / Biopython License) — Optimal 3D protein superposition & Kabsch RMSD (`Bio.PDB.Superimposer`)
- **[Rust-Bio (`bio`)](https://rust-bio.github.io)** (MIT, Köster *Bioinformatics* 2016) — Smith-Waterman alignment, FASTA/FASTQ parsing, reverse complement & GC content
- **[mendeleev](https://crates.io/crates/mendeleev)** (MIT) — IUPAC atomic weights for all 118 elements

See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) for full attributions.

## License & Disclaimer

Proprietary End-User License Agreement (Freeware — Research & Educational Use Only, All Rights Reserved) — see [EULA.txt](EULA.txt).

> **Disclaimer**: *For Research and Educational Use Only — Not intended for clinical diagnosis or medical decisions.*
