# Ferrion Software — Official Technical Documentation

**Version:** `0.1.0`  
**File Format:** `.frp` (Ferrion Pipeline, Schema v1)  
**Platforms:** Windows 10/11 (x86_64) · macOS (Apple Silicon arm64) · Linux (x86_64)  
**Website:** https://pochonnoah38.github.io/Ferrion-Software-web/  
**Contact:** ferrionsoftware@gmail.com  

> **Research & Educational Use Only:** Ferrion Software is distributed as proprietary freeware strictly for research, teaching, and exploratory bioinformatics/cheminformatics workflows. It is **not** a medical device and must **not** be used for clinical diagnosis, prognosis, or medical decision-making.

---

## Table of Contents

1. [Overview & Design Philosophy](#1-overview--design-philosophy)
2. [Architecture & Scientific Engines](#2-architecture--scientific-engines)
3. [Installation & Prerequisites](#3-installation--prerequisites)
4. [User Interface Guide](#4-user-interface-guide)
5. [Complete Node Reference (23 Nodes)](#5-complete-node-reference-23-nodes)
   - [Input Nodes (5)](#51-input-nodes-5)
   - [DNA / Genomics Operators (7)](#52-dna--genomics-operators-7)
   - [Chemistry & 3D Structural Operators (7)](#53-chemistry--3d-structural-operators-7)
   - [Advanced Operators (2)](#54-advanced-operators-2)
   - [Output & Visualization Nodes (2)](#55-output--visualization-nodes-2)
6. [Export Formats & Timestamped Runs](#6-export-formats--timestamped-runs)
7. [The `.frp` Workflow Format & Portable Paths (`${FRP_DIR}`)](#7-the-frp-workflow-format--portable-paths-frp_dir)
8. [Headless CLI Automation](#8-headless-cli-automation)
9. [Bundled Workflow Templates](#9-bundled-workflow-templates)
10. [Optional Gemini AI Copilot](#10-optional-gemini-ai-copilot)
11. [Privacy, Security & Licensing](#11-privacy-security--licensing)

---

## 1. Overview & Design Philosophy

**Ferrion Software** is a local-first, visual node-graph workflow engine for **DNA genomics**, **cheminformatics**, and **3D structural biology**, built as a lightweight (~5 MB) native desktop application in **Rust**.

Ferrion Software is designed to bridge the gap between:
- **Web-bound visual platforms** (e.g., Galaxy), which require hosting or uploading data to external servers, and
- **Code-only workflow engines** (e.g., Nextflow, Snakemake), which offer speed and reproducibility but create a steep barrier for wet-lab biologists, chemists, and students.

### Core Principles
- **Local-First & Offline:** All computations run locally on your machine. No biological files are ever uploaded to a remote server.
- **Deterministic DAG Execution:** Workflows are Directed Acyclic Graphs (DAGs) validated for cycles before execution and executed in topological order.
- **Validated Scientific Backends:** Core algorithms are delegated to established scientific libraries (`rust-bio`, `RDKit`, `Biopython`, `mendeleev`) rather than hand-rolled approximations.
- **Visual Design + Headless CLI:** Build and inspect pipelines visually, save them as portable `.frp` JSON files, and run them identically from the terminal (`ferrion execute workflow.frp`).

---

## 2. Architecture & Scientific Engines

Ferrion Software combines a compiled Rust core with an embedded Python scientific worker for cheminformatics and protein superposition:

| Domain | Library / Engine | License | Responsibilities |
| :--- | :--- | :--- | :--- |
| **Desktop UI & 3D Renderer** | `eframe` / `egui` (Rust) | MIT / Apache-2.0 | Material Design 3 canvas, dark/light themes, EN/FR/中文 UI, native interactive 3D PDB viewer |
| **Parallel Execution** | `rayon` (Rust) | MIT / Apache-2.0 | Multi-core parallel k-mer & pairwise sequence alignment |
| **DNA / Genomics** | `rust-bio` (`bio` v2) | MIT | FASTA/FASTQ parsing, reverse complement, GC content, Smith-Waterman alignment & `AlignmentOperation` (SNPs/Indels) |
| **Periodic Table** | `mendeleev` (Rust) | MIT | Official IUPAC atomic weights for all 118 elements |
| **Cheminformatics** | **RDKit** (Python worker) | BSD-3-Clause | SMILES sanitization, `LargestFragmentChooser` (salt stripping), `Uncharger`, Wildman-Crippen `MolLogP`, Ertl `TPSA`, Lipinski RO5, `ETKDGv3` + `MMFF94` 3D conformers, V2000 `.sdf` export, 2D `.svg` grid rendering, `rdMolAlign.GetBestRMS` |
| **Protein 3D Superposition** | **Biopython** (Python worker) | BSD-3-Clause | `Bio.PDB.Superimposer` (optimal Kabsch rotation + translation RMSD for proteins) |
| **OS Secret Vault** | `keyring` (Rust) | MIT / Apache-2.0 | Encrypted storage for optional Gemini API keys (Windows Credential Manager, macOS Keychain, Linux Secret Service) |

### Strict Scientific Backend Policy (RDKit & Biopython)
- DNA/genomics and basic PDB inspection run **100% natively in Rust** with zero external dependencies.
- When a pipeline uses a cheminformatics (`ImportSmiles`, `SmilesStandardize`, `LipinskiFilter`, `SmilesTo3D`) or 3D superposition (`Compare3D`) node, Ferrion invokes its embedded RDKit/Biopython worker via local Python 3.
- If `rdkit` or `biopython` is not yet installed in your Python environment, Ferrion logs a progress message in the Console and **automatically installs them via `pip`** instead of falling back to approximate calculations.

---

## 3. Installation & Prerequisites

### Windows (x86_64)
1. Download `FerrionSoftware-Setup-0.1.0.exe` from the website.
2. Run the installer (registers `.frp` file association and bundles `sample_data/` and `pipelines/templates/`).
3. Launch **Ferrion Software** from the Start Menu or Desktop shortcut.

### macOS (Apple Silicon arm64)
1. Download and unzip `FerrionSoftware-0.1.0-macos-arm64.zip`.
2. Drag `FerrionSoftware.app` to `/Applications` (or run from the extracted folder).
3. *First launch (unsigned binary):* Right-click → **Open** (or allow in *System Settings → Privacy & Security*).

### Linux (x86_64)
1. Download and extract `FerrionSoftware-0.1.0-linux-x86_64.tar.gz`.
2. Run `./ferrion` from the extracted directory (includes a `.desktop` launcher entry).

### Optional Prerequisite (Cheminformatics & Protein RMSD)
- **Python 3.9+** on `PATH` (only required for RDKit / Biopython nodes; packages auto-install on first use).

---

## 4. User Interface Guide

Ferrion Software is organized into four main areas:

1. **Top App Bar:**
   - **Run Pipeline:** Validates the DAG, syncs the current `.frp` file, and executes the workflow asynchronously without freezing the UI.
   - **Open `.frp` / Save `.frp`:** Load (`.frp`, legacy `.bfp`, `.json`) or save workflows with automatic `${FRP_DIR}` path relativization.
   - **Demo / New / Reset View:** Load the built-in DNA demo, start a blank canvas, or recenter the viewport.
   - **Console Toggle, Language (`EN` / `FR` / `中文`), and Theme (`Dark` / `Light`).**

2. **Left Node Palette (Resizable `230–340px`):**
   - Grouped into **Input**, **Operators** (tabbed into **DNA**, **Chemistry**, and **Advanced**), and **Output**.
   - **Drag and drop** any card onto the canvas, or **click** it to append a node.

3. **Interactive Node Canvas & Sub-Pipeline Tab Bar:**
   - **Connect nodes:** Drag from a right output port (`●`) to a left input port (`●`). Right-click any connector curve to delete it.
   - **Navigation & Editing:** Drag background to pan, scroll wheel to zoom, right-click drag for **box multi-select**, drag selected groups together, `Ctrl+C / X / V` to copy/cut/paste, `Ctrl+Z / Y` for full undo/redo, `Delete` to remove selected nodes.
   - **Apache Hop-Style Sub-Pipeline Tabs:** Double-click any **Sub-Pipeline (Function)** node to open it in a dedicated tab (`↳ SubPipeline ×`) next to the main pipeline tab. Edit its internal DAG using the full canvas, palette, and inspector.
   - **Live Status Badges:** Each node displays live `IN` / `OUT` counts and execution status (`Ready`, `OK`, or `Error`).

4. **Right Panel (`Inspector` & `Gemini AI` Tabs):**
   - **Inspector:** Configure the selected node's parameters, inspect upstream/downstream summaries, or interact with the embedded **3D PDB Viewer**.
   - **Gemini AI:** Optional natural-language pipeline builder (see Section 10).

5. **Bottom Execution Console:**
   - Real-time timestamped execution logs, error diagnostics, RDKit/Biopython setup status, and current `Ferrion Software v0.1.0 · frp schema v1` indicator.

---

## 5. Complete Node Reference (23 Nodes)

### 5.1 Input Nodes (5)

| Node | Tag | Purpose & Key Parameters |
| :--- | :--- | :--- |
| **Import (File)** | `IMPORT` | Loads DNA/RNA sequences from `.fasta`, `.fa`, `.fastq`, `.fq`, `.gz` (gzipped), or `.csv` (configurable ID/sequence columns). Automatically detects non-DNA CSV files (such as SMILES tables) and warns the user to use `Import SMILES`. |
| **Manual Input (DNA)** | `TEXT` | Paste raw DNA/RNA or multi-FASTA text directly into the Inspector without creating a file. |
| **Synthetic Generator** | `SIMUL` | Generates reproducible benchmark FASTQ reads with configurable read count, length, GC%, sequencing noise/error rate, and random seed. |
| **Import 3D (.pdb)** | `PDB IN` | Loads an experimental or predicted 3D molecular/protein structure from a `.pdb` file into the pipeline stream. |
| **Import SMILES** | `SMILES` | Reads small molecules from `.csv` (auto-detecting `smiles` / `name` columns) or `.smi` files for RDKit cheminformatics workflows. |

### 5.2 DNA / Genomics Operators (7)

| Node | Tag | Engine | Purpose & Key Parameters |
| :--- | :--- | :--- | :--- |
| **Quality Control (QC)** | `QC` | `rust-bio` | Computes sequence count, min/mean/max length, N50, GC%, and Phred quality metrics (mean Q, Q20%, Q30%) with configurable warning thresholds. |
| **Trimming / Filtering** | `TRIM` | Native Rust | Performs 3' low-quality base trimming (`trim_3prime_q`), min/max length filtering, mean Phred quality threshold, and maximum ambiguous `N%` filtering — with per-read traceability in PDF reports. |
| **Deduplicate (PCR)** | `DEDUP` | `rust-bio` | Removes exact or prefix-based PCR duplicates, optionally collapsing reverse-complement (`revcomp`) duplicates. |
| **Alignment / Search** | `ALIGN` | `rust-bio` + `rayon` | Multi-core k-mer pre-filtering + Smith-Waterman local pairwise alignment against a reference `.fasta` file. Configurable k-mer size, min identity %, match/mismatch/gap scores. Reports `Aln/Qry`, `Q.Pos`, and `R.Coords`. |
| **Variant Calling (.vcf)** | `VCF` | `rust-bio` | Extracts SNPs and Indels directly from `rust-bio` `AlignmentOperation` cigars against reference sequences. Filters by minimum depth (`DP`), allele frequency (`AF`), and alternate read count. |
| **Translate / ORF** | `ORF` | `rust-bio` | Scans 3 or 6 reading frames (`search_both_strands`) for Open Reading Frames (`ATG` → stop codon) above a minimum amino-acid length (`min_aa_length`), optionally outputting translated protein sequences. |
| **Motif / Restriction / PCR** | `MOTIF` | Native Rust | Searches IUPAC nucleotide motifs or restriction sites (e.g., `EcoRI` `GAATTC`, `BamHI`, `HindIII`, `NotI`), estimates melting temperature ($T_m$), and optionally performs in-silico restriction digestion. |

### 5.3 Chemistry & 3D Structural Operators (7)

| Node | Tag | Engine | Purpose & Key Parameters |
| :--- | :--- | :--- | :--- |
| **SMILES Standardization** | `STD` | **RDKit** | Sanitizes SMILES strings, strips counter-ions/salts (`LargestFragmentChooser`), neutralizes formal charges (`Uncharger`), and drops invalid valences. |
| **Descriptors & Lipinski RO5** | `RO5` | **RDKit** | Computes official `MolWt`, Wildman-Crippen `MolLogP`, Ertl `TPSA`, `HBD`, `HBA`, `RotatableBonds`, and molecular formula. Filters molecules by Lipinski Rule of 5 thresholds and `max_violations`. |
| **3D Generation (SMILES)** | `3D GEN` | **RDKit** | Generates 3D atomic coordinates using `ETKDGv3` distance geometry followed by `MMFF94` force-field energy minimization (`relaxation_steps`) and prepares a 3D preview conformer. |
| **Molecular Analysis** | `MOL` | `mendeleev` | Computes Hill molecular formula, IUPAC molar mass (g/mol), atom/residue/chain counts, elemental composition, and covalent bond-length statistics (Å) on 3D structures. |
| **3D Filter / Cleaning** | `MOL FLT` | Native Rust | Cleans `.pdb` structures by removing hydrogens, stripping crystallographic waters (`HOH`), filtering by chain ID, or filtering by minimum B-factor / pLDDT score. |
| **Contacts & H-Bonds** | `H-BOND` | Native Rust | Computes 3D inter-atomic spatial contacts and putative hydrogen bonds within a configurable distance cutoff (default `≤ 3.5 Å`), with an optional inter-chain-only mode. |
| **3D Comparison (RMSD)** | `RMSD` | **RDKit / Biopython** | Computes optimal 3D superposition RMSD (with rotation + translation): uses **Biopython `Bio.PDB.Superimposer`** (Kabsch alignment, Cα or all-atom) for proteins (`.pdb`) and **RDKit `rdMolAlign.GetBestRMS`** for small molecules. |

### 5.4 Advanced Operators (2)

| Node | Tag | Purpose & Key Parameters |
| :--- | :--- | :--- |
| **Sub-Pipeline (Function)** | `SUB` | Encapsulates an entire reusable sub-workflow inside a single node (supports nesting up to depth 8). Double-click to open and edit in an Apache Hop-style tab. |
| **External Tool / Script** | `EXEC` | Executes any local CLI tool or script (`python`, `samtools`, custom binary) using `{input}` and `{output}` placeholders and an optional working directory. |

### 5.5 Output & Visualization Nodes (2)

| Node | Tag | Purpose & Key Parameters |
| :--- | :--- | :--- |
| **Export (Output)** | `EXPORT` | Writes pipeline outputs to disk inside a timestamped run folder in 7 supported formats: `.pdf`, `.vcf`, `.sdf`, `.svg`, `.pdb`, `.fasta`, `.csv`. |
| **3D Structure (.pdb)** | `3D PDB` | Interactive native 3D viewer embedded in the Inspector. Supports **Backbone (Cα)**, **Ball & Stick**, and **Spacefill (CPK)** modes; **Rainbow (N→C)**, **Element (CPK)**, **Chain**, and **B-Factor / pLDDT** color palettes; hover atom inspection; and automatic **DNA → 3D B-DNA double helix** generation. |

---

## 6. Export Formats & Timestamped Runs

Every execution creates a dedicated, collision-free output folder named:
```text
<output_dir>/<Pipeline_Name>[_<Sample_ID>]_<YYYY-MM-DD_HH-MM-SS>/
```
Accented characters are automatically transliterated to ASCII for cross-platform filesystem safety.

| Format | Extension | Contents |
| :--- | :--- | :--- |
| **Lab Audit Report** | `.pdf` | Native embedded-font PDF report containing workflow audit steps, QC summary & vector charts, trimming traceability, alignment table, variant summary, and optional glossary |
| **Variant Call Format** | `.vcf` | Standard VCF v4.2 file with contig headers, `DP`/`AF` info fields, and SNP/Indel calls |
| **3D Chemical Structure** | `.sdf` | Standard V2000 SDF generated by RDKit (`Chem.MolToMolBlock`) with 3D coordinates and `<MW>`, `<LOGP>`, `<TPSA>`, `<HBD>`, `<HBA>`, `<LIPINSKI_VIOLATIONS>` property blocks |
| **2D Chemical Grid** | `.svg` | Publication-grade 2D vector depiction grid generated by RDKit (`AllChem.Compute2DCoords` + `Draw.MolsToGridImage`) |
| **3D Biomolecule** | `.pdb` | Cleaned `.pdb` structure or auto-generated 3D B-DNA double helix |
| **Sequences** | `.fasta` | Filtered/processed DNA or translated protein sequences |
| **Tabular Data** | `.csv` | Alignment hits, sequence summaries, or molecular descriptor tables |

---

## 7. The `.frp` Workflow Format & Portable Paths (`${FRP_DIR}`)

Workflows are saved as human-readable, Git-friendly JSON files with the `.frp` extension (legacy `.bfp` files remain supported on open).

### Schema Versioning
Every `.frp` file includes:
- `"schema_version": 1` — checked on load (including nested sub-pipelines). If a file was created by a newer schema version, Ferrion displays a clear upgrade notice instead of silently failing.
- `"ferrion_version": "0.1.0"` — records the exact version of Ferrion Software that saved the workflow.

### Automatic Portable Paths (`${FRP_DIR}`)
When saving a `.frp` file, Ferrion automatically normalizes all Windows backslashes (`\`) to universal forward slashes (`/`) and converts paths located within the `.frp` directory (or up to 2 parent folders) into portable `${FRP_DIR}` paths:
```json
{
  "schema_version": 1,
  "name": "NGS Quality & Alignment",
  "nodes": [
    {
      "id": 1,
      "kind": "Import",
      "params": {
        "type": "Import",
        "file_path": "${FRP_DIR}/../sample_data/sample_reads.fastq"
      }
    }
  ],
  "ferrion_version": "0.1.0"
}
```
At execution time (both GUI and CLI), `${FRP_DIR}` is transparently resolved to the actual folder containing the `.frp` file on Windows, macOS, or Linux — making workflows immediately shareable across operating systems.

---

## 8. Headless CLI Automation

The same `ferrion` binary supports headless execution for servers, scripts, and CI pipelines:

```bash
# Launch the desktop GUI
ferrion

# Open a specific .frp workflow directly in the GUI
ferrion pipelines/templates/01_ngs_quick_qc_report.frp

# Execute a .frp workflow headlessly (alias: `ferrion run`)
ferrion execute pipelines/templates/05_enterprise_multiomics_master_HARD.frp

# Print version or CLI help
ferrion --version
ferrion --help
```

- **Exit code `0`**: Pipeline completed with zero node errors.
- **Exit code `1`**: Invalid file, cycle detected, or one or more nodes failed.
- **Exit code `2`**: Missing CLI arguments.

---

## 9. Bundled Workflow Templates

Five runnable `.frp` templates are included in `pipelines/templates/` with every installation:

1. **`01_ngs_quick_qc_report.frp`** — Beginner: FASTQ Import → QC → Trimming → Export PDF Report.
2. **`02_pathogen_variant_calling_vcf.frp`** — Genomics: FASTQ → QC → Strict Trim → PCR Deduplication → Rust-Bio Alignment → Variant Calling → Export `.vcf` + `.pdf` + `.csv`.
3. **`03_cloning_orf_restriction_3d.frp`** — Molecular Biology: FASTA → 6-Frame ORF Translation + EcoRI Restriction Motif Search → 3D B-DNA Viewer & Export `.pdb` / `.fasta`.
4. **`04_drug_discovery_rdkit_lipinski.frp`** — Cheminformatics: 30-molecule SMILES CSV → RDKit Standardization → Lipinski RO5 Filter → ETKDGv3/MMFF94 3D Conformers → Export `.sdf` + 2D `.svg` grid.
5. **`05_enterprise_multiomics_master_HARD.frp`** — Advanced Showcase (25 nodes, 3 nested Sub-Pipelines): Runs three parallel tracks simultaneously — Genomics (Rust-Bio), Drug Discovery (RDKit), and 3D Structural Biology (Biopython Kabsch RMSD + H-bond contacts).

---

## 10. Optional Gemini AI Copilot

Ferrion Software includes an optional **Gemini AI** tab in the right panel:
- **BYOK (Bring Your Own Key):** Provide your own Google Gemini API key. It is stored encrypted in your OS Credential Store (`keyring`) — never in plaintext config files.
- **Strict Data Privacy:** Only the JSON node-graph schema and your text prompt are sent to the Gemini API. Your biological files (`.fastq`, `.fasta`, `.pdb`, `.csv`, `.sdf`) **never leave your computer**.
- **Deterministic Output:** Gemini does not execute arbitrary shell commands; it outputs a validated `.frp` node graph directly onto your canvas, fully tracked in `Ctrl+Z` undo history.

---

## 11. Privacy, Security & Licensing

- **Zero Telemetry:** Ferrion Software collects **no** usage analytics, telemetry, or crash reports.
- **Proprietary Freeware License (EULA):** Copyright © 2026 Noah Pochon, operating as Ferrion Software. Free for **Research and Educational Use Only**. Commercial, clinical, or diagnostic use is prohibited without a separate commercial license. See `LICENSE` / `EULA.txt`.
- **Third-Party Open-Source Licenses:** Full attributions and license notices for `rust-bio`, `RDKit`, `Biopython`, `mendeleev`, `egui`, `eframe`, `rayon`, and other dependencies are provided in `THIRD_PARTY_LICENSES.md`.
