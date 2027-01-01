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
2. [Architecture & Established Scientific Libraries](#2-architecture--established-scientific-libraries)
   - [2.1 Python Worker, Environment & Package Management](#21-python-worker-environment--package-management)
3. [Installation & Prerequisites](#3-installation--prerequisites)
4. [User Interface Guide](#4-user-interface-guide)
5. [Complete Node Reference (23 Nodes)](#5-complete-node-reference-23-nodes)
   - [5.1 Input Nodes (5)](#51-input-nodes-5)
   - [5.2 DNA / Genomics Operators (7) & Variant Calling Methodology](#52-dna--genomics-operators-7--variant-calling-methodology)
   - [5.3 Chemistry & 3D Structural Operators (7)](#53-chemistry--3d-structural-operators-7)
   - [5.4 Advanced Operators (2) & External Tool Risk Model](#54-advanced-operators-2--external-tool-risk-model)
   - [5.5 Output & Visualization Nodes (2)](#55-output--visualization-nodes-2)
6. [Export Formats & Timestamped Runs](#6-export-formats--timestamped-runs)
7. [The `.frp` Workflow Format & Portable Paths (`${FRP_DIR}`)](#7-the-frp-workflow-format--portable-paths-frp_dir)
8. [Headless CLI Automation](#8-headless-cli-automation)
9. [Bundled Workflow Templates](#9-bundled-workflow-templates)
10. [Optional Gemini AI Copilot](#10-optional-gemini-ai-copilot)
11. [Privacy, Security & Licensing](#11-privacy-security--licensing)
12. [Appendix A — Scientific Validation Report & Benchmarks](#appendix-a--scientific-validation-report--benchmarks)
13. [Appendix B — Security Whitepaper](#appendix-b--security-whitepaper)
14. [Appendix C — Reproducibility Guide (Multi-User & Classroom)](#appendix-c--reproducibility-guide-multi-user--classroom)

---

## 1. Overview & Design Philosophy

**Ferrion Software** is a local-first, visual node-graph workflow engine for **DNA genomics**, **cheminformatics**, and **3D structural biology**, built as a lightweight (~5 MB) native desktop application in **Rust**.

Ferrion Software targets the gap between:
- **Web-bound visual platforms** (e.g., Galaxy), which require hosting or uploading data to external servers, and
- **Code-only workflow engines** (e.g., Nextflow, Snakemake), which excel at large-scale cluster computing but present a steep barrier for wet-lab biologists, chemists, and students running targeted local analyses.

### Core Principles
- **Local-First & Offline Execution:** All computations run locally. No biological files are uploaded to any server.
- **Deterministic DAG Scheduling:** Workflows are Directed Acyclic Graphs (DAGs) validated for cycles before execution and scheduled in a deterministic topological order. *(Note: deterministic scheduling guarantees consistent node execution order, but does not by itself guarantee bit-for-bit scientific reproducibility across different OS/library versions — see [Appendix C](#appendix-c--reproducibility-guide-multi-user--classroom).)*
- **Established Scientific Libraries:** Core algorithmic operations are delegated to recognized scientific libraries (`rust-bio`, `RDKit`, `Biopython`, `mendeleev`) rather than hand-rolled approximations.
- **Visual Design + Headless CLI:** Design and inspect workflows visually, save them as portable `.frp` JSON files, and run them identically from the command line (`ferrion execute workflow.frp`).

---

## 2. Architecture & Established Scientific Libraries

Ferrion Software pairs a compiled Rust desktop/CLI binary with an embedded Python scientific worker (`rdkit_worker.py`, compiled into the binary via `include_str!`) for cheminformatics and 3D protein superposition:

| Domain | Library / Engine | License | Responsibilities |
| :--- | :--- | :--- | :--- |
| **Desktop UI & 3D Renderer** | `eframe` / `egui` 0.31 (Rust) | MIT / Apache-2.0 | Material Design 3 canvas, dark/light themes, EN/FR/中文 UI, native interactive 3D PDB viewer |
| **Parallel Execution** | `rayon` 1.x (Rust) | MIT / Apache-2.0 | Multi-core parallel k-mer indexing & pairwise sequence alignment |
| **DNA / Genomics** | `rust-bio` (`bio` 2.x) | MIT | FASTA/FASTQ parsing, reverse complement, GC content, Smith-Waterman local alignment (`Aligner::local`) & `AlignmentOperation` |
| **Periodic Table** | `mendeleev` 0.8 (Rust) | MIT | Official IUPAC atomic weights for all 118 elements |
| **Cheminformatics** | **RDKit** (Python worker) | BSD-3-Clause | SMILES sanitization, `LargestFragmentChooser` (salt stripping), `Uncharger`, Wildman-Crippen `MolLogP`, Ertl `TPSA`, Lipinski RO5, `ETKDGv3` + `MMFF94` 3D conformers, V2000 `.sdf` export, 2D `.svg` grid rendering, `rdMolAlign.GetBestRMS` |
| **Protein 3D Superposition** | **Biopython** (Python worker) | BSD-3-Clause | `Bio.PDB.Superimposer` (optimal Kabsch rotation + translation RMSD for `.pdb` proteins) |
| **OS Secret Vault** | `keyring` 3.x (Rust) | MIT / Apache-2.0 | Encrypted storage for optional Gemini API keys (Windows Credential Manager, macOS Keychain, Linux Secret Service) |

### 2.1 Python Worker, Environment & Package Management

DNA/genomics nodes and basic 3D `.pdb` inspection run **100% natively in Rust** with zero Python dependency. Python is invoked **only** when executing cheminformatics nodes (`ImportSmiles`, `SmilesStandardize`, `LipinskiFilter`, `SmilesTo3D`) or 3D superposition (`Compare3D`).

- **Interpreter Discovery:** On first invocation per session (cached via `OnceLock`), Ferrion probes the host `PATH` in order:
  - Windows: `python`, then `py -3`
  - macOS / Linux: `python3`, then `python`
- **Dependency Check:** Runs `<python> -c "import rdkit, Bio.PDB"`. If present, Ferrion uses the active Python environment immediately with **zero network access**.
- **Automatic Installation (First Use Only):** If Python 3 is found but `rdkit` or `biopython` is missing, Ferrion logs a status message in the Console and executes:
  ```bash
  <python> -m pip install --quiet rdkit biopython
  ```
- **Tested Reference Versions (v0.1.0):** Verified with **Python 3.14.6**, **RDKit 2026.09.3**, and **Biopython 1.89**.
- **Current Limitations & Version Locking (Transparency Notice):**
  - In v0.1.0, `pip install` installs into the discovered user/system Python environment **without** an isolated `venv` or pinned version lockfile.
  - On Linux distributions enforcing **PEP 668** (`externally-managed-environment`, e.g., Debian 12+, Ubuntu 24.04+), or on air-gapped/firewalled lab machines, automatic `pip install` may fail cleanly with an explicit stderr error message. **Recommended workaround for labs/classrooms:** pre-create a dedicated `venv` or `conda` environment with pinned `rdkit` and `biopython` versions and launch Ferrion from that activated environment.
  - **Strict Failure Policy:** Ferrion never silently falls back to approximate hand-rolled formulas if RDKit or Biopython is unavailable; the node fails explicitly and reports the exact Python/pip diagnostic.
  - *v0.1.1 Roadmap:* Managed isolated `.ferrion_venv` with pinned `rdkit==...` and `biopython==...` versions.

---

## 3. Installation & Prerequisites

- **Windows (x86_64):** Run `FerrionSoftware-Setup-0.1.0.exe` (registers `.frp` association and installs `sample_data/` + `pipelines/templates/`).
- **macOS (Apple Silicon arm64):** Unzip `FerrionSoftware-0.1.0-macos-arm64.zip` and move `FerrionSoftware.app` to `/Applications`. *(Unsigned v0.1.0 binary: right-click → Open on first launch.)*
- **Linux (x86_64):** Extract `FerrionSoftware-0.1.0-linux-x86_64.tar.gz` and run `./ferrion`.
- **Optional Prerequisite:** Python 3.9+ on `PATH` (only needed for RDKit / Biopython nodes).

---

## 4. User Interface Guide

1. **Top App Bar:** `Run Pipeline` (async execution with automatic `.frp` sync), `Open .frp` (accepts `.frp`, legacy `.bfp`, `.json`), `Save .frp`, `Demo`, `New`, `Reset View`, Console toggle, Language (`EN` / `FR` / `中文`), and Theme (`Dark` / `Light`).
2. **Left Node Palette (Resizable `230–340px`):** Categorized into **Input**, **Operators** (`DNA`, `Chemistry`, `Advanced`), and **Output**. Drag onto the canvas or click to add.
3. **Interactive Canvas & Sub-Pipeline Tab Bar:**
   - Drag right output port (`●`) → left input port (`●`) to connect; right-click connector to delete.
   - Pan, scroll-zoom, right-click box multi-select, group move, `Ctrl+C / X / V`, `Ctrl+Z / Y`, `Delete`.
   - **Apache Hop-Style Sub-Pipeline Tabs:** Double-click any `Sub-Pipeline (Function)` node to open and edit its internal DAG in a dedicated closable tab (`↳ SubPipeline ×`) alongside the main pipeline tab.
4. **Right Panel (`Inspector` & `Gemini AI`):** Node parameters, upstream/downstream data summaries, embedded 3D PDB viewer, and optional Gemini AI copilot.
5. **Bottom Execution Console:** Live execution logs, error messages, and `Ferrion Software v0.1.0 · frp schema v1` status bar.

---

## 5. Complete Node Reference (23 Nodes)

### 5.1 Input Nodes (5)

| Node | Tag | Purpose & Key Parameters |
| :--- | :--- | :--- |
| **Import (File)** | `IMPORT` | Loads `.fasta`, `.fa`, `.fastq`, `.fq`, `.gz`, or `.csv` (configurable ID/sequence columns). Detects non-DNA CSV files (e.g., SMILES tables) and warns the user to use `Import SMILES`. |
| **Manual Input (DNA)** | `TEXT` | Direct DNA/RNA or multi-FASTA text input. |
| **Synthetic Generator** | `SIMUL` | Generates seeded benchmark FASTQ reads (read count, length, GC%, error rate, RNG seed). |
| **Import 3D (.pdb)** | `PDB IN` | Loads an experimental or predicted 3D `.pdb` structure. |
| **Import SMILES** | `SMILES` | Reads small molecules from `.csv` or `.smi` files for RDKit workflows. |

### 5.2 DNA / Genomics Operators (7) & Variant Calling Methodology

| Node | Tag | Library | Purpose & Key Parameters |
| :--- | :--- | :--- | :--- |
| **Quality Control (QC)** | `QC` | `rust-bio` | Sequence count, min/mean/max length, N50, GC%, Phred mean Q, Q20%, Q30%. |
| **Trimming / Filtering** | `TRIM` | Native Rust | 3' low-quality base trimming (`trim_3prime_q`), min/max length, min mean Phred Q, max `N%`, with per-read traceability in PDF reports. |
| **Deduplicate (PCR)** | `DEDUP` | `rust-bio` | Exact or prefix-based PCR deduplication with optional `revcomp` collapsing. |
| **Alignment / Search** | `ALIGN` | `rust-bio` + `rayon` | K-mer diagonal voting (top-2 candidate reference windows, ±32 bp padding) followed by `rust-bio` `Aligner::local` Smith-Waterman alignment (linear gap model: `gap_open = 0`, `gap_extend = gap_penalty`). Reports identity %, score, `Aln/Qry`, `Q.Pos`, and `R.Coords`. |
| **Variant Calling (.vcf)** | `VCF` | `rust-bio` | Extracts candidate SNPs and Indels from upstream alignment operations (see detailed methodology & limitations below). |
| **Translate / ORF** | `ORF` | `rust-bio` | 3- or 6-frame ORF scanning (`ATG` → stop) above `min_aa_length`, optional protein sequence output. |
| **Motif / Restriction / PCR** | `MOTIF` | Native Rust | IUPAC motif & restriction site search (`EcoRI`, `BamHI`, `HindIII`, `NotI`), $T_m$ estimation, optional in-silico digest. |

#### Detailed Variant Calling Methodology & Limitations (Transparency Notice)
Ferrion's **Variant Calling** node is an **exploratory and educational pileup caller**, **not** a clinical or production-grade variant caller:
- **Extraction:** For every aligned read passing the upstream `Alignment` identity threshold, Ferrion walks the `rust-bio` `AlignmentOperation` trace:
  - `AlignmentOperation::Subst` → recorded as a single-nucleotide substitution (`REF → ALT`) at 1-based reference coordinate `POS`.
  - `AlignmentOperation::Ins` / `AlignmentOperation::Del` → recorded as insertion/deletion events anchored at the preceding reference coordinate.
- **Depth (`DP`) & Allele Frequency (`AF`):**
  - `DP` is counted as the number of aligned reads covering a given reference coordinate (`POS`).
  - `ALT_COUNT` is the number of reads supporting a specific alternate allele at `POS`.
  - `AF = ALT_COUNT / DP`.
  - A candidate variant is emitted to VCF v4.2 if and only if `DP >= min_depth`, `ALT_COUNT >= min_alt_count`, and `AF >= min_allele_freq`.
- **Known Scientific Limitations (vs. GATK HaplotypeCaller / FreeBayes / `bcftools`):**
  - **No base-quality likelihood model:** Phred base qualities at individual variant positions are not used to compute genotype likelihoods (`PL`/`GQ`).
  - **No local haplotype re-assembly or left-alignment normalization:** Complex or adjacent indels in homopolymers/repeats are not re-aligned or left-normalized (unlike `bcftools norm` or GATK).
  - **No strand-bias, mapping-quality (`MAPQ`), or somatic/germline diploid genotyping model.**
  - **Intended scope:** Targeted amplicons, plasmid/construct verification, teaching, and rapid exploratory screening — **never** clinical diagnostics or whole-genome cohort calling.

### 5.3 Chemistry & 3D Structural Operators (7)

| Node | Tag | Library | Purpose & Key Parameters |
| :--- | :--- | :--- | :--- |
| **SMILES Standardization** | `STD` | **RDKit** | Sanitization, salt/counter-ion stripping (`LargestFragmentChooser`), charge neutralization (`Uncharger`), valence verification. |
| **Descriptors & Lipinski RO5** | `RO5` | **RDKit** | Official `MolWt`, Wildman-Crippen `MolLogP`, Ertl `TPSA`, `HBD`, `HBA`, `RotatableBonds`, formula, and Lipinski RO5 filtering. |
| **3D Generation (SMILES)** | `3D GEN` | **RDKit** | `ETKDGv3` 3D conformer generation + `MMFF94` force-field optimization (`relaxation_steps`). |
| **Molecular Analysis** | `MOL` | `mendeleev` | Hill formula, IUPAC molar mass (g/mol), atom/residue/chain counts, covalent bond lengths (Å). |
| **3D Filter / Cleaning** | `MOL FLT` | Native Rust | Remove hydrogens, strip water (`HOH`), filter by chain ID or minimum B-factor / pLDDT. |
| **Contacts & H-Bonds** | `H-BOND` | Native Rust | Inter-atomic contacts and putative H-bonds within distance cutoff (default `≤ 3.5 Å`), optional inter-chain filter. |
| **3D Comparison (RMSD)** | `RMSD` | **RDKit / Biopython** | Optimal 3D superposition RMSD: **Biopython `Bio.PDB.Superimposer`** (Kabsch alignment, Cα or all-atom) for `.pdb` proteins; **RDKit `rdMolAlign.GetBestRMS`** for small molecules. |

### 5.4 Advanced Operators (2) & External Tool Risk Model

| Node | Tag | Purpose & Key Parameters |
| :--- | :--- | :--- |
| **Sub-Pipeline (Function)** | `SUB` | Reusable nested workflow node (max nesting depth: 8), editable in Apache Hop-style tabs. |
| **External Tool / Script** | `EXEC` | Executes a local binary or script (`program`, `args_template`, `working_dir`) substituting `{input}` and `{output}` with temporary files (`ferrion_ext_<ns>` in OS temp dir, automatically deleted after completion). |

#### Security Considerations for `External Tool / Script`
- **No Shell Interpolation:** Ferrion spawns the executable directly via Rust's `std::process::Command::new(program).args(...)` (not via `sh -c` or `cmd /C`), preventing implicit shell metacharacter injection in arguments.
- **Full User Privileges:** The spawned process inherits the **current OS user's permissions** and environment variables without container/sandbox isolation.
- **Untrusted `.frp` Warning:** Opening and running an `.frp` file from an untrusted third party that contains an `ExternalTool` node can execute arbitrary commands on your machine. **Always inspect `ExternalTool` nodes before executing unfamiliar `.frp` files.**
- *v0.1.1 Roadmap:* Mandatory interactive confirmation modal displaying the exact command and arguments before executing any `ExternalTool` node loaded from disk.

### 5.5 Output & Visualization Nodes (2)

- **Export (`EXPORT`):** Writes `.pdf`, `.vcf`, `.sdf`, `.svg`, `.pdb`, `.fasta`, or `.csv` into a timestamped run folder.
- **3D Structure (`3D PDB`):** Native interactive 3D viewer supporting **Backbone (Cα)**, **Ball & Stick**, **Spacefill (CPK)**; **Rainbow**, **Element (CPK)**, **Chain**, **B-Factor/pLDDT**; hover atom inspection; and DNA → 3D B-DNA double-helix generation.

---

## 6. Export Formats & Timestamped Runs

Every run writes into a timestamped directory (`<Pipeline_Name>[_<Sample_ID>]_<YYYY-MM-DD_HH-MM-SS>/`, ASCII-transliterated) supporting `.pdf` (embedded-font audit reports + vector charts), `.vcf` (v4.2), `.sdf` (RDKit V2000 + property tags), `.svg` (RDKit 2D vector grid), `.pdb`, `.fasta`, and `.csv`.

---

## 7. The `.frp` Workflow Format & Portable Paths (`${FRP_DIR}`)

`.frp` files are versioned JSON (`"schema_version": 1`, `"ferrion_version": "0.1.0"`). On save, Ferrion normalizes `\` → `/` and converts paths within the `.frp` directory (or up to 2 parent levels) to `${FRP_DIR}/...`, resolving them transparently at runtime in both GUI and CLI. Legacy `.bfp` files remain readable.

---

## 8. Headless CLI Automation

```bash
ferrion                                 # Launch desktop GUI
ferrion workflow.frp                    # Open .frp in GUI
ferrion execute workflow.frp            # Run headlessly (alias: `ferrion run`)
ferrion --version / --help              # Version & usage
```
Exit codes: `0` (success), `1` (execution/validation error), `2` (invalid CLI usage).

---

## 9. Bundled Workflow Templates

1. `01_ngs_quick_qc_report.frp` — FASTQ → QC → Trim → PDF Report.
2. `02_pathogen_variant_calling_vcf.frp` — FASTQ → QC → Trim → Dedup → Alignment → Variant Calling → VCF + PDF + CSV.
3. `03_cloning_orf_restriction_3d.frp` — FASTA → 6-Frame ORF + EcoRI Digest → 3D B-DNA & Export.
4. `04_drug_discovery_rdkit_lipinski.frp` — 30-molecule SMILES → RDKit Standardize → Lipinski RO5 → ETKDGv3/MMFF94 3D → SDF + 2D SVG.
5. `05_enterprise_multiomics_master_HARD.frp` — 25 nodes, 3 nested Sub-Pipelines, 3 parallel tracks (Rust-Bio + RDKit + Biopython).

---

## 10. Optional Gemini AI Copilot

Optional BYOK tab in the right panel: stores your Gemini API key in the OS encrypted keyring (`keyring`), sends **only** the JSON graph schema + prompt (never biological data files), outputs a validated `.frp` DAG (never executable shell code), and supports full `Ctrl+Z` undo.

---

## 11. Privacy, Security & Licensing

- **Zero Telemetry:** No analytics, telemetry, or crash reports are collected by the desktop application.
- **License:** Proprietary Freeware — Research & Educational Use Only (`LICENSE` / `EULA.txt`).
- **Third-Party Notices:** Full open-source license attributions in `THIRD_PARTY_LICENSES.md`.

---

## Appendix A — Scientific Validation Report & Benchmarks

The tables below report **exact node coverage and measured results from Ferrion Software's automated unit & integration test suite (`cargo test`, 15/15 passing, 0 warnings)**, explicitly separating tested nodes from nodes currently verified only manually or lacking external concordance benchmarks.

### A.1 Complete 23-Node Automated Test Coverage Matrix

Out of **23 total nodes**, **21 nodes** are exercised by automated tests in `cargo test` (`src/engine/mod.rs`), and **2 nodes** (`ManualInput`, `SyntheticGenerator`) are currently verified manually in the GUI (automated tests scheduled for v0.1.1):

| Category | Node | Covered by `cargo test`? | Test Function(s) |
| :--- | :--- | :---: | :--- |
| **Input (5)** | `Import` (FASTA/FASTQ/`.gz`/CSV) | Yes | `test_demo_pipeline_end_to_end`, `test_gzip_fastq_import`, `test_panel_respiratoire_s24_bfp` |
| | `ManualInput` | **No (GUI-only)** | Planned for v0.1.1 |
| | `SyntheticGenerator` | **No (GUI-only)** | Planned for v0.1.1 |
| | `ImportPdb` | Yes | `test_pdb_3d_loader`, `test_diazote_n2_chemistry_pipeline` |
| | `ImportSmiles` | Yes | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| **DNA Operators (7)** | `QualityControl` | Yes | `test_demo_pipeline_end_to_end`, `test_gzip_fastq_import` |
| | `Trimming` | Yes | `test_demo_pipeline_end_to_end`, `test_panel_respiratoire_s24_bfp` |
| | `Deduplicate` | Yes | `test_orf_motif_and_deduplicate_operators` |
| | `Alignment` | Yes | `test_demo_pipeline_end_to_end`, `test_panel_respiratoire_s24_bfp` |
| | `VariantCalling` | Yes | `test_variant_calling_and_vcf_export` |
| | `TranslateOrf` | Yes | `test_orf_motif_and_deduplicate_operators` |
| | `MotifSearch` | Yes | `test_orf_motif_and_deduplicate_operators` |
| **Chemistry & 3D (7)** | `SmilesStandardize` | Yes | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `LipinskiFilter` | Yes | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `SmilesTo3D` | Yes | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `MolecularAnalysis` | Yes | `test_diazote_n2_chemistry_pipeline` |
| | `MolecularFilter` | Yes | `test_diazote_n2_chemistry_pipeline` |
| | `MolecularContacts` | Yes | `test_contacts_rmsd_and_external_tool` |
| | `Compare3D` (RMSD) | Partial | Protein Kabsch RMSD tested (`test_contacts_rmsd_and_external_tool`); small-molecule `GetBestRMS` unit test planned for v0.1.1 |
| **Advanced (2)** | `SubPipeline` | Yes | `test_subpipeline_function_execution` |
| | `ExternalTool` | Yes | `test_contacts_rmsd_and_external_tool` |
| **Output (2)** | `Export` (`.pdf/.vcf/.sdf/.svg/.pdb/.fasta/.csv`) | Yes (7/7 formats) | `test_export_fasta_and_csv`, `test_fasta_to_pdb_export`, `test_variant_calling_and_vcf_export`, `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `ProteinViewer3D` | Partial | Data/B-DNA pipeline output tested (`test_fasta_to_pdb_export`); interactive 3D rendering verified manually in GUI |

### A.2 Per-Algorithm Verification Details

| Node / Operation | Algorithm | Library / Implementation | Key Test Parameters | Test Dataset | Expected Reference Result | Measured Ferrion Result | Validation Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Import & QC** | FASTA/FASTQ/`.gz` Phred & N50 | `rust-bio` (`bio::io`) | Auto format, gzip | `sample_reads.fastq` (12 reads), `test_reads.fastq.gz` | Exact read count, Phred Q20/Q30, GC% | Exact match | **Tested (Internal)** |
| **Trimming & Dedup** | 3' Phred trim + exact/revcomp dedup | Native Rust + `rust-bio::revcomp` | `min_len`, `min_q`, `revcomp=true` | Synthetic + `S24_R1_001.fastq` | Exact filtered read counts & revcomp collapse | Exact match | **Tested (Internal)** |
| **Pairwise Alignment** | K-mer seed + Smith-Waterman local | `rust-bio::alignment::pairwise::Aligner` | `k=11`, `+2/-1/-2`, `min_id=80%` | `sample_reads.fastq` vs `reference_genes.fasta` | High-identity mapping to expected target genes | Exact expected alignments | **Tested (Internal)** |
| **Variant Calling** | Alignment-op SNP/Indel pileup | `rust-bio::AlignmentOperation` | `DP≥1`, `AF≥0.2`, `alt≥1` | Synthetic mutated reads vs reference | Known synthetic SNP & Indel emitted in VCF v4.2 | Exact POS/REF/ALT emitted | **Tested (Internal); Not externally benchmarked (e.g., GIAB/NA12878)** |
| **SMILES Std & Lipinski** | Salt strip, Uncharger, Crippen LogP, Ertl TPSA | **RDKit 2026.09.3** | `RO5` (`MW≤500, HBD≤5, HBA≤10, LogP≤5`) | 30 known drugs (`molecules_smiles.csv`) | Aspirin `LogP≈1.31`, Caffeine `LogP≈-1.03 / TPSA≈61.82`, Ibuprofen `LogP≈3.07`, Diclofenac `LogP≈4.36` | Exact RDKit values; 30/30 valid V2000 `.sdf` + 2D `.svg` | **Tested (Internal vs. RDKit Reference)** |
| **3D Conformer Gen** | `ETKDGv3` + `MMFF94` | **RDKit 2026.09.3** | `relaxation_steps=100` | 30 drugs (`molecules_smiles.csv`) | Valid 3D coordinates in V2000 `.sdf` | 30/30 conformers generated & exported | **Tested (Internal)** |
| **Molecular Formula / Mass** | IUPAC elemental weight summation | `mendeleev 0.8` | Standard IUPAC weights | `diazote_n2.pdb` ($\text{N}_2$), `water_h2o.pdb` ($\text{H}_2\text{O}$) | $\text{N}_2$: `28.014 g/mol`, bond `≈1.10 Å` | Exact match | **Tested (Internal)** |
| **Protein 3D RMSD** | Optimal Kabsch superposition | **Biopython 1.89** (`Bio.PDB.Superimposer`) | `ca_only=true` | `demo_protein.pdb` (130 atoms, 32 res) vs 90°-rotated + translated copy | Rigid-body transform RMSD = `0.000 Å` | `RMSD < 0.001 Å` | **Tested (Internal)** |
| **Portable `.frp` & Schema** | `${FRP_DIR}` relativization + `schema_version` | Native Rust | `schema_version=1`, future `v99` rejection | `pipelines/portable_test.frp` | Universal `/` paths, clean execution, future version error | Exact match | **Tested (Internal)** |

### A.3 Measured Performance Benchmarks (Hardware, Dataset Sizes & Cold vs. Warm)

**Reference Hardware & Software Environment:**
- **CPU:** AMD Ryzen 5 3550H (4 physical cores / 8 logical threads)
- **RAM:** 13.9 GB
- **OS:** Microsoft Windows 11 Pro (`10.0.26300`)
- **Runtime:** `ferrion v0.1.0` (optimized release binary: `opt-level=3`, `lto=true`), Python `3.14.6`, RDKit `2026.09.3`, Biopython `1.89`

**Measured Results:**

| Benchmark | Workload / Dataset Size | Condition | Measured Time |
| :--- | :--- | :--- | :--- |
| **`05_enterprise_multiomics_master_HARD.frp`** (25 nodes, 3 nested sub-pipelines, 5 exported files: `.pdf`, `.vcf`, `.sdf`, `.svg`, `.pdb`) | `sample_reads.fastq` (12 reads) + `reference_genes.fasta` + `molecules_smiles.csv` (30 drugs, ETKDGv3/MMFF94) + `demo_protein.pdb` (130 atoms, 32 res) — 4 Python worker calls + Rust-Bio | **Warm** (`rdkit` & `biopython` already installed) | **`11.06 s`** engine (`11.17 s` wall clock) |
| **Pure-Rust DNA pipelines** (e.g., `01_ngs_quick_qc_report.frp`) | 12–25 targeted FASTQ reads, no Python worker invoked | **Warm / Cold** (no Python needed) | **`< 100 ms`** |
| **First-ever Chemistry/RMSD run (Cold)** | Any pipeline triggering `pip install --quiet rdkit biopython` | **Cold** (first use on a machine without RDKit/Biopython) | **Warm time + ~30–90 s** (network & wheel-cache dependent) |
| **Automated test suite (`cargo test`, debug build)** | 15 unit/integration tests (including 30-molecule RDKit 3D + SVG + SDF + Biopython RMSD) | **Warm** | **`10.34 s`** |

- **Planned External Benchmarks (v0.1.1+):** Large-scale FASTQ scaling curves (10k / 100k reads), concordance comparison against `bcftools` / `minimap2` on public amplicon datasets, and `PyMOL align` concordance on RCSB PDB homolog pairs (e.g., `1UBQ`, `1CRN`).

---

## Appendix B — Security Whitepaper

### B.1 Network Communications Matrix

| Feature | Destination | When Triggered | Data Transmitted |
| :--- | :--- | :--- | :--- |
| **Core App (DNA, PDB, 3D Viewer, Exports)** | *None* | Never | **0 bytes** (100% offline) |
| **Auto-install RDKit / Biopython** | `pypi.org` / `files.pythonhosted.org` (via `pip`) | First use of a chemistry/RMSD node *only if* `rdkit`/`biopython` are not installed | Standard `pip` package download request |
| **Optional Gemini AI Copilot** | `generativelanguage.googleapis.com` (HTTPS) | Only when the user enters an API key and clicks **Generate** | User prompt + `.frp` JSON graph schema (**never** FASTQ/FASTA/PDB/CSV/SDF file contents) |

### B.2 Credentials, Permissions & Local Storage
- **API Keys:** Stored exclusively in the OS native secret store (`keyring`: Windows Credential Manager / macOS Keychain / Linux Secret Service) — never written to `.frp` files or plaintext preferences.
- **Filesystem Access:** Reads only user-selected input files and writes only to user-configured export directories and temporary staging directories (`ferrion_ext_<ns>`) for `ExternalTool`.
- **Execution Privileges:** Runs as a standard unprivileged user process (no Administrator/root elevation required at runtime).

### B.3 Current Security Limitations (Transparent Disclosure)
1. **Unsigned Binaries (v0.1.0):** Windows `.exe` and macOS `.app` releases are not yet code-signed with an Authenticode / Apple Developer certificate, which triggers OS SmartScreen/Gatekeeper warnings and occasional static ML heuristic false positives on unsigned Inno Setup archives. Code signing and Apple Notarization are planned for production releases.
2. **Unsandboxed `ExternalTool` Node:** External commands run with the current user's OS privileges. Never run untrusted `.frp` files without inspecting `ExternalTool` nodes first.
3. **Closed-Source Binary Distribution:** Independent source audit is not currently possible via a public repository; SHA-256 checksums are published alongside CI-built release archives.

---

## Appendix C — Reproducibility Guide (Multi-User & Classroom)

A portable `.frp` file guarantees **workflow structure and cross-OS path portability**, but true scientific reproducibility also depends on matching **input data**, **parameters**, and **software/library versions**.

### C.1 Sharing a Reproducible Workflow Between Two Users / Labs (Windows ↔ macOS ↔ Linux)

1. **Organize a self-contained project folder:**
   ```text
   lab_project/
   ├── analysis.frp
   └── data/
       ├── sample_reads.fastq
       ├── reference_genes.fasta
       └── molecules.csv
   ```
2. **Save `analysis.frp` inside `lab_project/`:** Ferrion automatically rewrites all input paths inside `analysis.frp` to universal `${FRP_DIR}/data/...` paths (no `C:\Users\...` or backslashes).
3. **Record environment versions before sharing:**
   ```bash
   ferrion --version
   python -c "import rdkit, Bio; print('RDKit:', rdkit.__version__, 'Biopython:', Bio.__version__)"
   ```
4. **Verify input integrity (recommended):** Generate SHA-256 checksums of `data/*` and `analysis.frp`.
5. **Reproduce on the second machine (GUI or CLI):**
   - Extract `lab_project/` anywhere on macOS, Linux, or Windows.
   - Ensure the same Ferrion Software version (and matching `rdkit`/`biopython` versions if chemistry/RMSD nodes are used).
   - Open `analysis.frp` in Ferrion Software and click **Run Pipeline**, or run headlessly:
     ```bash
     ferrion execute lab_project/analysis.frp
     ```
   - Compare the generated `.vcf`, `.sdf`, `.csv`, and timestamped `.pdf` audit report (which records every node's exact parameters and execution order).

### C.2 Current Reproducibility Gaps & v0.1.1 Roadmap
- **Stochastic Conformers:** `ETKDGv3` uses RDKit's deterministic seed inside the worker, but major RDKit version upgrades can slightly shift 3D conformer coordinates or force-field energies.
- **Planned for v0.1.1 (`run_manifest.json`):** Every timestamped run folder will automatically include a `run_manifest.json` recording OS/arch, Ferrion version, `rust-bio` version, detected Python/RDKit/Biopython versions, exact `.frp` snapshot, and SHA-256 hashes of all input and output files.
