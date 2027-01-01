# Ferrion Software — Official Technical Documentation

**Version:** `0.1.1` *(Trust, Security & Reproducibility Release)*  
**Publication Date:** 2027-01-01  
**File Format:** `.frp` (Ferrion Pipeline, Schema v1)  
**Platforms:** Windows 10/11 (x86_64) · macOS (Apple Silicon arm64) · Linux (x86_64)  
**Website:** https://pochonnoah38.github.io/Ferrion-Software-web/  
**Contact:** ferrionsoftware@gmail.com  

> **Research & Educational Use Only:** Ferrion Software is distributed as proprietary freeware strictly for research, teaching, and exploratory bioinformatics/cheminformatics workflows. It is **not** a medical device and must **not** be used for clinical diagnosis, prognosis, or medical decision-making.

---

## Table of Contents

1. [Overview & Positioning](#1-overview--positioning)
2. [Architecture & Established Scientific Libraries](#2-architecture--established-scientific-libraries)
   - [2.1 Isolated Python Environment (`.ferrion_venv`) & Compatibility Matrix](#21-isolated-python-environment-ferrion_venv--compatibility-matrix)
3. [Installation & Prerequisites](#3-installation--prerequisites)
4. [User Interface Guide](#4-user-interface-guide)
5. [Complete Node Reference (23 Nodes)](#5-complete-node-reference-23-nodes)
   - [5.1 Input Nodes (5)](#51-input-nodes-5)
   - [5.2 DNA / Genomics Operators (7), Alignment Limits & Variant Calling](#52-dna--genomics-operators-7-alignment-limits--variant-calling)
   - [5.3 Chemistry & 3D Structural Operators (7) & Exact Parameters](#53-chemistry--3d-structural-operators-7--exact-parameters)
   - [5.4 Advanced Operators (2) & `ExternalTool` Security Model](#54-advanced-operators-2--externaltool-security-model)
   - [5.5 Output & Visualization Nodes (2)](#55-output--visualization-nodes-2)
6. [Export Formats, Timestamped Runs & `run_manifest.json`](#6-export-formats-timestamped-runs--run_manifestjson)
7. [The `.frp` Workflow Format & Portable Paths (`${FRP_DIR}`)](#7-the-frp-workflow-format--portable-paths-frp_dir)
8. [Headless CLI Automation](#8-headless-cli-automation)
9. [Bundled Workflow Templates](#9-bundled-workflow-templates)
10. [Optional Gemini AI Copilot](#10-optional-gemini-ai-copilot)
11. [Privacy, Security & Licensing](#11-privacy-security--licensing)
12. [Appendix A — Scientific Validation Report & Real-Scale Benchmarks](#appendix-a--scientific-validation-report--real-scale-benchmarks)
13. [Appendix B — Security Whitepaper](#appendix-b--security-whitepaper)
14. [Appendix C — Reproducibility Guide (Multi-User & Classroom)](#appendix-c--reproducibility-guide-multi-user--classroom)

---

## 1. Overview & Positioning

**Ferrion Software** is a local-first, visual node-graph desktop application built in **Rust** for **targeted DNA genomics**, **cheminformatics**, and **3D structural biology**.

Ferrion Software is positioned as a **complementary desktop tool** — not a replacement for large-scale cluster engines (Nextflow, Snakemake) or institutional web platforms (Galaxy). It serves wet-lab biologists, chemists, students, and educators who need a fast (~5 MB) visual environment with local execution and CLI portability.

### Why Choose Ferrion Software?
- **Zero Infrastructure Setup:** Ships as a ~5 MB Windows Setup installer / native Rust executable (excluding optional Python/RDKit packages) — no Docker daemon, web server, or 400 MB JVM required.
- **Visual Clarity Without Sacrificing Reproducibility:** Inspect live IN/OUT counts at every step, encapsulate logic into tabbed Sub-Pipelines, and audit every run via automatic `run_manifest.json` SHA-256 checksums.
- **One Tool Across DNA, Chemistry & 3D:** Combine `rust-bio`, `RDKit`, and `Biopython` in a single `.frp` graph instead of stitching together disconnected scripts and viewers.
- **Classroom & Lab Ready:** Portable `${FRP_DIR}` paths let instructors and teams share self-contained workflow folders across Windows, macOS, and Linux.

### Core Principles
- **Local-First Analysis:** Core DNA, PDB, and 3D visualization computations execute locally on the user's machine. Optional features (one-time `.ferrion_venv` package installation from PyPI, optional Gemini AI Copilot) perform explicit outbound HTTPS requests documented in [Appendix B](#appendix-b--security-whitepaper).
- **Deterministic DAG Scheduling:** Workflows are Directed Acyclic Graphs (DAGs) validated for cycles before execution and scheduled in a deterministic topological order. *(Note: deterministic scheduling guarantees consistent node execution order, but does not by itself guarantee bit-for-bit scientific reproducibility across differing OS or library versions — see [Appendix C](#appendix-c--reproducibility-guide-multi-user--classroom).)*
- **Established Scientific Libraries:** Core algorithmic operations are delegated to recognized scientific libraries (`rust-bio`, `RDKit`, `Biopython`, `mendeleev`), with clear separation between external library calls and Ferrion's native Rust implementation.

---

## 2. Architecture & Established Scientific Libraries

The exact Rust dependency versions locked in `Cargo.lock` for **v0.1.1** are listed below alongside the clear separation of responsibilities:

| Domain | External Library (Exact Version) | License | External Library Responsibility | Ferrion Native Rust Responsibility |
| :--- | :--- | :--- | :--- | :--- |
| **Desktop UI & 3D** | `eframe` `0.31.1`, `egui` `0.31.1` | MIT / Apache-2.0 | Immediate-mode GUI rendering | Material Design 3 theme, DAG canvas, Apache Hop-style sub-pipeline tabs, interactive 3D PDB projection |
| **Parallelism** | `rayon` `1.12.0` | MIT / Apache-2.0 | Work-stealing thread pool | Parallel read alignment dispatch |
| **DNA / Genomics** | `bio` (`rust-bio`) `2.3.0`, `flate2` `1.2.0` | MIT / Apache-2.0 | FASTA/FASTQ parsing, `revcomp`, `gc_content`, `Aligner::local` Smith-Waterman & `AlignmentOperation` | K-mer diagonal pre-filter, 3' Phred trimming, PCR deduplication, multi-base Indel merging & VCF v4.2 formatting, ORF/motif scanning |
| **Molecular Chemistry** | `mendeleev` `0.8.4` | MIT / Apache-2.0 | Official IUPAC elemental atomic weights | Hill molecular formula, molar mass summation, PDB atom/residue/chain counting, Euclidean covalent bond lengths (Å), H-bond contact search |
| **Cheminformatics** | **RDKit** (pinned `2026.09.3`, Python worker) | BSD-3-Clause | SMILES sanitization, `LargestFragmentChooser`, `Uncharger`, `Descriptors.MolWt`, `Crippen.MolLogP`, `rdMolDescriptors.CalcTPSA`, `ETKDGv3` + `MMFF94`, V2000 `.sdf`, 2D `.svg` grid, `rdMolAlign.GetBestRMS` | JSON IPC bridge, Lipinski RO5 threshold filtering, `.frp` node orchestration |
| **Protein 3D RMSD** | **Biopython** (pinned `1.89`, Python worker) | BSD-3-Clause | `Bio.PDB.Superimposer` (optimal Kabsch rotation + translation) | PDB staging and RMSD report formatting |
| **Checksums & Vault** | `sha2` `0.10.9`, `keyring` `3.6.3`, `ureq` `3.6.1` | MIT / Apache-2.0 | SHA-256 hashing, OS credential manager bindings, HTTPS client | `run_manifest.json` generation, optional Gemini BYOK client |

### 2.1 Isolated Python Environment (`.ferrion_venv`) & Compatibility Matrix

DNA/genomics nodes and basic `.pdb` analysis run **100% natively in Rust** without Python. Python is invoked **only** when executing cheminformatics nodes (`ImportSmiles`, `SmilesStandardize`, `LipinskiFilter`, `SmilesTo3D`) or 3D superposition (`Compare3D`).

#### Discovery & Isolation Priority (v0.1.1)
1. **Managed Isolated `.ferrion_venv` (First Priority):** `%LOCALAPPDATA%\FerrionSoftware\.ferrion_venv` (Windows) or `~/.ferrion_venv` (macOS/Linux). If present and `import rdkit, Bio.PDB` succeeds, Ferrion uses it directly.
2. **Existing Lab/Conda Python (Read-Only):** If an active/system Python already has both `rdkit` and `biopython` installed, Ferrion uses it **read-only** and **never** runs `pip install` inside it.
3. **Automatic Isolated Creation (Never Mutates System/Conda Python):** If Python 3 is present but packages are missing, Ferrion creates an isolated virtual environment via `<python> -m venv <venv_dir>` (fully resolving Linux **PEP 668** `externally-managed-environment` restrictions) and installs pinned packages:
   ```bash
   <venv_python> -m pip install --quiet rdkit==2026.09.3 biopython==1.89
   ```
   If the exact pinned wheel is unavailable for a user's Python minor version, Ferrion falls back to the bounded range `rdkit>=2024.3,<2027` and `biopython>=1.83,<2.0`. *(Transparency note: when this fallback is triggered, the exact resolved versions are recorded in `run_manifest.json`, as minor numerical or 3D conformer differences may occur relative to the pinned reference versions.)*
4. **Strict Failure Policy:** Ferrion never silently falls back to hand-rolled approximations; if Python or packages cannot be initialized (e.g., offline machine without pre-installed environment), the node fails explicitly with the exact `stderr` diagnostic.

#### Python & RDKit Compatibility Matrix

| Component | Upstream Wheel Compatibility | Verified by Ferrion (v0.1.1) | Notes |
| :--- | :--- | :--- | :--- |
| **Ferrion Rust Core (DNA / PDB)** | *No Python required* | Native binary (`ferrion 0.1.1`) | 100% offline |
| **RDKit `2026.09.3` (PyPI wheels)** | Python 3.11 – 3.15 *(upstream)* | **Python `3.14.6`** + **RDKit `2026.09.3`** | Only Python `3.14.6` has been directly tested in v0.1.1 |
| **Biopython `1.89`** | Python 3.10 – 3.15 *(upstream)* | **Python `3.14.6`** + **Biopython `1.89`** | Installed alongside RDKit in `.ferrion_venv` |

---

## 3. Installation & Prerequisites

- **Windows (x86_64):** Run `FerrionSoftware-Setup-0.1.1.exe` (registers `.frp` association and bundles `sample_data/` + `pipelines/templates/`).
- **macOS (Apple Silicon arm64):** Unzip `FerrionSoftware-0.1.1-macos-arm64.zip` and move `FerrionSoftware.app` to `/Applications`. *(Unsigned binary: right-click → Open on first launch.)*
- **Linux (x86_64):** Extract `FerrionSoftware-0.1.1-linux-x86_64.tar.gz` and run `./ferrion`.
- **Optional Prerequisite:** Python 3.11–3.15 on `PATH` (only required for RDKit / Biopython nodes).

---

## 4. User Interface Guide

1. **Top App Bar:** `Run Pipeline`, `Open .frp` (`.frp`, legacy `.bfp`, `.json`), `Save .frp`, `Demo`, `New`, `Reset View`, Console toggle, Language (`EN` / `FR` / `中文`), and Theme (`Dark` / `Light`).
2. **Left Node Palette (Resizable `230–340px`):** Grouped into **Input**, **Operators** (`DNA`, `Chemistry`, `Advanced`), and **Output**.
3. **Interactive Canvas & Sub-Pipeline Tab Bar:** Drag output port (`●`) → input port (`●`), right-click connector to delete, right-click box multi-select, group move, `Ctrl+C/X/V`, `Ctrl+Z/Y`, `Delete`, and **Apache Hop-style tabs** (`↳ SubPipeline ×`) on double-clicking any `SubPipeline` node.
4. **Right Panel (`Inspector` & `Gemini AI`):** Node parameters, live upstream/downstream data summaries, embedded 3D PDB viewer, and optional Gemini AI copilot.
5. **Bottom Execution Console:** Live execution logs, security/manifest confirmations, and `Ferrion Software v0.1.1 · frp schema v1` status bar.

![Ferrion Software Multi-Omics Visual Pipeline Canvas — 25 node instances across 3 nested Sub-Pipelines (captured on v0.1.0 UI)](screenshots/ferrion_canvas_multiomics.png)

![Ferrion Software v0.1.1 Tabbed Sub-Pipeline Editor showing Apache Hop-style tabs (NGS_Preprocess_Fn & RDKit_LeadOpt_Fn)](screenshots/v011_subpipeline_tabs.png)

---

## 5. Complete Node Reference (23 Nodes)

### 5.1 Input Nodes (5)

| Node | Tag | Purpose & Key Parameters |
| :--- | :--- | :--- |
| **Import (File)** | `IMPORT` | Loads `.fasta`, `.fa`, `.fastq`, `.fq`, `.gz`, or `.csv`. Detects non-DNA CSV files (e.g., SMILES tables) and warns the user to use `Import SMILES`. |
| **Manual Input (DNA)** | `TEXT` | Paste raw DNA/RNA or multi-FASTA sequences directly. |
| **Synthetic Generator** | `SIMUL` | Generates deterministic seeded FASTQ reads (count, length, GC%, error rate, RNG seed). |
| **Import 3D (.pdb)** | `PDB IN` | Loads a `.pdb` structure into the pipeline stream. |
| **Import SMILES** | `SMILES` | Reads small molecules from `.csv` or `.smi` files for RDKit workflows. |

### 5.2 DNA / Genomics Operators (7), Alignment Limits & Variant Calling

| Node | Tag | Implementation | Purpose & Key Parameters |
| :--- | :--- | :--- | :--- |
| **Quality Control (QC)** | `QC` | `rust-bio` + Native Rust | Sequence count, min/mean/max length, N50, GC%, Phred mean Q, Q20%, Q30%. |
| **Trimming / Filtering** | `TRIM` | Native Rust | 3' Phred trimming (`trim_3prime_q`), min/max length, min mean Q, max `N%`. |
| **Deduplicate (PCR)** | `DEDUP` | `rust-bio::revcomp` + Native Rust | Exact or prefix-based PCR deduplication with optional reverse-complement collapsing. |
| **Alignment / Search** | `ALIGN` | `rust-bio` `Aligner::local` + `rayon` | K-mer diagonal voting (top-2 windows ±32 bp) + Smith-Waterman local alignment on both forward and reverse-complement strands. |
| **Variant Calling (.vcf)** | `VCF` | `rust-bio::AlignmentOperation` + Native Rust | Exploratory pileup SNP/Indel caller outputting VCF v4.2 (see exact rules & limits below). |
| **Translate / ORF** | `ORF` | `rust-bio` + Native Rust | 3- or 6-frame ORF scanning (`ATG` → stop) above `min_aa_length`, optional protein output. |
| **Motif / Restriction / PCR** | `MOTIF` | Native Rust | IUPAC motif & restriction site search (`EcoRI`, `BamHI`, `HindIII`, `NotI`), $T_m$ estimation, optional digest. |

#### Alignment Scope & Algorithmic Limits
- **Targeted / Exploratory Design:** Ferrion's aligner indexes reference k-mers, selects the **top-2 candidate reference windows** (±32 bp padding) by diagonal vote count, evaluates both forward and reverse-complement orientations, and runs `rust-bio` `Aligner::local` (linear gap model: `gap_open = 0`, `gap_extend = gap_penalty`).
- **Known Limits:**
  - **Repetitive sequences / multi-mapping:** Only the single highest-scoring alignment per read is retained; secondary/supplementary alignments are not emitted. Highly repetitive references can cause the true locus to fall outside the top-2 k-mer candidate windows before Smith-Waterman runs.
  - **Long indels & large genomes:** Reads with indels exceeding the ±32 bp window padding or whole-genome references (human chr1+) are outside the intended scope; use `minimap2` or `BWA-MEM2` for large-scale WGS.

#### Variant Calling Methodology, VCF v4.2 Format & Limitations (v0.1.1)
- **Multi-Base Indel Merging (Fixed in v0.1.1):** Consecutive `AlignmentOperation::Del` or `AlignmentOperation::Ins` operations in a read alignment are merged into a **single** multi-base VCF Indel event (e.g., a 3-bp deletion emits one `REF(4bp) -> ALT(1bp)` call rather than three 1-bp deletions).
- **VCF v4.2 Anchoring:** Indels at `pos > 1` are anchored on the preceding reference base. Indels starting at **position 1** (`y_pos == 0`) follow the VCF v4.2 rule and anchor on the base immediately following the event.
- **Depth (`DP`), Allele Frequency (`AF`) & Multi-Allelics:**
  - Reads failing the upstream `Alignment` identity threshold are excluded from both `DP` and `ALT_COUNT`.
  - Ambiguous `N` substitutions are ignored; all reads whose aligned span covers `POS` contribute to `DP`.
  - `AF = ALT_COUNT / DP`. Variants passing `DP >= min_depth`, `ALT_COUNT >= min_alt_count`, and `AF >= min_allele_freq` are emitted. Multi-allelic loci (e.g., `G->A` and `G->T` at the same `POS`) are emitted as distinct records.
- **Real VCF v4.2 Output Example (Generated by Ferrion):**
  ```vcf
  ##fileformat=VCFv4.2
  ##source=FerrionSoftware_v0.1.1
  ##INFO=<ID=DP,Number=1,Type=Integer,Description="Total read depth covering locus">
  ##INFO=<ID=AO,Number=1,Type=Integer,Description="Alternate allele observation count">
  ##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency (AO/DP)">
  #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
  CHR_TEST	10	.	GCTA	G	.	PASS	DP=8;AO=2;AF=0.2500
  CHR_TEST	16	.	G	A	.	PASS	DP=8;AO=2;AF=0.2500
  CHR_TEST	16	.	G	T	.	PASS	DP=8;AO=2;AF=0.2500
  CHR_TEST	20	.	G	GGGG	.	PASS	DP=8;AO=2;AF=0.2500
  ```
- **Explicit Limitations (Not Equivalent to GATK / FreeBayes / `bcftools`):** No per-base Phred likelihood model (`PL`/`GQ`), no local haplotype re-assembly, no left-alignment repeat normalization (`bcftools norm`), and no strand-bias or diploid genotyping model. Intended strictly for exploratory, amplicon, and educational use.

### 5.3 Chemistry & 3D Structural Operators (7) & Exact Parameters

| Node | Tag | External Library | Ferrion Native Code | Exact Algorithmic Parameters |
| :--- | :--- | :--- | :--- | :--- |
| **SMILES Standardization** | `STD` | RDKit `MolStandardize` | JSON IPC & stats | `rdMolStandardize.LargestFragmentChooser()`, `rdMolStandardize.Uncharger()`, `Chem.SanitizeMol`; preserves input stereochemistry; no tautomer canonicalization; invalid SMILES dropped if `drop_invalid_valence=true` |
| **Descriptors & Lipinski RO5** | `RO5` | RDKit `Descriptors` / `Crippen` / `rdMolDescriptors` | Lipinski RO5 threshold filter | `Descriptors.MolWt`, `Crippen.MolLogP`, `rdMolDescriptors.CalcTPSA`, `CalcNumHBD`, `CalcNumHBA`, `CalcNumRotatableBonds`, `CalcMolFormula` |
| **3D Generation (SMILES)** | `3D GEN` | RDKit `AllChem` | PDB/SDF export routing | Single conformer per molecule via `AllChem.ETKDGv3()` (`randomSeed=0xF00D`), followed by `AllChem.MMFFOptimizeMolecule(maxIters=relaxation_steps)` (fallback to `UFFOptimizeMolecule` if MMFF parameters unavailable); invalid conformers logged |
| **Molecular Analysis** | `MOL` | `mendeleev 0.8.4` (atomic weights only) | Hill formula, molar mass sum, atom/residue/chain counts, Euclidean covalent bond lengths | Covalent bonds inferred by inter-atomic distance cutoff |
| **3D Filter / Cleaning** | `MOL FLT` | *None* | Native Rust PDB filtering | Remove H, strip `HOH` water, chain filter, min B-factor/pLDDT |
| **Contacts & H-Bonds** | `H-BOND` | *None* | Native Rust spatial distance search | Cutoff `max_distance_angstrom` (default `3.5 Å`), optional `inter_chain_only` |
| **3D Comparison (RMSD)** | `RMSD` | **Biopython `Bio.PDB.Superimposer`** (proteins) / **RDKit `rdMolAlign.GetBestRMS`** (small molecules) | PDB/ligand routing & stats | Optimal rigid-body superposition (Kabsch for proteins, symmetry-aware for ligands) |

### 5.4 Advanced Operators (2) & `ExternalTool` Security Model

- **Sub-Pipeline (`SUB`):** Reusable nested DAG node (max depth 8), editable in Apache Hop-style tabs.
- **External Tool / Script (`EXEC`):** Executes a local executable via Rust's `std::process::Command::new(program).args(...)` (no implicit shell interpolation) using `{input}` / `{output}` temp files (`ferrion_ext_<ns>`).
  - **Blocked by Default (v0.1.1):** Any pipeline containing an `ExternalTool` node is **refused by default** unless explicitly approved:
    - **GUI:** Opens a mandatory warning modal displaying the exact **Node**, **Command + Arguments**, and **Working Directory** for every `ExternalTool` (including inside nested `SubPipeline`s) before execution.
    - **CLI:** Requires the explicit `--allow-external` flag (`ferrion execute --allow-external workflow.frp`).
  - **Unsandboxed Warning:** Even without shell interpolation, an approved executable runs with the **current OS user's privileges**. Never approve `ExternalTool` commands from untrusted `.frp` files.

![Ferrion Software v0.1.1 Mandatory ExternalTool Security Confirmation Modal displaying exact command and arguments before execution](screenshots/v011_external_tool_modal.jpg)

### 5.5 Output & Visualization Nodes (2)

- **Export (`EXPORT`):** Writes `.pdf`, `.vcf`, `.sdf`, `.svg`, `.pdb`, `.fasta`, or `.csv` into a timestamped run folder.
- **3D Structure (`3D PDB`):** Native interactive 3D viewer (Backbone, Ball & Stick, Spacefill CPK; Rainbow, Element, Chain, B-Factor/pLDDT; hover atom inspection; DNA → 3D B-DNA double helix).

![Ferrion Software v0.1.1 Native Rust 3D PDB Viewer Inspector displaying Human Ubiquitin (1UBQ, 660 atoms)](screenshots/v011_viewer3d_inspector.png)

---

## 6. Export Formats, Timestamped Runs & `run_manifest.json`

Every execution creates a timestamped run folder (`<Pipeline_Name>[_<Sample_ID>]_<YYYY-MM-DD_HH-MM-SS>/`) and automatically writes **`run_manifest.json`** alongside the exported files (`.pdf`, `.vcf`, `.sdf`, `.svg`, `.pdb`, `.fasta`, `.csv`):

![Ferrion Software v0.1.1 completed 8-node NGS Variant Calling run (92 ms) with live IN/OUT badges and automatic run_manifest.json log](screenshots/v011_execution_manifest.png)

*Illustrative `run_manifest.json` schema example (distinct from the 92 ms run captured above):*

```json
{
  "manifest_version": 1,
  "ferrion_version": "0.1.1",
  "workflow": {
    "name": "NGS Quality & Alignment",
    "schema_version": 1,
    "file": "pipelines/templates/01_ngs_quick_qc_report.frp",
    "sha256": "<64-hex-char SHA-256>"
  },
  "environment": {
    "os": "windows",
    "arch": "x86_64",
    "cpu_threads": 8,
    "ferrion_version": "0.1.1",
    "git_commit": "<10-char commit hash>",
    "python": {
      "interpreter": ".../.ferrion_venv/Scripts/python.exe",
      "isolated_venv": true,
      "python_version": "3.14.6",
      "rdkit_version": "2026.09.3",
      "biopython_version": "1.89"
    }
  },
  "inputs": [{ "path": "...", "bytes": 4210, "sha256": "..." }],
  "outputs": [{ "path": "...", "bytes": 148200, "sha256": "..." }],
  "execution": {
    "start_epoch_ms": 1798799000000,
    "end_epoch_ms": 1798799000120,
    "duration_ms": 120,
    "status": "success",
    "external_tools_allowed": false,
    "node_count": 5,
    "edge_count": 4
  }
}
```

---

## 7. The `.frp` Workflow Format & Portable Paths (`${FRP_DIR}`)

`.frp` files are versioned JSON (`"schema_version": 1`, `"ferrion_version": "0.1.1"`). On save, Ferrion normalizes `\` → `/` and converts paths within the `.frp` directory (or up to 2 parent levels) to `${FRP_DIR}/...`, resolving them transparently at runtime in both GUI and CLI. Legacy `.bfp` files remain readable.

---

## 8. Headless CLI Automation

```bash
ferrion                                            # Launch desktop GUI
ferrion workflow.frp                               # Open .frp in GUI
ferrion execute workflow.frp                       # Run headlessly (ExternalTool blocked)
ferrion execute --allow-external workflow.frp      # Run headlessly with ExternalTool approved
ferrion --version / --help                         # Version & usage
```
Exit codes: `0` (success), `1` (error or blocked `ExternalTool`), `2` (invalid CLI usage).

---

## 9. Bundled Workflow Templates

1. `01_ngs_quick_qc_report.frp` — FASTQ → QC → Trim → PDF Report.
2. `02_pathogen_variant_calling_vcf.frp` — FASTQ → QC → Trim → Dedup → Alignment → Variant Calling → VCF + PDF + CSV.
3. `03_cloning_orf_restriction_3d.frp` — FASTA → 6-Frame ORF + EcoRI Digest → 3D B-DNA & Export.
4. `04_drug_discovery_rdkit_lipinski.frp` — 30-molecule SMILES → RDKit Standardize → Lipinski RO5 → ETKDGv3/MMFF94 3D → SDF + 2D SVG.
5. `05_enterprise_multiomics_master_HARD.frp` — 25 nodes, 3 nested Sub-Pipelines, 3 parallel tracks (Rust-Bio + RDKit + Biopython).

---

## 10. Optional Gemini AI Copilot

- **Data Transmission Disclosure:** Ferrion does not automatically upload the contents of biological input files. When Gemini Copilot is explicitly used, the workflow JSON graph and user-provided prompt are transmitted over HTTPS to Google's Gemini API (`generativelanguage.googleapis.com`). These may contain user-defined metadata, sample IDs, file paths, or other information entered into the workflow. Users should inspect this information before sending it.
- **Credential Storage:** API keys are saved via protected storage through the operating system's native credential manager (`keyring 3.6.3`: Windows Credential Manager, macOS Keychain, Linux Secret Service).
- **No Arbitrary Shell Execution:** Gemini outputs a `.frp` JSON graph only, tracked in `Ctrl+Z` undo history. Any `ExternalTool` node generated in a graph remains blocked by default until explicitly approved.

---

## 11. Privacy, Security & Licensing

- **Telemetry Statement:** Ferrion Software contains no analytics SDK, telemetry endpoint, or crash-reporting service in its desktop/CLI binary. Users can independently verify zero unsolicited traffic with an OS firewall or packet capture (`Wireshark` / `Little Snitch`) during offline runs.
- **Academic & Research License:** Proprietary Freeware — free for academic, educational, and non-commercial research use (`LICENSE` / `EULA.txt`).
- **Commercial & Institutional Licensing:** Commercial use, code-signed enterprise builds, institutional deployment, and priority support are available under a separate commercial license — contact `ferrionsoftware@gmail.com`.
- **Third-Party Notices:** Full open-source license attributions in `THIRD_PARTY_LICENSES.md`.

---

## Appendix A — Scientific Validation Report & Real-Scale Benchmarks

### A.1 Node-Type Coverage Matrix (23 Node Types Exercised Across 19 Automated Tests — 0 Warnings)

All **23 nodes** are exercised in Ferrion Software v0.1.1's automated test suite (`22` fully tested in `cargo test`; `1` node — `ProteinViewer3D` — has its data/B-DNA pipeline output verified in `cargo test` and its interactive GPU rendering verified manually in GUI):

| Category | Node | Coverage | Test Function(s) |
| :--- | :--- | :---: | :--- |
| **Input (5)** | `Import` (FASTA/FASTQ/`.gz`/CSV) | Full | `test_demo_pipeline_end_to_end`, `test_gzip_fastq_import`, `test_panel_respiratoire_s24_bfp` |
| | `ManualInput` | Full | `test_manual_input_and_synthetic_generator_nodes` |
| | `SyntheticGenerator` (seeded determinism) | Full | `test_manual_input_and_synthetic_generator_nodes` |
| | `ImportPdb` | Full | `test_pdb_3d_loader`, `test_diazote_n2_chemistry_pipeline` |
| | `ImportSmiles` | Full | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| **DNA (7)** | `QualityControl` | Full | `test_demo_pipeline_end_to_end`, `test_gzip_fastq_import`, `test_manual_input_and_synthetic_generator_nodes` |
| | `Trimming` | Full | `test_demo_pipeline_end_to_end`, `test_panel_respiratoire_s24_bfp` |
| | `Deduplicate` | Full | `test_orf_motif_and_deduplicate_operators` |
| | `Alignment` | Full | `test_demo_pipeline_end_to_end`, `test_panel_respiratoire_s24_bfp` |
| | `VariantCalling` (SNPs, merged 3-bp DEL/INS, multi-allelics) | Full (Internal) | `test_variant_calling_and_vcf_export`, `test_variant_caller_multibase_indel_and_multiallelic` |
| | `TranslateOrf` | Full | `test_orf_motif_and_deduplicate_operators` |
| | `MotifSearch` | Full | `test_orf_motif_and_deduplicate_operators` |
| **Chem & 3D (7)** | `SmilesStandardize` | Full | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `LipinskiFilter` | Full | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `SmilesTo3D` | Full | `test_smiles_30_molecules_lipinski_3d_sdf_svg` |
| | `MolecularAnalysis` | Full | `test_diazote_n2_chemistry_pipeline` |
| | `MolecularFilter` | Full | `test_diazote_n2_chemistry_pipeline` |
| | `MolecularContacts` | Full | `test_contacts_rmsd_and_external_tool` |
| | `Compare3D` (Biopython Kabsch + RDKit `GetBestRMS`) | Full | `test_contacts_rmsd_and_external_tool`, `test_rdkit_small_molecule_getbestrms` |
| **Advanced (2)** | `SubPipeline` | Full | `test_subpipeline_function_execution` |
| | `ExternalTool` (default block + explicit approval) | Full | `test_contacts_rmsd_and_external_tool` |
| **Output (2)** | `Export` (all 7 formats + `run_manifest.json`) | Full | `test_export_fasta_and_csv`, `test_fasta_to_pdb_export`, `test_variant_calling_and_vcf_export`, `test_smiles_30_molecules_lipinski_3d_sdf_svg`, `test_run_manifest_sha256_generation` |
| | `ProteinViewer3D` | Partial (Data + B-DNA auto; GPU render GUI-manual) | `test_fasta_to_pdb_export` |

*(Note: Internal automated tests verify functional correctness against synthetic/reference cases; independent external concordance benchmarks against `bcftools`, `minimap2`, and `PyMOL` on public cohorts remain pending.)*

### A.2 Real-Scale Performance Benchmarks

**Reference Hardware & Software Environment:**
- **CPU:** AMD Ryzen 5 3550H (4 physical cores / 8 logical threads)
- **RAM:** 13.9 GB
- **OS:** Microsoft Windows 11 Pro (`10.0.26300`)
- **Binary:** `ferrion v0.1.1` release (`opt-level=3`, `lto=true`, `codegen-units=1`), `bio 2.3.0`, `rayon 1.12.0`, Python `3.14.6`, RDKit `2026.09.3`, Biopython `1.89`
- **Measurement Methodology:** `n = 1` single exploratory run per workload (`ferrion.exe execute`; multi-run median & standard deviation benchmarks are planned for v0.1.2). Engine time is reported internally by Ferrion's DAG runner (`Instant::now`). Peak memory is measured via Windows `Process.PeakWorkingSet64` on the Rust host process only — **child Python worker RSS is excluded** for RDKit/Biopython workloads and will be profiled separately in v0.1.2. `Warm` indicates `.ferrion_venv` is already initialized; `Cold` includes one-time virtual environment creation and `pip` installation.

#### DNA / Genomics (Pure Rust — `rust-bio` + `rayon`)

| Benchmark Workload | Input Dataset Size | Condition | Engine Time | Peak Host RAM |
| :--- | :--- | :--- | :---: | :---: |
| **FASTQ Import → QC → Trim → Dedup (revcomp)** | **10,000 reads** × 150 bp (`3.04 MB`) | Warm / Cold (pure Rust) | **`111 ms`** | **`50.5 MB`** |
| **FASTQ Import → QC → Trim → Dedup (revcomp)** | **100,000 reads** × 150 bp (`30.51 MB`) | Warm / Cold (pure Rust) | **`1.18 s`** | **`408.0 MB`** |

#### Cheminformatics (RDKit Python Worker)

| Benchmark Workload | Input Dataset Size | Condition | Engine Time | Peak Host RAM |
| :--- | :--- | :--- | :---: | :---: |
| **SMILES Import → RDKit Standardize → Lipinski RO5** | **100 molecules** (`.csv`) | Warm (`.ferrion_venv` ready) | **`3.20 s`** | **`16.5 MB`** *(+ Python RSS)* |
| **SMILES Import → RDKit Standardize → Lipinski RO5** | **1,000 molecules** (`.csv`) | Warm (`.ferrion_venv` ready) | **`5.38 s`** | **`29.2 MB`** *(+ Python RSS)* |
| **Cold first-ever Chemistry/RMSD run** | Creates `.ferrion_venv` + `pip install` | **Cold** (first run on new machine) | **Warm + ~30–90 s** | Network & wheel-cache dependent |

#### 3D Structural Biology & Multi-Omics Showcase

| Benchmark Workload | Input Dataset Size | Condition | Engine Time | Peak Host RAM |
| :--- | :--- | :--- | :---: | :---: |
| **RCSB PDB `1CRN` (Crambin) → Analysis → Contacts → Kabsch RMSD** | **327 atoms**, 46 residues (`49.5 KB`) | Warm (Biopython ready) | **`2.29 s`** | **`15.6 MB`** *(+ Python RSS)* |
| **RCSB PDB `1UBQ` (Ubiquitin) → Analysis → Contacts → Kabsch RMSD** | **660 atoms**, 76 residues (`78.6 KB`) | Warm (Biopython ready) | **`2.08 s`** | **`16.3 MB`** *(+ Python RSS)* |
| **`05_enterprise_multiomics_master_HARD.frp`** (25 node instances, 3 sub-pipelines, 5 exports) | 12 reads + 30 drugs (3D) + 130-atom PDB | Warm | **`11.06 s`** | ~35 MB *(+ 4 Python calls)* |

---

## Appendix B — Security Whitepaper

### B.1 Network Communications Matrix

| Feature | Destination | When Triggered | Data Transmitted |
| :--- | :--- | :--- | :--- |
| **Core App (DNA, PDB, 3D Viewer, Exports)** | *None* | Never | **0 bytes** |
| **Isolated `.ferrion_venv` Setup** | `pypi.org` / `files.pythonhosted.org` | First chemistry/RMSD run *only if* neither `.ferrion_venv` nor active Python has `rdkit` + `biopython` | Standard `pip` wheel download |
| **Optional Gemini AI Copilot** | `generativelanguage.googleapis.com` (HTTPS) | Only when user explicitly clicks **Generate** with a configured API key | User prompt + `.frp` JSON graph schema (may include user-entered metadata/paths; never raw FASTQ/PDB/CSV file contents) |

### B.2 Current Security Controls & Limitations
- **Controls in v0.1.1:** `ExternalTool` blocked by default (mandatory GUI command preview modal / CLI `--allow-external`), isolated `.ferrion_venv` (no mutation of lab/conda Python), OS native credential manager (`keyring`), SHA-256 checksums in `run_manifest.json` and release archives.
- **Remaining Limitations (Transparent Disclosure):**
  1. **Unsigned Binaries:** Windows `.exe` and macOS `.app` builds are not yet digitally signed (Authenticode / Apple Notarization planned for commercial/enterprise releases).
  2. **Unsandboxed Approved `ExternalTool`:** Once explicitly approved by the user, an external command runs with the current OS user's permissions.
  3. **Closed-Source Binary:** Source code is not publicly auditable; SHA-256 hashes verify download integrity against CI output but do not replace code signing or independent source audit.

---

## Appendix C — Reproducibility Guide (Multi-User & Classroom)

A portable `.frp` file guarantees **workflow structure and cross-OS path portability**, while **`run_manifest.json`** captures the exact environment and cryptographic checksums needed to audit scientific reproducibility.

### C.1 Reproducing an Analysis Across Windows, macOS, and Linux

1. **Create a self-contained project folder:**
   ```text
   lab_project/
   ├── analysis.frp
   └── data/
       ├── sample_reads.fastq
       ├── reference_genes.fasta
       └── molecules.csv
   ```
2. **Save `analysis.frp` inside `lab_project/`:** All paths are automatically rewritten to universal `${FRP_DIR}/data/...` relative paths.
3. **Run the pipeline** (GUI *Run Pipeline* or CLI `ferrion execute lab_project/analysis.frp`).
4. **Inspect `run_manifest.json`** automatically written inside the timestamped output folder — it records:
   - Exact `ferrion_version` and `git_commit`
   - `workflow.sha256` and every input/output file's `sha256`
   - Exact `os`, `arch`, `cpu_threads`, and detected `python` / `rdkit` / `biopython` versions
5. **Reproduce on a second machine:** Copy `lab_project/`, run with the same Ferrion version (and pinned `.ferrion_venv` versions), and compare input/output SHA-256 checksums and reports. *(Note: minor floating-point variations in 3D conformer coordinates may still occur across major RDKit upgrades or CPU architectures; distinguish biological concordance from binary file identity.)*
