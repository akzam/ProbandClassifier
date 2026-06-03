# Five-Tier Framework — Proband-Level Classification for Trio WGS in NDDs

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License: CC BY-NC 4.0](https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc/4.0/)
[![CI](https://github.com/akzam/ProbandClassifier/actions/workflows/ci.yml/badge.svg)](https://github.com/akzam/ProbandClassifier/actions)
[![Tests](https://img.shields.io/badge/tests-29%2F29-brightgreen.svg)](.)

> **Saidin et al.,** *"Redefining the diagnostic intermediate in trio whole-genome sequencing for neurodevelopmental disorders"* (submitted)

This repository contains a **rule-based, open-source prototype** (v0.4) of the five-tier proband-level classification framework for trio whole-genome sequencing (WGS) in neurodevelopmental disorders (NDDs). The framework integrates ACMG/AMP variant classification, ClinGen gene-disease validity (with NDD-aware parsing), phenotype concordance, orthogonal validation status, and WGS-specific detectability to produce structured, actionable proband-level outcomes.

**⚠️ IMPORTANT:** This prototype uses **simulated/anonymized test data only**. No real patient data is included.  
**⚠️ LICENSE:** This project is licensed under **CC BY-NC 4.0** — non-commercial use only. Commercial use is prohibited without explicit written permission from the authors.

---

## Table of Contents

- [Overview](#overview)
- [Quick Start](#quick-start)
- [Installation](#installation)
- [Usage](#usage)
  - [Primary Analysis (Scenario A)](#primary-analysis-scenario-a)
  - [Conservative Sensitivity Analysis (Scenario B)](#conservative-sensitivity-analysis-scenario-b)
  - [Single Case via Command Line](#single-case-via-command-line)
  - [Unit Tests](#unit-tests)
- [Input Format](#input-format)
  - [Required Columns](#required-columns)
  - [Optional Columns](#optional-columns)
  - [Accepted Values Reference](#accepted-values-reference)
- [Output Format](#output-format)
- [Five-Tier Definitions](#five-tier-definitions)
- [Sub-Tier Classification](#sub-tier-classification)
- [Phenotype Source Tracking](#phenotype-source-tracking)
- [NDD-Aware ClinGen Parsing](#ndd-aware-clingen-parsing)
- [Validation Status Rules](#validation-status-rules)
- [Risk Categories](#risk-categories)
- [Repository Structure](#repository-structure)
- [Citing This Work](#citing-this-work)
- [License](#license)
- [Contact](#contact)

---

## Overview

Genomic reporting remains largely **variant-centric**. The ACMG/AMP guidelines classify individual variants; ClinGen evaluates gene-disease validity. Neither directly answers the clinical question that follows trio WGS: *what should be reported for this individual proband, and with what level of confidence?*

The five-tier framework closes this gap by summarising the strongest clinically relevant WGS finding at the **proband level**:

| Tier | Name | Clinical Meaning | Approx. Yield (v4 cohort) |
|------|------|------------------|---------------------------|
| **1** | Confirmed Diagnosis | Validated P/LP variant in a definitive NDD gene with full phenotype match | 21.4% (9/42) |
| **2** | Provisional Diagnosis | Clinically meaningful finding with incomplete phenotypic concordance or a VUS with strong phenotype match | 2.4% (1/42) |
| **3** | Candidate, High Priority | Unvalidated but high-quality P/LP variant requiring urgent orthogonal confirmation | 9.5% (4/42) |
| **4** | Candidate, Low Priority | Biologically plausible finding with weaker evidence; research and reanalysis candidate | 59.5% (25/42) |
| **5** | Unresolved | No interpretable molecular explanation after complete analysis | 7.1% (3/42) |

This repository provides:
- A **Python prototype** (`five_tier_framework_simulated_v0.4.py`) implementing the rule-based tier-assignment logic
- **Simulated test data** covering all tier scenarios, edge cases, and v4-specific features
- **Unit tests** (29 tests) validating correctness against simulated cases
- **Template TSV files** for formatting your own data
- **GitHub Actions CI** for automated testing across Python 3.8–3.12

---

## Quick Start

```bash
# Clone the repository
git clone https://github.com/akzam/ProbandClassifier.git
cd ProbandClassifier

# Run unit tests (simulated data only)
python five_tier_framework_simulated_v0.4.py --test

# Create simulated test data
python five_tier_framework_simulated_v0.4.py --create-simulated

# Process simulated data (primary analysis)
python five_tier_framework_simulated_v0.4.py --input simulated_test_data.tsv --output results_primary.tsv

# Conservative sensitivity analysis (Scenario B)
python five_tier_framework_simulated_v0.4.py --input simulated_test_data.tsv --output results_conservative.tsv --conservative
```

---

## Installation

### Requirements

- **Python 3.8** or higher
- **No external dependencies** (uses only the Python standard library)

### Setup

No installation is required. Simply download the script and run it:

```bash
wget https://raw.githubusercontent.com/akzam/ProbandClassifier/main/five_tier_framework_simulated_v0.4.py
chmod +x five_tier_framework_simulated_v0.4.py
```

Or clone the full repository:

```bash
git clone https://github.com/akzam/ProbandClassifier.git
```

---

## Usage

### Primary Analysis (Scenario A)

The primary analysis uses all available phenotype data (combined clinician-provided and datamined HPO terms) to assign tiers. This corresponds to **Table 2, Panel A** and the **Combined_Tier** column in Table S2.

```bash
python five_tier_framework_simulated_v0.4.py \
    --input your_data.tsv \
    --output results_primary.tsv
```

### Conservative Sensitivity Analysis (Scenario B)

The conservative analysis applies phenotype-match downgrading rules for cases where HPO terms are derived from literature rather than direct clinical observation. This corresponds to **Table 2, Panel B** and the **Conservative_Tier** column in Table S2.

```bash
python five_tier_framework_simulated_v0.4.py \
    --input your_data.tsv \
    --output results_conservative.tsv \
    --conservative
```

**Conservative downgrading rules:**

| Phenotype_Source | Original Match | Effective Match |
|------------------|----------------|-----------------|
| `Clinical` | Any | Unchanged |
| `Literature` or `NA` | Any | `Limited` |
| `Mixed` | `Full` | `Partial` |
| `Mixed` | `Partial` | `Limited` |
| `Mixed` | `Limited` / `Non-specific` | `Limited` |

### Single Case via Command Line

For quick one-off tier assignments without creating a TSV file:

```bash
python five_tier_framework_simulated_v0.4.py \
    --proband CASE001 \
    --gene SCN1A \
    --acmg LP \
    --clingen Definitive \
    --phenotype Full \
    --validation Confirmed \
    --inheritance de_novo \
    --phenotype-source Clinical \
    --ndd-association "Yes"
```

Add `--conservative` to apply Scenario B downgrading. Add `--excluded` to mark the proband as excluded from analysis.

### Unit Tests

Run the built-in test suite (29 tests covering all tiers, conservative-mode edge cases, NDD-aware ClinGen parsing, extended validation statuses, sub-tier classification, and false-positive filtering):

```bash
python five_tier_framework_simulated_v0.4.py --test
```

Expected output: `29 passed, 0 failed`.

---

## Input Format

The input is a **tab-separated values (TSV)** file with one row per variant finding. The format is designed to be compatible with **Table S2 (Variant_Details sheet)** from the manuscript.

### Required Columns

These columns **must** be present and non-empty for every row. Missing or empty required fields will cause the row to be skipped with an error message.

| Column | Description | Example Values |
|--------|-------------|----------------|
| `Proband_ID` | Unique proband identifier | `PB01`, `CASE_001` |
| `Gene` | HGNC-approved gene symbol | `SCN1A`, `STXBP1` |
| `ACMG` | ACMG/AMP variant classification | `P`, `LP`, `VUS`, `LB`, `B` |
| `ClinGen` | ClinGen gene-disease validity string | `Definitive`, `Strong`, `Moderate`, `Limited`, `No Known` |
| `Phenotype` | Phenotype concordance category | `Full`, `Partial`, `Limited`, `Non-specific` |
| `Validation` | Orthogonal validation status | `Confirmed`, `Pending`, `Failed (PCR)`, etc. |
| `Inheritance` | Inheritance pattern observed in trio | `de novo`, `recessive`, `compound het`, `dominant`, `X-linked`, `unknown` |

### Optional Columns

| Column | Description | Default |
|--------|-------------|---------|
| `Phenotype_Source` | Source of HPO terms used for matching | `Clinical` (or inferred from counts) |
| `Notes` | Free-text annotations | (empty) |
| `HPO_Clinician_Count` | Number of clinician-provided HPO terms | (inferred) |
| `HPO_Datamined_Count` | Number of literature-derived HPO terms | (inferred) |
| `NDD_Association` | Whether the gene has an established NDD association | (not used if absent) |
| `WGS_unique` | WGS-specific detectability status | (empty) |
| `Exclusion_Status` | Whether proband is excluded from analysis | `Included` |

### Accepted Values Reference

| Column | Accepted Values | Default | Case-Sensitive? |
|--------|-----------------|---------|-----------------|
| `Proband_ID` | Any non-empty string | — | No |
| `Gene` | HGNC symbol | — | No |
| `ACMG` | P, LP, VUS, LB, B | — | No |
| `ClinGen` | Definitive, Strong, Moderate, Limited, No Known (+ conditional forms) | — | No |
| `Phenotype` | Full, Partial, Limited, Non-specific | — | No |
| `Validation` | Confirmed, Pipeline, Pending, Pending (primer redesign), Failed, Failed (PCR), False positive, Not done | — | No |
| `Inheritance` | de novo, recessive, compound het, dominant, X-linked, unknown | — | No |
| `Phenotype_Source` | Clinical, Literature, Mixed, NA | Clinical | No |
| `Exclusion_Status` | Included, Excluded | Included | No |

---

## Output Format

The output TSV contains one row per variant finding with the assigned proband-level tier and derived metadata.

| Column | Description | Source |
|--------|-------------|--------|
| `Proband_ID` | Proband identifier | Input |
| `Gene` | Gene symbol | Input |
| `Assigned_Tier` | Tier number (1–5) | Computed |
| `Tier_Name` | Tier description | Computed |
| `Sub_Tier` | Variant-level confidence (A/B/C/-) — **EXPERIMENTAL** | Computed (with `--include-subtier`) |
| `Phenotype_Match` | Original phenotype match category | Input |
| `Phenotype_Source` | Source of HPO terms | Input or inferred |
| `Effective_Phenotype` | Phenotype match used for tier assignment | Computed |
| `Conservative_Mode` | Whether conservative downgrading was applied | Flag |
| `Conservative_Tier` | Tier under clinician-only HPO analysis | Computed |
| `Risk_Category` | Potential for datamined HPO to influence tier | Computed |
| `WGS_unique` | WGS-specific detectability | Input |
| `Validation_Status` | Parsed validation status | Input |
| `Exclusion_Status` | Included/Excluded | Input |
| `Notes` | Original notes | Input |

---

## Five-Tier Definitions

### Tier 1 — Confirmed Diagnosis

A **pathogenic or likely pathogenic** variant in a **ClinGen Definitive or Strong** gene (for NDD), with **full phenotype match**, and **completed orthogonal validation**.

- De novo variants: must be Sanger-confirmed
- Inherited variants: pipeline-validated (depth >20, GQ >20, allele balance 0.3–0.7) + Sanger-confirmed (research setting)
- **Clinical action:** Report as confirmed diagnosis. Standard recurrence risk counselling.

### Tier 2 — Provisional Diagnosis

Either:
- **(a)** A pathogenic/likely pathogenic variant in a Definitive/Strong gene with **partial phenotype match**, validated; OR
- **(b)** A variant of uncertain significance (VUS) in a Definitive/Strong gene with **full phenotype match**, validated.

- **Clinical action:** Report as provisional; qualify uncertainty. Acknowledge phenotypic variability. Reanalysis in 6 months.

### Tier 3 — Candidate, High Priority

An **unvalidated** pathogenic/likely pathogenic variant in a Definitive/Strong gene where orthogonal validation is **pending**.

- Primary use case: De novo findings awaiting Sanger confirmation.
- **Clinical action:** Hold pending validation; flag urgent. Prioritize Sanger. Defer definitive counselling.

### Tier 4 — Candidate, Low Priority

All other findings not meeting Tiers 1–3, with or without completed validation:
- VUS in Definitive/Strong genes with partial or limited phenotype match
- Pathogenic/likely pathogenic or VUS variants in genes with **Moderate, Limited, or No Known** ClinGen validity (for NDD)
- Biologically plausible findings in emerging genes

**Important rule:** Completion of validation alone does **not** elevate a Tier 4 finding to a higher tier unless other criteria are also met.
- **Clinical action:** Research lead; do not report clinically. Reanalysis in 12–24 months.

### Tier 5 — Unresolved

No variant meeting any of the above criteria after complete analysis and validation.
- **Clinical action:** Report negative; offer reanalysis. Standard NDD recurrence risk counselling.

### Multi-Finding Probands

When multiple findings are present, the **highest applicable tier** (numerically lowest) determines the final classification:

```
Tier 1 > Tier 2 > Tier 3 > Tier 4 > Tier 5
```

False positive variants are **excluded** from tier consideration before the best-tier rule is applied.

---

## Sub-Tier Classification (Experimental)

> ⚠️ **EXPERIMENTAL FEATURE:** Sub-tier is a supplemental annotation layer for **future development** and is **not part of the core five-tier framework** described in the manuscript. Enable with `--include-subtier` if needed for supplemental analysis.

Sub-tier reflects **variant-level confidence** independent of proband-level tier:

| Sub-Tier | Criteria | Interpretation |
|----------|----------|----------------|
| **A (High)** | P/LP + Definitive/Strong + Confirmed | Highest confidence variant |
| **B (Medium)** | (P/LP + Definitive/Strong + Pending) OR (VUS + Definitive/Strong + Full + Confirmed) | Awaiting validation or VUS with strong phenotype |
| **C (Low)** | All other variants | Lower confidence or limited evidence |
| **-** | Benign/LB or no variant | Not applicable |

**To include sub-tier in output:**
```bash
python five_tier_framework_simulated_v0.4.py --input data.tsv --output results.tsv --include-subtier
```

---

## Phenotype Source Tracking

A key methodological concern identified during manuscript preparation was the **circularity of phenotype matching**: when HPO terms are extracted from the same literature that establishes the gene-disease association, phenotype match loses independence as a framework criterion.

### v4 Update Impact

In v4, all 48 probands now have clinician-provided HPO terms (previously only 23/42):
- **33 probands:** Clinical source only (NONE risk)
- **15 probands:** Mixed source (LOW risk)
- **0 probands:** Literature-only (HIGH risk) — eliminated in v4
- **0 probands:** NA — eliminated in v4

### Two Analysis Modes

| Mode | HPO Terms Used | Yield (n=42) | Purpose |
|------|----------------|--------------|---------|
| **Combined-HPO** (Scenario A) | Clinical + Datamined | Tier 1: 21.4% | Upper bound estimate |
| **Conservative** (Scenario B) | Clinical only (with downgrading) | Tier 1: 21.4% | Lower bound / primary outcome |

The true diagnostic yield lies between these bounds. In v4, the gap narrowed because comprehensive clinician HPO coverage eliminated the automatic "Limited" penalty for 19 probands.

---

## NDD-Aware ClinGen Parsing

Standard ClinGen validity categories (Definitive, Strong, Moderate, Limited, No Known) evaluate gene-disease associations **overall**. However, many genes have definitive validity for non-NDD conditions (e.g., skeletal dysplasias, primary ciliary dyskinesia) but limited or no NDD association. The framework applies **NDD-aware parsing** to avoid overcalling findings in genes whose disease associations have not been established for neurodevelopmental disorders.

### Parsing Rules

| ClinGen String | NDD_Association | Parsed As | Rationale |
|----------------|-----------------|-----------|-----------|
| `Definitive (skeletal dysplasias)` | `No` | **Limited** | NDD association not established |
| `Definitive (primary ciliary dyskinesia)` | `No (respiratory)` | **Limited** | NDD association not established |
| `Definitive (ataxia); Limited (NDD)` | `Limited` | **Limited** | Explicit NDD limitation |
| `Moderate-Definitive` | Any | **Moderate** | Lower category per conservative rules |
| `Strong (kidney)` | `Limited (kidney)` | **Limited** | NDD validity is Limited |
| `Definitive` | `Yes` | **Definitive** | Standard NDD-valid gene |

### Impact on Tiers

This parsing downgraded several probands in v4:
- **PB39 (PPP2R5C):** `Moderate-Definitive` → `Moderate` → Tier 1→4
- **PB44 (COL4A5):** `Strong (kidney)` + limited NDD → `Limited` → Tier 2→4
- **PB46 (COL4A5):** Same as PB44 → Tier 2→4

---

## Validation Status Rules

### Asymmetric Validation Strategy

The framework applies an **asymmetric validation strategy** reflecting empirical false-positive rates from the manuscript cohort:

| Validation Status | de novo | recessive | compound het | dominant | X-linked | unknown |
|-------------------|---------|-----------|--------------|----------|----------|---------|
| **Confirmed** | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| **Pipeline_validated** | ✗ | ✓ | ✓ | ✓ | ✗ | ✗ |
| **Pending / Not done / Failed PCR / Pending (primer redesign)** | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ |
| **Failed / False positive** | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ |

### Rationale

- **De novo variants:** Had a 63.6% false-positive rate under relaxed filtering (AB 0.2–0.8) and 36.4% under standard filtering (AB 0.3–0.7) in the manuscript cohort. Require Sanger confirmation.
- **Inherited variants:** Meeting standard quality criteria (depth >20, GQ >20, AB 0.3–0.7) had 100% Sanger concordance in completed validations (n=10). May be pipeline-validated.

**Caution:** The 100% inherited confirmation rate is based on a small sample (n=10). A general Sanger bypass policy is **not recommended** until laboratory-specific false-positive rates are established in cohorts of >100 calls.

---

## Risk Categories

Risk category reflects the potential for datamined HPO terms to influence tier assignment:

| Category | Definition | Count (v4) | Interpretation |
|----------|------------|------------|----------------|
| **NONE** | Clinician-only HPO; no datamined influence | 33 | Most robust phenotype matching |
| **LOW** | Mixed sources; datamined terms present but limited impact | 15 | Conservative downgrading may apply |
| **MODERATE** | Mixed sources; datamined terms could meaningfully affect match | 0 | (None in v4) |
| **HIGH** | Literature-only HPO; tier depends entirely on datamined terms | 0 | (Eliminated in v4) |
| **N/A** | No HPO data or excluded | 0 | (Eliminated in v4) |

**v4 change:** Elimination of HIGH and N/A categories due to comprehensive clinician HPO coverage for all probands.

---

## Repository Structure

```
ProbandClassifier/
├── .github/
│   ├── workflows/
│   │   └── ci.yml              # GitHub Actions CI (Python 3.8–3.12)
│   └── ISSUE_TEMPLATE/
│       ├── bug_report.md       # Bug report template
│       └── feature_request.md  # Feature request template
├── five_tier_framework_simulated_v0.4.py   # Main script (standard library only)
├── LICENSE                     # CC BY-NC 4.0 full text
├── README.md                   # This file
├── MANUAL.md                   # Detailed technical manual
├── CHANGELOG.md                # Version history
├── CONTRIBUTING.md             # Contributor guidelines
├── CITATION.cff                # GitHub citation metadata
├── requirements.txt            # Python dependencies (standard library)
├── pyproject.toml              # Modern Python packaging
├── .gitignore                  # Standard Python .gitignore
├── simulated_test_data.tsv     # Auto-generated test data
├── results_primary.tsv         # Auto-generated example output
├── results_conservative.tsv    # Auto-generated example output
└── template_input.tsv          # Empty template for your data
```

---

## Citing This Work

If you use this framework or prototype, please cite both the article and the software:

> Saidin A, Shaukat Z, Hussain R, Ricos MG, Dibbens LM. Redefining the diagnostic intermediate in trio whole-genome sequencing for neurodevelopmental disorders. *Genome Medicine* (submitted).

Software citation (via CITATION.cff):

```bibtex
@software{five_tier_wgs_framework,
  author = {Saidin, A. and Shaukat, Z. and Hussain, R. and Ricos, M.G. and Dibbens, L.M.},
  title = {Five-Tier Proband-Level Classification Framework for Trio WGS in NDDs},
  version = {0.4.0},
  year = {2026},
  url = {https://github.com/akzam/ProbandClassifier}
}
```

---

## License

This project is licensed under the **Creative Commons Attribution-NonCommercial 4.0 International License (CC BY-NC 4.0)**.

- **You may:** Use, share, and adapt this work for non-commercial purposes with attribution.
- **You may NOT:** Use this work for commercial purposes without explicit written permission from the authors.
- **Attribution required:** Cite the manuscript and software as specified above.

See the [LICENSE](LICENSE) file for the full legal text. For commercial licensing inquiries, contact: **leanne.dibbens@adelaide.edu.au**

---

## Contact

- **Corresponding author:** Leanne M. Dibbens — leanne.dibbens@adelaide.edu.au
- **Institution:** Epilepsy Research Group, School of Pharmacy and Biomedical Sciences, Adelaide University, South Australia
- **Technical issues:** Open a [GitHub Issue](https://github.com/akzam/ProbandClassifier/issues)
- **Contributions:** See [CONTRIBUTING.md](CONTRIBUTING.md)

---

## Acknowledgments

This study was supported by institutional funding from the University of South Australia. A.S. was supported by an IRTS fee-waiver scholarship from the University of South Australia and is an employee of Novocraft Technologies. The authors thank the clinical teams who provided structured phenotyping data.

---

*README version: v0.4 | Last updated: 2026-06-03*
