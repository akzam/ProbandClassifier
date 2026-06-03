# MANUAL.md — Five-Tier Framework Technical Manual

**Version:** 0.4  
**Last updated:** 2026-05-22  
**For:** `five_tier_framework_simulated_v0.4.py`  
**Compatible with:** Table S2 v4 RECLASSIFIED, Technical Documentation v4

---

## Table of Contents

1. [Architecture Overview](#1-architecture-overview)
2. [Data Model](#2-data-model)
3. [Tier Assignment Algorithm](#3-tier-assignment-algorithm)
4. [NDD-Aware ClinGen Parsing](#4-ndd-aware-clingen-parsing)
5. [Sub-Tier Classification](#5-sub-tier-classification)
6. [Conservative Mode (Scenario B)](#6-conservative-mode-scenario-b)
7. [Phenotype Source Inference](#7-phenotype-source-inference)
8. [Validation Status Handling](#8-validation-status-handling)
9. [Risk Category Assignment](#9-risk-category-assignment)
10. [Exclusion Status Handling](#10-exclusion-status-handling)
11. [Input Parsing](#11-input-parsing)
12. [Output Generation](#12-output-generation)
13. [Error Handling](#13-error-handling)
14. [Extending the Framework](#14-extending-the-framework)
15. [Testing](#15-testing)
16. [Version History](#16-version-history)
17. [Known Limitations](#17-known-limitations)

---

## 1. Architecture Overview

The prototype is implemented as a **single-file Python script** with no external dependencies. It follows a functional, data-driven design:

```
┌─────────────────┐     ┌─────────────────┐     ┌─────────────────┐
│   Input TSV     │────▶│  Parse & Validate│────▶│ VariantFinding  │
│   (1 row/variant)│     │  (row_to_variant)│     │  dataclass      │
└─────────────────┘     └─────────────────┘     └─────────────────┘
                                                        │
            ┌───────────────────────────────────────────┘
            ▼
┌─────────────────┐     ┌─────────────────┐     ┌─────────────────┐
│   Output TSV    │◀────│  Format Results  │◀────│  assign_tier()  │
│  (1 row/variant) │     │  (per-proband)   │     │  (per-finding)  │
└─────────────────┘     └─────────────────┘     └─────────────────┘
            ▲                                            │
            └────────────────────────────────────────────┘
                          determine_sub_tier() [EXPERIMENTAL — optional]
```

### Design Principles

- **Deterministic:** Same input always produces same output
- **Reproducible:** No randomness, no external API calls
- **Transparent:** All tier decisions are traceable to explicit rules
- **Extensible:** Modular functions allow easy modification
- **Privacy-safe:** Uses only simulated/anonymized test data
- **NDD-aware:** ClinGen validity is parsed in NDD context, not overall gene validity

---

## 2. Data Model

### Core Enums

All categorical variables are implemented as Python `Enum` classes for type safety and autocomplete support:

```python
class ACMGClass(Enum):          # P, LP, VUS, LB, B
class ClinGenValidity(Enum):    # Definitive, Strong, Moderate, Limited, No Known
class PhenotypeMatch(Enum):     # Full, Partial, Limited, Non-specific
class PhenotypeSource(Enum):    # Clinical, Literature, Mixed, NA
class ValidationStatus(Enum):   # Confirmed, Pipeline_validated, Pending, 
                                # Pending_primer_redesign, Failed, Failed_pcr, 
                                # False_positive, Not_done
class InheritancePattern(Enum): # de_novo, recessive, compound_het, dominant, X-linked, unknown
class Tier(Enum):               # TIER_1 through TIER_5
class SubTier(Enum):            # A, B, C, NA
class RiskCategory(Enum):       # NONE, LOW, MODERATE, HIGH, NA
class ExclusionStatus(Enum):    # INCLUDED, EXCLUDED
```

### VariantFinding Dataclass

```python
@dataclass
class VariantFinding:
    proband_id: str
    gene: str
    acmg_class: ACMGClass
    clingen_validity: ClinGenValidity        # NDD-aware parsed validity
    phenotype_match: PhenotypeMatch
    validation_status: ValidationStatus
    inheritance: InheritancePattern
    phenotype_source: PhenotypeSource = PhenotypeSource.CLINICAL
    wgs_unique: Optional[str] = None       # WGS-specific detectability
    ndd_association: Optional[str] = None    # For NDD-aware ClinGen parsing
    exclusion_status: ExclusionStatus = ExclusionStatus.INCLUDED
    notes: Optional[str] = None
```

The `effective_phenotype()` method implements the conservative-mode downgrading logic:

```python
def effective_phenotype(self, conservative: bool = False) -> PhenotypeMatch:
    if not conservative:
        return self.phenotype_match

    if self.phenotype_source in (PhenotypeSource.LITERATURE, PhenotypeSource.NA):
        return PhenotypeMatch.LICC BY-NC 4.0ED

    if self.phenotype_source == PhenotypeSource.MIXED:
        if self.phenotype_match == PhenotypeMatch.FULL:
            return PhenotypeMatch.PARTIAL
        elif self.phenotype_match == PhenotypeMatch.PARTIAL:
            return PhenotypeMatch.LICC BY-NC 4.0ED
        else:
            return PhenotypeMatch.LICC BY-NC 4.0ED

    return self.phenotype_match
```

The `risk_category()` method computes the circularity risk:

```python
def risk_category(self) -> RiskCategory:
    if self.phenotype_source == PhenotypeSource.CLINICAL:
        return RiskCategory.NONE
    elif self.phenotype_source == PhenotypeSource.MIXED:
        return RiskCategory.LOW
    elif self.phenotype_source == PhenotypeSource.LITERATURE:
        return RiskCategory.HIGH
    else:
        return RiskCategory.NA
```

---

## 3. Tier Assignment Algorithm

### Per-Finding Assignment (`assign_tier`)

The algorithm is a **fixed-hierarchy decision tree** with explicit, non-overlapping criteria at each node:

```
INPUT:  VariantFinding + conservative flag
OUTPUT: Tier (1-5)

1. Compute effective phenotype (apply conservative downgrading if enabled)
2. Check exclusion status (Excluded → Tier 5)
3. Check false positive (False positive → Tier 5)
4. Compute validation sufficiency and pending status

5. TIER 1 check:
   IF (P/LP ACMG) AND (Definitive/Strong ClinGen for NDD) 
      AND (Full phenotype) AND (validated)
      → TIER_1

6. TIER 2 check:
   IF (validated) AND (Definitive/Strong ClinGen for NDD):
      IF (P/LP ACMG) AND (Partial phenotype) → TIER_2
      IF (VUS ACMG) AND (Full phenotype) → TIER_2

7. TIER 3 check:
   IF (P/LP ACMG) AND (Definitive/Strong ClinGen for NDD) 
      AND (pending validation)
      → TIER_3

8. TIER 4 check:
   IF (validated):
      IF (VUS ACMG) AND (Definitive/Strong ClinGen for NDD) 
         AND (Partial OR Limited phenotype) → TIER_4
   IF (P/LP or VUS ACMG) AND (ClinGen in {Moderate, Limited, No Known}):
      → TIER_4

9. Default:
   → TIER_5
```

### Per-Proband Assignment (`assign_proband_tier`)

When a proband has multiple findings, the **highest** (numerically lowest) tier wins, after filtering false positives:

```python
def assign_proband_tier(findings: List[VariantFinding], conservative: bool = False) -> Tier:
    if not findings:
        return Tier.TIER_5

    # Filter out false positives
    valid_findings = [f for f in findings if f.validation_status != ValidationStatus.FALSE_POSITIVE]
    if not valid_findings:
        return Tier.TIER_5

    tiers = [assign_tier(f, conservative) for f in valid_findings]
    tiers.sort(key=lambda t: t.number)
    return tiers[0]  # Best tier first
```

This implements the hierarchy: **Tier 1 > Tier 2 > Tier 3 > Tier 4 > Tier 5**.

### Validation Sufficiency Logic

The `_validation_sufficient()` function encodes the asymmetric validation strategy:

| Validation Status | de novo | recessive | compound het | dominant | X-linked | unknown |
|-------------------|---------|-----------|--------------|----------|----------|---------|
| **Confirmed** | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| **Pipeline_validated** | ✗ | ✓ | ✓ | ✓ | ✗ | ✗ |
| **Pending / Pending_primer_redesign / Not_done / Failed_pcr** | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ |
| **Failed / False_positive** | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ |

This reflects the observation that inherited variants meeting standard quality criteria (depth >20, GQ >20, AB 0.3–0.7) had 100% Sanger concordance in the manuscript cohort (n=10), whereas de novo calls had a 36.4–63.6% false-positive rate depending on allele balance filter stringency.

---

## 4. NDD-Aware ClinGen Parsing

### Problem Statement

Standard ClinGen validity evaluates gene-disease associations **overall**. Many genes have:
- Definitive validity for non-NDD conditions (e.g., skeletal dysplasias, primary ciliary dyskinesia)
- Limited or no NDD association
- Transitional/hybrid ratings (e.g., "Moderate-Definitive")
- Conditional ratings with explicit NDD limitations (e.g., "Definitive (ataxia); Limited (NDD)")

Using overall validity for NDD tier assignment would **overcall** findings in genes not established for neurodevelopmental disorders.

### Parsing Algorithm

```python
FUNCTION parse_clingen_ndd_validity(clingen_string, ndd_association):

    # 1. Explicit NDD limitation
    IF clin_gen_string contains "Limited (NDD)" or "Limited (NDD":
        RETURN "Limited"

    # 2. Transitional/hybrid ratings → lower category
    IF clin_gen_string contains "Moderate-Definitive":
        RETURN "Moderate"

    # 3. Conditional context with negative NDD association
    IF clin_gen_string contains parentheses AND ndd_association is negative:
        condition = extract condition from parentheses
        IF condition is non-NDD (skeletal, ciliary, respiratory, kidney, skin, immune, ataxia, retinal):
            RETURN "Limited"

    # 4. Strong with limited NDD
    IF clin_gen_string contains "Strong" AND ndd_association contains "Limited":
        RETURN "Limited"

    # 5. Standard parsing fallback
    RETURN category from main part of string (before any parentheses)
```

### Parsing Examples

| Input String | NDD_Association | Parsed Validity | Rationale |
|--------------|-----------------|-----------------|-----------|
| `Definitive (skeletal dysplasias)` | `No` | **Limited** | Non-NDD condition; NDD not established |
| `Definitive (primary ciliary dyskinesia)` | `No (respiratory)` | **Limited** | Non-NDD condition; NDD not established |
| `Definitive (ataxia); Limited (NDD)` | `Limited` | **Limited** | Explicit NDD limitation |
| `Moderate-Definitive` | `Yes` | **Moderate** | Lower category per conservative rules |
| `Strong (kidney)` | `Limited (kidney)` | **Limited** | NDD validity is Limited |
| `Definitive` | `Yes (DEEAH syndrome)` | **Definitive** | Standard NDD-valid gene |
| `Limited` | `Not established` | **Limited** | Standard parsing |

### Impact on Manuscript Cohort (v4)

| Proband | Gene | Raw ClinGen | Parsed Validity | Tier Change |
|---------|------|-------------|-----------------|-------------|
| PB39 | PPP2R5C | Moderate-Definitive | **Moderate** | 1 → 4 |
| PB44 | COL4A5 | Strong (kidney) | **Limited** | 2 → 4 |
| PB46 | COL4A5 | Strong (kidney) | **Limited** | 2 → 4 |
| PB15 | SYNE1 | Definitive (ataxia); Limited (NDD) | **Limited** | Stable (already Tier 4) |

---

## 5. Sub-Tier Classification (Experimental)

> ⚠️ **EXPERIMENTAL / FUTURE DEVELOPMENT:** Sub-tier is a supplemental annotation layer that is **not part of the core five-tier framework** described in the manuscript. It is included in Table S2 and the Technical Documentation for completeness and to support future validation-prioritization workflows, but it is not discussed in the main manuscript text. Enable in the script with `--include-subtier`.

### Purpose

Sub-tier provides **variant-level confidence** independent of proband-level tier. This is useful for:
- Prioritizing validation resources within a proband (future workflow)
- Communicating variant-level uncertainty to clinicians (future reporting)
- Tracking quality metrics across the cohort (future benchmarking)

### Classification Rules

```python
FUNCTION determine_sub_tier(acmg, clingen_ndd, validation, phenotype_match):

    # Sub-tier A: Highest confidence
    IF acmg IN [P, LP] AND clin_gen_ndd IN [Definitive, Strong] 
       AND validation == "Confirmed":
        RETURN "A"

    # Sub-tier B: Medium confidence
    IF acmg IN [P, LP] AND clin_gen_ndd IN [Definitive, Strong] 
       AND validation IN ["Pending", "Pending_primer_redesign", "Not_done", "Failed_pcr"]:
        RETURN "B"

    IF acmg == "VUS" AND clin_gen_ndd IN [Definitive, Strong] 
       AND phenotype_match == "Full" AND validation == "Confirmed":
        RETURN "B"

    # Sub-tier C: Lower confidence
    IF acmg IN [P, LP, VUS]:
        RETURN "C"

    # Not applicable
    RETURN "-"
```

### Examples from Cohort

| Proband | Gene | ACMG | ClinGen | Validation | Sub-Tier | Rationale |
|---------|------|------|---------|------------|----------|-----------|
| PB02 | TAF1 | LP | Definitive | Confirmed | **A** | P/LP + Def + Confirmed |
| PB41 | CHD3 | LP | Definitive | Pending (primer redesign) | **B** | P/LP + Def + Pending |
| PB44 | SHROOM2 | VUS | Moderate | Confirmed | **C** | VUS + Moderate |
| PB01 | FGFR3 | VUS | Limited (for NDD) | Confirmed | **C** | VUS + Limited |

---

## 6. Conservative Mode (Scenario B)

### Purpose

The conservative mode implements the **sensitivity analysis** described in Supplemental Note S2. It addresses the methodological circularity that arises when phenotype match is based on datamined HPO terms extracted from the same literature that establishes the gene-disease association.

### Downgrading Rules

| Source | Original | Effective | Rationale |
|--------|----------|-----------|-----------|
| `Clinical` | Any | Unchanged | Direct clinical observation; most robust |
| `Literature` | Any | `Limited` | Retrospective inference; may not reflect actual patient phenotype |
| `NA` | Any | `Limited` | No phenotyping data; cannot support higher tiers |
| `Mixed` | `Full` | `Partial` | Partial clinical support; conservative downgrade |
| `Mixed` | `Partial` | `Limited` | Weak clinical support; further downgrade |
| `Mixed` | `Limited`/`Non-specific` | `Limited` | Already limited; no change |

### Impact on Tiers

The conservative mode does **not** change the framework rules — it only changes the **input phenotype match** that the rules operate on. This ensures:
- The same code path is used for both analyses
- Differences are fully attributable to phenotype source
- Results are reproducible and auditable

### v4 Cohort Results

| Analysis Mode | HPO Terms Used | Tier 1 | Tier 2 | Tier 3 | Tier 4 | Tier 5 |
|-------------|----------------|--------|--------|--------|--------|--------|
| **Combined-HPO** (Scenario A) | Clinical + Datamined | 21.4% | 2.4% | 9.5% | 59.5% | 7.1% |
| **Conservative** (Scenario B) | Clinical only (with downgrading) | 21.4% | 2.4% | 9.5% | 59.5% | 7.1% |

**v4 change:** The gap between combined and conservative analyses narrowed because comprehensive clinician HPO coverage (all 48 probands) eliminated the automatic "Limited" penalty. In v3, 19 probands had no clinician HPO, creating a larger gap.

---

## 7. Phenotype Source Inference

### Explicit Source (`Phenotype_Source` column)

If the input TSV contains a `Phenotype_Source` column, its value is used directly. Valid values (case-insensitive):

- `Clinical` / `clinical`
- `Literature` / `literature` / `Datamined` / `datamined`
- `Mixed` / `mixed`
- `NA` / `N/A` / `na`

### Inference from Counts (`HPO_Clinician_Count` / `HPO_Datamined_Count`)

If `Phenotype_Source` is absent, the script attempts to infer the source from count columns:

```python
def infer_phenotype_source(clinician_count, datamined_count) -> PhenotypeSource:
    c = clinician_count or 0
    d = datamined_count or 0
    if c > 0 and d == 0:   return PhenotypeSource.CLINICAL
    if c == 0 and d > 0:   return PhenotypeSource.LITERATURE
    if c > 0 and d > 0:    return PhenotypeSource.MIXED
    return PhenotypeSource.NA
```

### Fallback

If neither `Phenotype_Source` nor count columns are present, the source defaults to `Clinical`. This ensures backward compatibility with v0.3 input files.

### v4 Update

In v4, all 48 probands have clinician-provided HPO terms:
- **33 probands:** Clinical only (HPO_Clinician_Count > 0, HPO_Datamined_Count = 0)
- **15 probands:** Mixed (both counts > 0)
- **0 probands:** Literature-only or NA (eliminated in v4)

---

## 8. Validation Status Handling

### Extended Statuses (v4)

The framework recognizes eight validation statuses, expanded from four in v0.3:

| Status | String Forms | Tier Eligibility | Notes |
|--------|-------------|------------------|-------|
| `Confirmed` | `Confirmed` | Tier 1–4 | Sanger or orthogonal validation successful |
| `Pipeline_validated` | `Pipeline_validated`, `Pipeline` | Tier 2–4 (inherited only) | Meets bioinformatic quality criteria |
| `Pending` | `Pending` | Tier 3 max | Awaiting Sanger confirmation |
| `Pending_primer_redesign` | `Pending (primer redesign)`, `Pending_primer_redesign` | Tier 3 max | Sanger failed, redesign in progress |
| `Failed` | `Failed` | Tier 4–5 | Other Sanger failure |
| `Failed_pcr` | `Failed (PCR)`, `Failed_pcr` | Tier 3 max | Treated as pending for tier purposes |
| `False_positive` | `False positive`, `False_positive` | Excluded | Sanger-negative or invalidated |
| `Not_done` | `Not done`, `Not_done` | Tier 3 max | Validation not attempted |

### Parsing Logic

The `parse_validation()` function uses a two-step matching strategy to handle parenthetical forms:

```python
def parse_validation(value: str) -> ValidationStatus:
    if not value or value.strip() == "":
        return ValidationStatus.PENDING

    # Step 1: Try exact match (for parenthetical forms)
    value_stripped = value.strip().upper()
    if value_stripped in VALIDATION_MAP:
        return VALIDATION_MAP[value_stripped]

    # Step 2: Try normalized form (spaces/underscores/hyphens normalized)
    value_normalized = value_stripped.replace(" ", "_").replace("-", "_")
    if value_normalized in VALIDATION_MAP:
        return VALIDATION_MAP[value_normalized]

    raise ValueError(...)
```

This ensures that `Pending (primer redesign)` matches the key `PENDING (PRIMER REDESIGN)` before normalization, and `Failed (PCR)` matches `FAILED (PCR)`.

---

## 9. Risk Category Assignment

### Computation

Risk category is computed automatically from `Phenotype_Source`:

```python
def risk_category(self) -> RiskCategory:
    if self.phenotype_source == PhenotypeSource.CLINICAL:
        return RiskCategory.NONE
    elif self.phenotype_source == PhenotypeSource.MIXED:
        return RiskCategory.LOW
    elif self.phenotype_source == PhenotypeSource.LITERATURE:
        return RiskCategory.HIGH
    else:
        return RiskCategory.NA
```

### Cohort Distribution (v4)

| Category | Definition | Count (n=42) | Interpretation |
|----------|------------|--------------|----------------|
| **NONE** | Clinician-only HPO | 33 (78.6%) | Most robust; no circularity risk |
| **LOW** | Mixed sources | 9 (21.4%) | Conservative downgrading may apply |
| **MODERATE** | Mixed with high datamined impact | 0 (0%) | (None in v4) |
| **HIGH** | Literature-only | 0 (0%) | Eliminated in v4 |
| **N/A** | No HPO data | 0 (0%) | Eliminated in v4 |

**v4 change:** Elimination of HIGH and N/A categories due to comprehensive clinician HPO coverage.

---

## 10. Exclusion Status Handling

### Rules

Excluded probands are automatically assigned **Tier 5** regardless of variant findings:

```python
def assign_tier(finding: VariantFinding, conservative: bool = False) -> Tier:
    # Excluded probands are unresolved
    if finding.exclusion_status == ExclusionStatus.EXCLUDED:
        return Tier.TIER_5

    # False positive variants are excluded
    if finding.validation_status == ValidationStatus.FALSE_POSITIVE:
        return Tier.TIER_5

    # ... remainder of tier logic
```

### Excluded Probands in Manuscript Cohort

| Proband | Clinician_HPO_Count | Reason for Exclusion | Status |
|---------|---------------------|----------------------|--------|
| PB09 | 2 | Excluded per study criteria | Tier 5 (Excluded) |
| PB11 | 9 | Excluded per study criteria | Tier 5 (Excluded) |
| PB16 | 22 | Excluded per study criteria | Tier 5 (Excluded) |
| PB23 | 10 | Excluded per study criteria | Tier 5 (Excluded) |
| PB27 | 11 | Excluded per study criteria | Tier 5 (Excluded) |
| PB31 | 8 | Excluded per study criteria | Tier 5 (Excluded) |

---

## 11. Input Parsing

### TSV Reading

The script uses Python's `csv.DictReader` with `delimiter='\t'` for robust TSV parsing. It handles:
- UTF-8 encoding
- Leading/trailing whitespace stripping
- Empty fields
- Header row case-sensitivity (exact match required)

### Field Validation

Each row is validated for required fields. Missing or empty required fields raise `ValueError` with line number:

```
Line 15: Missing required field 'ACMG'
```

### Enum Parsing

All string-to-enum conversions are **case-insensitive** and accept common aliases:

| Input | Parsed As |
|-------|-----------|
| `LP`, `Likely_Pathogenic`, `likely pathogenic` | `ACMGClass.LIKELY_PATHOGENIC` |
| `de novo`, `DE_NOVO`, `de_no_vo` | `InheritancePattern.DE_NOVO` |
| `No Known`, `NO_KNOWN`, `No Known` | `ClinGenValidity.NO_KNOWN` |
| `Non-specific`, `NON_SPECIFIC`, `non-specific` | `PhenotypeMatch.NON_SPECIFIC` |
| `Pending (primer redesign)`, `PENDING_PRIMER_REDESIGN` | `ValidationStatus.PENDING_PRIMER_REDESIGN` |
| `Failed (PCR)`, `FAILED_PCR` | `ValidationStatus.FAILED_PCR` |
| `False positive`, `FALSE_POSITIVE` | `ValidationStatus.FALSE_POSITIVE` |
| `Not done`, `NOT_DONE` | `ValidationStatus.NOT_DONE` |

---

## 12. Output Generation

### Per-Row Output

Each input variant row produces exactly one output row. The output includes:

- **Original values** (for traceability): `Phenotype_Match`, `Phenotype_Source`, `Validation_Status`
- **Derived values** (for transparency): `Effective_Phenotype`, `Conservative_Tier`, `Sub_Tier`, `Risk_Category`
- **Assigned tier** (the result): `Assigned_Tier`, `Tier_Name`
- **Mode flag**: `Conservative_Mode` (Yes/No)

### Per-Proband Aggregation

The proband-level tier is computed once per proband and applied to all of that proband's variant rows. This ensures consistency within a proband.

The conservative tier is **always computed** regardless of mode, enabling direct comparison between primary and conservative analyses in the same output file.

### Summary Statistics

After processing, the script prints a tier distribution summary:

```
Tier distribution (PRIMARY (Scenario A)):
  Tier 1 (Confirmed Diagnosis): 10 probands (23.8%)
  Tier 2 (Provisional Diagnosis): 1 probands (2.4%)
  ...
```

---

## 13. Error Handling

### Graceful Degradation

Row-level errors do **not** halt processing. Invalid rows are skipped and reported:

```
WARNING: 3 row(s) had errors:
  - Line 15: Missing required field 'ACMG'
  - Line 42: Unknown ACMG class: 'Likely Pathogenicc'
  - Line 88: Unknown ClinGen validity: 'Definitve'
```

### Exit Codes

| Code | Meaning |
|------|---------|
| 0 | Success |
| 1 | Input file not found, or unit test failure |

### Common Errors

| Error | Cause | Fix |
|-------|-------|-----|
| `Missing required field 'X'` | Column missing or empty | Check column names match exactly; ensure no empty cells in required columns |
| `Unknown ACMG class: 'X'` | Typo or unsupported value | Use: P, LP, VUS, LB, B |
| `Unknown ClinGen validity: 'X'` | Typo or unsupported value | Use: Definitive, Strong, Moderate, Limited, No Known. For conditional forms, ensure NDD_Association column is provided |
| `Unknown phenotype match: 'X'` | Typo or unsupported value | Use: Full, Partial, Limited, Non-specific |
| `Unknown inheritance: 'X'` | Typo or unsupported value | Use: de novo, recessive, compound het, dominant, X-linked, unknown |
| `Unknown validation status: 'X'` | Typo or unsupported value | Use: Confirmed, Pipeline, Pending, Pending (primer redesign), Failed, Failed (PCR), False positive, Not done |
| `Unknown exclusion status: 'X'` | Typo or unsupported value | Use: Included, Excluded |

---

## 14. Extending the Framework

### Adding a New Phenotype Source

1. Add the new member to `PhenotypeSource` enum
2. Update `PHENOTYPE_SOURCE_MAP` with string aliases
3. Modify `effective_phenotype()` in `VariantFinding` to define downgrading behavior
4. Update `risk_category()` if the new source has a distinct risk level
5. Add test cases to `SIMULATED_CASES` and `run_simulated_tests()`

### Adding a New Validation Status

1. Add the new member to `ValidationStatus` enum
2. Update `VALIDATION_MAP` with string aliases (including parenthetical forms)
3. Modify `_validation_sufficient()` to define tier eligibility
4. Modify `_is_pending()` if the status should be treated as pending
5. Update `parse_validation()` to handle the new status
6. Add test cases

### Adding a New Tier

1. Add the new member to `Tier` enum with number and description
2. Insert the new tier check in `assign_tier()` at the appropriate hierarchy position
3. Update `assign_proband_tier()` if the hierarchy changes
4. Update summary statistics mapping in `process_tsv_file()`

### Integrating Quantitative HPO Scoring

The current implementation accepts phenotype match as a **categorical input**. To integrate quantitative HPO similarity tools (e.g., LIRICAL, Phenomizer):

1. Add a new column `HPO_Similarity_Score` to the input TSV
2. Modify `row_to_variant_finding()` to parse the score
3. Add a `similarity_score` field to `VariantFinding`
4. Modify `effective_phenotype()` to compute match category from score thresholds

Example threshold mapping:

```python
def score_to_match(score: float) -> PhenotypeMatch:
    if score >= 0.8: return PhenotypeMatch.FULL
    if score >= 0.5: return PhenotypeMatch.PARTIAL
    if score >= 0.3: return PhenotypeMatch.LICC BY-NC 4.0ED
    return PhenotypeMatch.NON_SPECIFIC
```

### Custom Validation Rules

To modify validation sufficiency (e.g., for a laboratory-specific Sanger bypass policy):

1. Edit `_validation_sufficient()` in the script
2. Document the change in your laboratory's SOP
3. Update unit tests to reflect the new rules

**Caution:** The manuscript explicitly recommends against a general Sanger bypass policy for inherited variants until laboratory-specific false-positive rates are established in cohorts of >100 calls.

---

## 15. Testing

### Test Coverage

The built-in test suite (`--test`) covers:

| Test Category | Count | Description |
|---------------|-------|-------------|
| Tier 1 | 2 | Confirmed diagnoses (de novo, X-linked) |
| Tier 2 | 2 | Provisional diagnoses (partial match, VUS+full) |
| Tier 3 | 2 | High-priority candidates (pending, pending primer redesign) |
| Tier 4 | 6 | Low-priority candidates (limited gene, VUS+partial, moderate gene, novel gene, hybrid rating, conditional validity) |
| Tier 5 | 3 | Unresolved (benign, false positive, excluded) |
| Multi-finding | 2 | Highest-tier rule (3 findings → Tier 2; FP filtered → Tier 4) |
| Conservative mode | 4 | Literature-only, Mixed Full, Mixed Partial, Clinical |
| Sub-tier | 5 | A/B/C classification |
| Extended validation | 2 | Not done, Failed PCR |
| NDD-aware parsing | 2 | Conditional validity, hybrid rating |
| **Total** | **29** | |

### Adding New Tests

Add test cases to `SIMULATED_CASES` (for integration testing) and `run_simulated_tests()` (for unit testing):

```python
# In SIMULATED_CASES:
["SIM_CUSTOM_001", "GENEX", "LP", "Definitive", "Full", "Confirmed", 
 "de novo", "Clinical", "Included", "Custom test case", "Yes", "No", "5", "0"],

# In run_simulated_tests():
check("Custom: LP + Definitive + Full + Confirmed = Tier 1", 1,
      VariantFinding("SIM_CUSTOM_001", "GENEX", ACMGClass.LIKELY_PATHOGENIC,
                    ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                    ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))
```

### External Validation

Before clinical use, the framework should be validated against:

1. **Independent cohorts** — Apply to at least one external NDD trio WGS dataset
2. **Inter-rater reliability** — Compute Cohen's kappa for phenotype matching and tier assignment between independent reviewers
3. **Prospective confirmation** — Track validation outcomes to confirm predicted tier stability
4. **Quantitative HPO benchmarking** — Compare manual phenotype match categories against LIRICAL/Phenomizer scores

---

## 16. Version History

### v0.4 (2026-05-22)

- **Added:** NDD-aware ClinGen validity parsing (`parse_clingen_ndd_validity()`)
  - Handles conditional ratings (e.g., "Definitive (skeletal dysplasias)")
  - Handles hybrid ratings (e.g., "Moderate-Definitive" → Moderate)
  - Handles explicit NDD limitations (e.g., "Definitive (ataxia); Limited (NDD)")
- **Added:** Extended validation statuses
  - `Pending_primer_redesign`, `Failed_pcr`, `False_positive`, `Not_done`
  - Asymmetric validation strategy (de novo vs. inherited)
- **Added:** Sub-tier classification (`SubTier` enum, `determine_sub_tier()`) — **EXPERIMENTAL / FUTURE DEVELOPMENT**
  - A/B/C/- variant-level confidence; not part of core manuscript framework
  - Only included in output when `--include-subtier` flag is set
- **Added:** Risk category tracking (`RiskCategory` enum)
  - NONE/LOW/MODERATE/HIGH/N/A
- **Added:** Exclusion status handling (`ExclusionStatus` enum)
  - Excluded probands → Tier 5
- **Added:** WGS-unique status field in `VariantFinding`
- **Added:** Output columns: `Sub_Tier`, `Conservative_Tier`, `Risk_Category`, `WGS_unique`, `Exclusion_Status`, `Validation_Status`
- **Updated:** Simulated test data (27 rows, 29 tests)
- **Updated:** Phenotype source inference for v4 HPO coverage
- **Backward compatible:** v0.3 input files still supported

### v0.3 (2026-05-21)

- **Added:** Phenotype source tracking (`Clinical` / `Literature` / `Mixed` / `NA`)
- **Added:** Conservative sensitivity analysis mode (`--conservative`) implementing Scenario B downgrading rules
- **Added:** Auto-inference of phenotype source from `HPO_Clinician_Count` / `HPO_Datamined_Count`
- **Added:** Output columns `Phenotype_Match`, `Phenotype_Source`, `Effective_Phenotype`, `Conservative_Mode`
- **Added:** 4 conservative-mode unit tests
- **Updated:** Template TSV with phenotype source examples
- **Backward compatible:** Defaults to `Clinical` source when not specified

### v0.2 (2025-05-19)

- Initial public prototype
- Rule-based tier assignment for 5-tier framework
- Simulated test data covering all tier scenarios
- TSV input/output support
- Unit tests (11 tests)

---

## 17. Known Limitations

### Phenotype Matching

- **Manual input:** Phenotype match is accepted as a categorical input, not computed algorithmically
- **Subjectivity:** The 30%/70%/80% overlap thresholds for Full/Partial/Limited are expert consensus, not empirically calibrated
- **Circularity risk:** In v3, 7/42 probands (16.7%) had phenotype match based entirely on datamined terms. In v4, this was eliminated by comprehensive clinician HPO coverage.

### Validation

- **Small sample:** The 100% inherited confirmation rate is based on only 10 completed validations
- **Laboratory-specific:** False-positive rates may vary by sequencing platform, pipeline, and coverage
- **Asymmetric policy:** The de novo vs. inherited validation asymmetry is research-specific, not a clinical recommendation

### NDD-Aware ClinGen Parsing

- **Heuristic-based:** The parsing rules are based on manual curation patterns observed in the manuscript cohort
- **Context-dependent:** Requires accurate `NDD_Association` field for conditional validity parsing
- **Evolving resource:** ClinGen validity categories change over time; snapshot date should be documented

### Automation

- **Not clinically validated:** The prototype was not used for the manuscript analysis and requires prospective validation
- **No HPO similarity integration:** Quantitative tools (LIRICAL, Phenomizer) are not yet integrated

### Generalizability

- **NDD-specific:** The framework was designed for neurodevelopmental disorders; adaptation to other rare disease domains may require modification
- **Cohort enrichment:** The 21.4% Tier 1 yield reflects a deeply pre-tested, unresolved cohort; unselected cohorts will have different distributions
- **Short-read WGS:** The framework does not account for variants detectable only by long-read sequencing

---

## Appendix A: Complete Tier Decision Matrix

| ACMG | ClinGen (NDD) | Phenotype | Validation | Inheritance | Tier | Condition |
|------|---------------|-----------|------------|-------------|------|-----------|
| P/LP | Def/Strong | Full | Confirmed | Any | **1** | Confirmed diagnosis |
| P/LP | Def/Strong | Partial | Confirmed | Any | **2** | Provisional (partial match) |
| VUS | Def/Strong | Full | Confirmed | Any | **2** | Provisional (VUS+full) |
| P/LP | Def/Strong | Full | Pending | Any | **3** | High-priority candidate |
| VUS | Def/Strong | Partial | Confirmed | Any | **4** | VUS with partial match |
| VUS | Def/Strong | Limited | Confirmed | Any | **4** | VUS with limited match |
| Any | Mod/Lim/NoKnown | Any | Confirmed | Any | **4** | Weak gene validity |
| Any | Any | Any | Failed/Pending/Not done/Failed PCR | Any | **5** | Insufficient validation |
| Any | Any | Any | False positive | Any | **5** | Invalidated variant |
| LB/B | Any | Any | Any | Any | **5** | Benign variant |
| Any | Any | Any | Any | Any | **5** | Excluded proband |

*Def = Definitive, Strong = Strong, Mod = Moderate, Lim = Limited, NoKnown = No Known*

---

## Appendix B: Conservative Mode Transformation Table

| Original Source | Original Match | Conservative Match | Typical Tier Change |
|-----------------|----------------|--------------------|---------------------|
| Clinical | Full | Full | None (Tier 1→1) |
| Clinical | Partial | Partial | None (Tier 2→2 or 4→4) |
| Mixed | Full | Partial | Tier 1→2 or Tier 2→4 |
| Mixed | Partial | Limited | Tier 2→4 or Tier 4→5 |
| Literature | Full | Limited | Tier 1→4 or Tier 2→5 |
| Literature | Partial | Limited | Tier 2→4 or Tier 4→5 |
| NA | Any | Limited | Typically Tier 4 or 5 |

---

## Appendix C: NDD-Aware ClinGen Parsing Decision Tree

```
INPUT: clin_gen_string, ndd_association
OUTPUT: ClinGenValidity for NDD context

1. IF clin_gen_string contains "Limited (NDD)":
      → RETURN Limited

2. IF clin_gen_string contains "Moderate-Definitive":
      → RETURN Moderate

3. IF clin_gen_string contains parentheses:
      condition = extract text within parentheses
      IF ndd_association is negative ("No", "No (respiratory)", etc.):
          IF condition is non-NDD (skeletal, ciliary, kidney, etc.):
              → RETURN Limited

4. IF clin_gen_string contains "Strong" AND ndd_association contains "Limited":
      → RETURN Limited

5. Extract main category (before any parentheses/semicolons)
   → RETURN standard category
```

---

## Appendix D: Sub-Tier Decision Matrix

| ACMG | ClinGen (NDD) | Phenotype | Validation | Sub-Tier |
|------|---------------|-----------|------------|----------|
| P/LP | Def/Strong | Any | Confirmed | **A** |
| P/LP | Def/Strong | Any | Pending | **B** |
| VUS | Def/Strong | Full | Confirmed | **B** |
| VUS | Def/Strong | Partial/Limited | Confirmed | **C** |
| P/LP | Mod/Lim/NoKnown | Any | Any | **C** |
| VUS | Mod/Lim/NoKnown | Any | Any | **C** |
| LB/B | Any | Any | Any | **-** |

---

## Appendix E: File Checksums

For reproducibility, verify file integrity:

```bash
sha256sum five_tier_framework_simulated_v0.4.py
# Expected: [to be computed upon release]
```

---

## Appendix F: Glossary

| Term | Definition |
|------|------------|
| **ACMG/AMP** | American College of Medical Genetics and Genomics / Association for Molecular Pathology variant interpretation guidelines |
| **ClinGen** | Clinical Genome Resource gene-disease validity framework |
| **HPO** | Human Phenotype Ontology — standardized vocabulary for phenotypic abnormalities |
| **NDD** | Neurodevelopmental disorder |
| **P/LP** | Pathogenic or Likely Pathogenic (ACMG classification) |
| **VUS** | Variant of Uncertain Significance |
| **WGS** | Whole-genome sequencing |
| **WES** | Whole-exome sequencing |
| **SV** | Structural variant |
| **AB** | Allele balance — proportion of reads supporting the alternate allele |
| **Sanger** | Sanger sequencing — orthogonal validation method |
| **Pipeline-validated** | Variant meets standard bioinformatic quality criteria without orthogonal confirmation |
| **Datamined HPO** | HPO terms extracted from published literature rather than direct clinical observation |
| **Scenario A** | Primary analysis using combined clinician + datamined HPO terms |
| **Scenario B** | Conservative sensitivity analysis using clinician-only HPO terms with downgrading |
| **Sub-tier** | Variant-level confidence classification (A/B/C/-) |
| **Risk category** | Potential for datamined HPO to influence tier assignment (NONE/LOW/MODERATE/HIGH/N/A) |
| **NDD-aware parsing** | Context-specific ClinGen validity parsing that considers NDD association status |

---

*End of MANUAL.md*
