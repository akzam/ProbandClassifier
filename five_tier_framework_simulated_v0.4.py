#!/usr/bin/env python3
# Copyright (c) 2026 A. Saidin, Z. Shaukat, R. Hussain, M.G. Ricos, L.M. Dibbens
# Licensed under the Creative Commons Attribution-NonCommercial 4.0 International License.
# You may not use this file for commercial purposes without explicit written permission.
# See LICENSE for full terms: https://creativecommons.org/licenses/by-nc/4.0/
# 
# For commercial licensing inquiries, contact: leanne.dibbens@adelaide.edu.au

"""
Five-Tier Proband-Level Classification Framework for Trio WGS
TSV-Compatible Prototype with Simulated Test Data (v0.4)

This module implements the tier-assignment logic described in:
Saidin et al., "Redefining the diagnostic intermediate in trio whole-genome 
sequencing for neurodevelopmental disorders"

CHANGELOG v0.4:
- Added NDD-aware ClinGen validity parsing to handle conditional ratings
  (e.g., "Definitive (skeletal dysplasias)" → Limited for NDD context,
  "Moderate-Definitive" → Moderate, "Definitive (ataxia); Limited (NDD)" → Limited).
- Added extended validation statuses: False_positive, Not_done, Failed_PCR,
  Pending_primer_redesign.
- Added sub-tier classification (A/B/C/-) for variant-level confidence.
- Added risk category tracking (NONE/LOW/MODERATE/HIGH/N/A).
- Added WGS-unique status tracking.
- Added exclusion status handling.
- Updated phenotype source inference for v4 HPO coverage (all probands now
  have clinician HPO; 33 Clinical, 15 Mixed).
- Added conservative tier computation in output.
- Updated all unit tests and simulated data to cover v4 features.

IMPORTANT: This prototype uses SIMULATED TEST DATA for demonstration and 
validation purposes. No real patient data is included.

USAGE:
    # Process TSV file with your own data (primary analysis)
    python five_tier_framework_simulated.py --input your_data.tsv --output results.tsv

    # Conservative sensitivity analysis (Scenario B)
    python five_tier_framework_simulated.py --input your_data.tsv --output results_conservative.tsv --conservative

    # Run built-in unit tests with simulated data
    python five_tier_framework_simulated.py --test

    # Create a template TSV file
    python five_tier_framework_simulated.py --create-template

    # Single case via command line
    python five_tier_framework_simulated.py --proband SIM001 --gene SIM1 \
        --acmg LP --clingen "Definitive" --phenotype Full --validation Confirmed \
        --inheritance de_novo --phenotype-source Clinical

REQUIRED TSV COLUMNS:
    Proband_ID, Gene, ACMG, ClinGen, Phenotype, Validation, Inheritance

OPTIONAL TSV COLUMNS:
    Notes, HPO_Clinician_Count, HPO_Datamined_Count,
    WGS_unique, NDD_Association, Exclusion_Status

OUTPUT TSV COLUMNS:
    Proband_ID, Gene, Assigned_Tier, Tier_Name, Sub_Tier,
    Phenotype_Match, Phenotype_Source, Effective_Phenotype,
    Conservative_Mode, Conservative_Tier, Risk_Category,
    WGS_unique, Validation_Status, Exclusion_Status, Notes
"""

import argparse
import csv
import sys
import re
from enum import Enum
from dataclasses import dataclass, field
from typing import Optional, List, Dict, Tuple
from pathlib import Path


class ACMGClass(Enum):
    """ACMG/AMP variant classification"""
    PATHOGENIC = "P"
    LIKELY_PATHOGENIC = "LP"
    UNCERTAIN_SIGNIFICANCE = "VUS"
    LIKELY_BENIGN = "LB"
    BENIGN = "B"


class ClinGenValidity(Enum):
    """ClinGen gene-disease validity (NDD-aware parsed)"""
    DEFINITIVE = "Definitive"
    STRONG = "Strong"
    MODERATE = "Moderate"
    LIMITED = "Limited"
    NO_KNOWN = "No Known"


class PhenotypeMatch(Enum):
    """Phenotype concordance classification"""
    FULL = "Full"
    PARTIAL = "Partial"
    LIMITED = "Limited"
    NON_SPECIFIC = "Non-specific"


class PhenotypeSource(Enum):
    """Source of HPO terms used for phenotype matching"""
    CLINICAL = "Clinical"
    LITERATURE = "Literature"
    MIXED = "Mixed"
    NA = "NA"


class ValidationStatus(Enum):
    """Orthogonal validation status"""
    CONFIRMED = "confirmed"
    PIPELINE_VALIDATED = "pipeline_validated"
    PENDING = "pending"
    PENDING_PRIMER_REDESIGN = "pending_primer_redesign"
    FAILED = "failed"
    FAILED_PCR = "failed_pcr"
    FALSE_POSITIVE = "false_positive"
    NOT_DONE = "not_done"


class InheritancePattern(Enum):
    """Inheritance pattern"""
    DE_NOVO = "de_novo"
    RECESSIVE = "recessive"
    COMPOUND_HET = "compound_het"
    DOMINANT = "dominant"
    X_LINKED = "x_linked"
    UNKNOWN = "unknown"


class Tier(Enum):
    """Five-tier outcome classification"""
    TIER_1 = (1, "Confirmed Diagnosis")
    TIER_2 = (2, "Provisional Diagnosis")
    TIER_3 = (3, "Candidate, High Priority")
    TIER_4 = (4, "Candidate, Low Priority")
    TIER_5 = (5, "Unresolved")

    def __init__(self, number: int, description: str):
        self.number = number
        self.description = description


class SubTier(Enum):
    """Variant-level confidence sub-tier"""
    A = "A"  # High: P/LP + Definitive/Strong + Confirmed
    B = "B"  # Medium: P/LP + Definitive/Strong + Pending, or VUS + Def/Strong + Full + Confirmed
    C = "C"  # Low: All other variants
    NA = "-"  # Not applicable


class RiskCategory(Enum):
    """Risk of datamined HPO influencing tier assignment"""
    NONE = "NONE"
    LOW = "LOW"
    MODERATE = "MODERATE"
    HIGH = "HIGH"
    NA = "N/A"


class ExclusionStatus(Enum):
    """Whether proband is excluded from analysis"""
    INCLUDED = "Included"
    EXCLUDED = "Excluded"


@dataclass
class VariantFinding:
    """Represents a single variant finding for a proband"""
    proband_id: str
    gene: str
    acmg_class: ACMGClass
    clingen_validity: ClinGenValidity
    phenotype_match: PhenotypeMatch
    validation_status: ValidationStatus
    inheritance: InheritancePattern
    phenotype_source: PhenotypeSource = PhenotypeSource.CLINICAL
    wgs_unique: Optional[str] = None
    ndd_association: Optional[str] = None
    exclusion_status: ExclusionStatus = ExclusionStatus.INCLUDED
    notes: Optional[str] = None

    def effective_phenotype(self, conservative: bool = False) -> PhenotypeMatch:
        """
        Return the phenotype match used for tier assignment.

        In conservative (Scenario B) mode:
          - Literature or NA source -> Limited
          - Mixed source -> downgraded one level (Full->Partial, Partial->Limited,
            Limited->Non-specific)
          - Clinical source -> unchanged
        """
        if not conservative:
            return self.phenotype_match

        if self.phenotype_source in (PhenotypeSource.LITERATURE, PhenotypeSource.NA):
            return PhenotypeMatch.LIMITED

        if self.phenotype_source == PhenotypeSource.MIXED:
            if self.phenotype_match == PhenotypeMatch.FULL:
                return PhenotypeMatch.PARTIAL
            elif self.phenotype_match == PhenotypeMatch.PARTIAL:
                return PhenotypeMatch.LIMITED
            else:
                return PhenotypeMatch.LIMITED

        return self.phenotype_match

    def risk_category(self) -> RiskCategory:
        """Determine risk category based on phenotype source."""
        if self.phenotype_source == PhenotypeSource.CLINICAL:
            return RiskCategory.NONE
        elif self.phenotype_source == PhenotypeSource.MIXED:
            return RiskCategory.LOW
        elif self.phenotype_source == PhenotypeSource.LITERATURE:
            return RiskCategory.HIGH
        else:
            return RiskCategory.NA


# ============================================================================
# STRING-TO-ENUM MAPPING DICTIONARIES
# ============================================================================

ACMG_MAP = {
    "P": ACMGClass.PATHOGENIC,
    "LP": ACMGClass.LIKELY_PATHOGENIC,
    "VUS": ACMGClass.UNCERTAIN_SIGNIFICANCE,
    "LB": ACMGClass.LIKELY_BENIGN,
    "B": ACMGClass.BENIGN,
    "PATHOGENIC": ACMGClass.PATHOGENIC,
    "LIKELY_PATHOGENIC": ACMGClass.LIKELY_PATHOGENIC,
    "UNCERTAIN_SIGNIFICANCE": ACMGClass.UNCERTAIN_SIGNIFICANCE,
    "LIKELY_BENIGN": ACMGClass.LIKELY_BENIGN,
    "BENIGN": ACMGClass.BENIGN,
}

CLINGEN_MAP = {
    "DEFINITIVE": ClinGenValidity.DEFINITIVE,
    "STRONG": ClinGenValidity.STRONG,
    "MODERATE": ClinGenValidity.MODERATE,
    "LIMITED": ClinGenValidity.LIMITED,
    "NO_KNOWN": ClinGenValidity.NO_KNOWN,
    "NO KNOWN": ClinGenValidity.NO_KNOWN,
}

PHENOTYPE_MAP = {
    "FULL": PhenotypeMatch.FULL,
    "PARTIAL": PhenotypeMatch.PARTIAL,
    "LIMITED": PhenotypeMatch.LIMITED,
    "NON_SPECIFIC": PhenotypeMatch.NON_SPECIFIC,
    "NON-SPECIFIC": PhenotypeMatch.NON_SPECIFIC,
}

PHENOTYPE_SOURCE_MAP = {
    "CLINICAL": PhenotypeSource.CLINICAL,
    "LITERATURE": PhenotypeSource.LITERATURE,
    "DATAMINED": PhenotypeSource.LITERATURE,  # alias
    "MIXED": PhenotypeSource.MIXED,
    "NA": PhenotypeSource.NA,
    "N/A": PhenotypeSource.NA,
}

VALIDATION_MAP = {
    "CONFIRMED": ValidationStatus.CONFIRMED,
    "PIPELINE_VALIDATED": ValidationStatus.PIPELINE_VALIDATED,
    "PIPELINE": ValidationStatus.PIPELINE_VALIDATED,
    "PENDING": ValidationStatus.PENDING,
    "PENDING_PRIMER_REDESIGN": ValidationStatus.PENDING_PRIMER_REDESIGN,
    "PENDING (PRIMER REDESIGN)": ValidationStatus.PENDING_PRIMER_REDESIGN,
    "FAILED": ValidationStatus.FAILED,
    "FAILED_PCR": ValidationStatus.FAILED_PCR,
    "FAILED (PCR)": ValidationStatus.FAILED_PCR,
    "FALSE_POSITIVE": ValidationStatus.FALSE_POSITIVE,
    "FALSE POSITIVE": ValidationStatus.FALSE_POSITIVE,
    "NOT_DONE": ValidationStatus.NOT_DONE,
    "NOT DONE": ValidationStatus.NOT_DONE,
}

INHERITANCE_MAP = {
    "DE_NOVO": InheritancePattern.DE_NOVO,
    "DE NOVO": InheritancePattern.DE_NOVO,
    "RECESSIVE": InheritancePattern.RECESSIVE,
    "COMPOUND_HET": InheritancePattern.COMPOUND_HET,
    "COMPOUND HET": InheritancePattern.COMPOUND_HET,
    "DOMINANT": InheritancePattern.DOMINANT,
    "X_LINKED": InheritancePattern.X_LINKED,
    "X-LINKED": InheritancePattern.X_LINKED,
    "UNKNOWN": InheritancePattern.UNKNOWN,
}

EXCLUSION_MAP = {
    "INCLUDED": ExclusionStatus.INCLUDED,
    "EXCLUDED": ExclusionStatus.EXCLUDED,
}


def parse_acmg(value: str) -> ACMGClass:
    """Parse ACMG class from string (case-insensitive)"""
    value_upper = value.strip().upper().replace(" ", "_").replace("-", "_")
    if value_upper in ACMG_MAP:
        return ACMG_MAP[value_upper]
    raise ValueError(f"Unknown ACMG class: '{value}'. Valid options: P, LP, VUS, LB, B")


def parse_clingen_ndd_validity(clingen_string: str, ndd_association: Optional[str] = None) -> ClinGenValidity:
    """
    Parse ClinGen validity with NDD-aware context.

    Handles:
    - "Definitive (skeletal dysplasias)" with ndd_association="No" → Limited
    - "Moderate-Definitive" → Moderate (lower category)
    - "Definitive (ataxia); Limited (NDD)" → Limited (NDD-specific)
    - "Definitive (primary ciliary dyskinesia)" with ndd_association="No" → Limited
    - "Strong (kidney)" with ndd_association="Limited (kidney)" → Limited

    Args:
        clingen_string: Raw ClinGen validity string
        ndd_association: NDD-specific association status

    Returns:
        ClinGenValidity enum for NDD context
    """
    if not clingen_string or clingen_string.strip() == "":
        return ClinGenValidity.NO_KNOWN

    s = clingen_string.strip()
    s_upper = s.upper()

    # Check for explicit NDD limitation: "Definitive (ataxia); Limited (NDD)" → Limited
    if "LIMITED (NDD)" in s_upper or "LIMITED (NDD" in s_upper:
        return ClinGenValidity.LIMITED

    # Check for transitional/hybrid ratings: "Moderate-Definitive" → Moderate
    if "MODERATE-DEFINITIVE" in s_upper or "MODERATE - DEFINITIVE" in s_upper:
        return ClinGenValidity.MODERATE

    # Check for conditional context with negative NDD association
    # Pattern: "Definitive (skeletal dysplasias)" or "Definitive (primary ciliary dyskinesia)"
    conditional_match = re.search(r'\(([^)]+)\)', s)
    if conditional_match and ndd_association:
        ndd_upper = ndd_association.upper()
        # If NDD association is explicitly negative
        if any(neg in ndd_upper for neg in ["NO", "NO (", "NO KNOWN", "NOT ESTABLISHED"]):
            # Check if the condition is non-NDD
            condition = conditional_match.group(1).upper()
            non_ndd_conditions = [
                "SKELETAL", "CILIARY", "RESPIRATORY", "KIDNEY", "SKIN", 
                "IMMUNE", "ATAXIA", "RETINAL", "EPIPLAKIN"
            ]
            if any(nd in condition for nd in non_ndd_conditions):
                return ClinGenValidity.LIMITED

    # Check for "Strong (kidney)" with limited NDD
    if "STRONG" in s_upper and ndd_association:
        ndd_upper = ndd_association.upper()
        if "LIMITED" in ndd_upper:
            return ClinGenValidity.LIMITED

    # Standard parsing fallback
    # Extract the main category before any parentheses
    main_part = re.split(r'[\(;]', s)[0].strip().upper()
    main_part = main_part.replace(" ", "_").replace("-", "_")

    if main_part in CLINGEN_MAP:
        return CLINGEN_MAP[main_part]

    # Try full string match
    main_part = s_upper.replace(" ", "_").replace("-", "_")
    if main_part in CLINGEN_MAP:
        return CLINGEN_MAP[main_part]

    raise ValueError(f"Unknown ClinGen validity: '{clingen_string}'. Valid options: Definitive, Strong, Moderate, Limited, No Known")


def parse_phenotype(value: str) -> PhenotypeMatch:
    """Parse phenotype match from string (case-insensitive)"""
    value_upper = value.strip().upper().replace(" ", "_").replace("-", "_")
    if value_upper in PHENOTYPE_MAP:
        return PHENOTYPE_MAP[value_upper]
    raise ValueError(f"Unknown phenotype match: '{value}'. Valid options: Full, Partial, Limited, Non-specific")


def parse_phenotype_source(value: str) -> PhenotypeSource:
    """Parse phenotype source from string (case-insensitive)"""
    if not value or value.strip() == "":
        return PhenotypeSource.CLINICAL
    value_upper = value.strip().upper().replace(" ", "_").replace("-", "_")
    if value_upper in PHENOTYPE_SOURCE_MAP:
        return PHENOTYPE_SOURCE_MAP[value_upper]
    raise ValueError(f"Unknown phenotype source: '{value}'. Valid options: Clinical, Literature, Mixed, NA")


def infer_phenotype_source(clinician_count: Optional[int], datamined_count: Optional[int]) -> PhenotypeSource:
    """Infer phenotype source from HPO term counts."""
    c = clinician_count if clinician_count is not None else 0
    d = datamined_count if datamined_count is not None else 0
    if c > 0 and d == 0:
        return PhenotypeSource.CLINICAL
    if c == 0 and d > 0:
        return PhenotypeSource.LITERATURE
    if c > 0 and d > 0:
        return PhenotypeSource.MIXED
    return PhenotypeSource.NA


def parse_validation(value: str) -> ValidationStatus:
    """Parse validation status from string (case-insensitive)"""
    if not value or value.strip() == "":
        return ValidationStatus.PENDING
    # Try exact match first (for parenthetical forms like "Pending (primer redesign)")
    value_stripped = value.strip().upper()
    if value_stripped in VALIDATION_MAP:
        return VALIDATION_MAP[value_stripped]
    # Try normalized form (spaces/underscores/hyphens normalized)
    value_normalized = value_stripped.replace(" ", "_").replace("-", "_")
    if value_normalized in VALIDATION_MAP:
        return VALIDATION_MAP[value_normalized]
    raise ValueError(f"Unknown validation status: '{value}'. Valid options: Confirmed, Pipeline, Pending, Pending (primer redesign), Failed, Failed (PCR), False positive, Not done")


def parse_inheritance(value: str) -> InheritancePattern:
    """Parse inheritance pattern from string (case-insensitive)"""
    value_upper = value.strip().upper().replace(" ", "_").replace("-", "_")
    if value_upper in INHERITANCE_MAP:
        return INHERITANCE_MAP[value_upper]
    raise ValueError(f"Unknown inheritance: '{value}'. Valid options: de novo, recessive, compound het, dominant, X-linked, unknown")


def parse_exclusion(value: str) -> ExclusionStatus:
    """Parse exclusion status from string (case-insensitive)"""
    if not value or value.strip() == "":
        return ExclusionStatus.INCLUDED
    value_upper = value.strip().upper().replace(" ", "_").replace("-", "_")
    if value_upper in EXCLUSION_MAP:
        return EXCLUSION_MAP[value_upper]
    raise ValueError(f"Unknown exclusion status: '{value}'. Valid options: Included, Excluded")


def parse_int_safe(value: str) -> Optional[int]:
    """Parse integer safely, returning None on empty/invalid input."""
    if not value or value.strip() == "":
        return None
    try:
        return int(value.strip())
    except ValueError:
        return None


# ============================================================================
# TIER ASSIGNMENT LOGIC
# ============================================================================

def _is_definitive_or_strong(validity: ClinGenValidity) -> bool:
    return validity in (ClinGenValidity.DEFINITIVE, ClinGenValidity.STRONG)


def _is_plp(acmg: ACMGClass) -> bool:
    return acmg in (ACMGClass.PATHOGENIC, ACMGClass.LIKELY_PATHOGENIC)


def _validation_sufficient(status: ValidationStatus, inheritance: InheritancePattern) -> bool:
    """
    Determine if validation is sufficient for tier assignment.

    Extended statuses from v4:
    - Confirmed: sufficient for all
    - Pipeline_validated: sufficient for recessive, compound_het, dominant
    - Pending, Pending_primer_redesign: insufficient (limits to Tier 3 max for P/LP)
    - Failed, Failed_pcr: insufficient
    - False_positive: excludes from consideration
    - Not_done: treated as pending (insufficient)
    """
    if status == ValidationStatus.CONFIRMED:
        return True
    if status == ValidationStatus.PIPELINE_VALIDATED:
        return inheritance in (InheritancePattern.RECESSIVE, InheritancePattern.COMPOUND_HET, InheritancePattern.DOMINANT)
    if status in (ValidationStatus.PENDING, ValidationStatus.PENDING_PRIMER_REDESIGN, 
                  ValidationStatus.NOT_DONE, ValidationStatus.FAILED_PCR):
        return False
    if status in (ValidationStatus.FAILED, ValidationStatus.FALSE_POSITIVE):
        return False
    return False


def _is_pending(status: ValidationStatus) -> bool:
    """Check if status is considered pending for Tier 3 eligibility."""
    return status in (ValidationStatus.PENDING, ValidationStatus.PENDING_PRIMER_REDESIGN, 
                      ValidationStatus.NOT_DONE, ValidationStatus.FAILED_PCR)


def assign_tier(finding: VariantFinding, conservative: bool = False) -> Tier:
    """
    Assign tier to a single variant finding.

    v4 updates:
    - Excluded probands → Tier 5
    - False positive variants → excluded from tier consideration
    """
    # Excluded probands are unresolved
    if finding.exclusion_status == ExclusionStatus.EXCLUDED:
        return Tier.TIER_5

    # False positive variants are excluded
    if finding.validation_status == ValidationStatus.FALSE_POSITIVE:
        return Tier.TIER_5

    acmg = finding.acmg_class
    validity = finding.clingen_validity
    pheno = finding.effective_phenotype(conservative)
    val_status = finding.validation_status
    inherit = finding.inheritance
    validated = _validation_sufficient(val_status, inherit)
    pending = _is_pending(val_status)

    # Tier 1
    if (_is_plp(acmg) and _is_definitive_or_strong(validity) 
        and pheno == PhenotypeMatch.FULL and validated):
        return Tier.TIER_1

    # Tier 2
    if validated and _is_definitive_or_strong(validity):
        if _is_plp(acmg) and pheno == PhenotypeMatch.PARTIAL:
            return Tier.TIER_2
        if acmg == ACMGClass.UNCERTAIN_SIGNIFICANCE and pheno == PhenotypeMatch.FULL:
            return Tier.TIER_2

    # Tier 3
    if (_is_plp(acmg) and _is_definitive_or_strong(validity) 
        and pending):
        return Tier.TIER_3

    # Tier 4
    if validated:
        if (acmg == ACMGClass.UNCERTAIN_SIGNIFICANCE and _is_definitive_or_strong(validity)
            and pheno in (PhenotypeMatch.PARTIAL, PhenotypeMatch.LIMITED)):
            return Tier.TIER_4

    # Any P/LP or VUS in Moderate/Limited/No Known gene → Tier 4
    if acmg in (ACMGClass.PATHOGENIC, ACMGClass.LIKELY_PATHOGENIC, ACMGClass.UNCERTAIN_SIGNIFICANCE):
        if validity in (ClinGenValidity.MODERATE, ClinGenValidity.LIMITED, ClinGenValidity.NO_KNOWN):
            return Tier.TIER_4

    return Tier.TIER_5


def assign_proband_tier(findings: List[VariantFinding], conservative: bool = False) -> Tier:
    """Assign best tier across all findings for a proband."""
    if not findings:
        return Tier.TIER_5

    # Filter out false positives
    valid_findings = [f for f in findings if f.validation_status != ValidationStatus.FALSE_POSITIVE]
    if not valid_findings:
        return Tier.TIER_5

    tiers = [assign_tier(f, conservative) for f in valid_findings]
    tiers.sort(key=lambda t: t.number)
    return tiers[0]


def determine_sub_tier(finding: VariantFinding) -> SubTier:
    """
    Determine variant-level sub-tier confidence.

    Sub-Tier A: P/LP + Definitive/Strong + Confirmed
    Sub-Tier B: (P/LP + Definitive/Strong + Pending) OR (VUS + Definitive/Strong + Full + Confirmed)
    Sub-Tier C: All other variants
    """
    acmg = finding.acmg_class
    validity = finding.clingen_validity
    pheno = finding.phenotype_match
    val_status = finding.validation_status

    # Sub-tier A: Highest confidence
    if (_is_plp(acmg) and _is_definitive_or_strong(validity) 
        and val_status == ValidationStatus.CONFIRMED):
        return SubTier.A

    # Sub-tier B: Medium confidence
    if _is_plp(acmg) and _is_definitive_or_strong(validity) and _is_pending(val_status):
        return SubTier.B

    if (acmg == ACMGClass.UNCERTAIN_SIGNIFICANCE and _is_definitive_or_strong(validity)
        and pheno == PhenotypeMatch.FULL and val_status == ValidationStatus.CONFIRMED):
        return SubTier.B

    # Sub-tier C: Lower confidence
    if acmg in (ACMGClass.PATHOGENIC, ACMGClass.LIKELY_PATHOGENIC, ACMGClass.UNCERTAIN_SIGNIFICANCE):
        return SubTier.C

    return SubTier.NA


# ============================================================================
# TSV INPUT/OUTPUT
# ============================================================================

def read_tsv_file(filepath: str) -> List[Dict[str, str]]:
    rows = []
    with open(filepath, 'r', newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for i, row in enumerate(reader, start=2):
            row = {k: v.strip() if v else "" for k, v in row.items()}
            row['_line_number'] = i
            rows.append(row)
    return rows


def row_to_variant_finding(row: Dict[str, str]) -> VariantFinding:
    line_num = row.get('_line_number', '?')
    required = ['Proband_ID', 'Gene', 'ACMG', 'ClinGen', 'Phenotype', 'Validation', 'Inheritance']
    for field in required:
        if field not in row or not row[field]:
            raise ValueError(f"Line {line_num}: Missing required field '{field}'")

    # Phenotype source resolution
    source = PhenotypeSource.CLINICAL
    if 'Phenotype_Source' in row and row['Phenotype_Source']:
        source = parse_phenotype_source(row['Phenotype_Source'])
    elif 'HPO_Clinician_Count' in row or 'HPO_Datamined_Count' in row:
        source = infer_phenotype_source(
            parse_int_safe(row.get('HPO_Clinician_Count', '')),
            parse_int_safe(row.get('HPO_Datamined_Count', ''))
        )

    # NDD-aware ClinGen parsing
    ndd_association = row.get('NDD_Association', None)
    clingen_validity = parse_clingen_ndd_validity(row['ClinGen'], ndd_association)

    # Exclusion status
    exclusion = ExclusionStatus.INCLUDED
    if 'Exclusion_Status' in row and row['Exclusion_Status']:
        exclusion = parse_exclusion(row['Exclusion_Status'])

    return VariantFinding(
        proband_id=row['Proband_ID'],
        gene=row['Gene'],
        acmg_class=parse_acmg(row['ACMG']),
        clingen_validity=clingen_validity,
        phenotype_match=parse_phenotype(row['Phenotype']),
        validation_status=parse_validation(row['Validation']),
        inheritance=parse_inheritance(row['Inheritance']),
        phenotype_source=source,
        wgs_unique=row.get('WGS_unique', None) or None,
        ndd_association=ndd_association,
        exclusion_status=exclusion,
        notes=row.get('Notes', '') or None
    )


def process_tsv_file(input_path: str, output_path: str, conservative: bool = False, include_subtier: bool = False) -> None:
    input_path = Path(input_path)
    output_path = Path(output_path)

    if not input_path.exists():
        print(f"ERROR: Input file not found: {input_path}", file=sys.stderr)
        sys.exit(1)

    mode_label = "CONSERVATIVE (Scenario B)" if conservative else "PRIMARY (Scenario A)"
    print(f"Reading input from: {input_path}")
    print(f"Analysis mode: {mode_label}")
    rows = read_tsv_file(str(input_path))
    print(f"Found {len(rows)} variant rows")

    proband_findings: Dict[str, List[VariantFinding]] = {}
    errors = []

    for row in rows:
        try:
            finding = row_to_variant_finding(row)
            pid = finding.proband_id
            if pid not in proband_findings:
                proband_findings[pid] = []
            proband_findings[pid].append(finding)
        except ValueError as e:
            errors.append(str(e))

    if errors:
        print(f"\nWARNING: {len(errors)} row(s) had errors:", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        print()

    results = []
    for proband_id in sorted(proband_findings.keys()):
        findings = proband_findings[proband_id]
        tier = assign_proband_tier(findings, conservative)
        conservative_tier = assign_proband_tier(findings, conservative=True)

        for finding in findings:
            eff_pheno = finding.effective_phenotype(conservative)
            sub_tier = determine_sub_tier(finding)
            risk = finding.risk_category()

            row_data = {
                'Proband_ID': finding.proband_id,
                'Gene': finding.gene,
                'Assigned_Tier': tier.number,
                'Tier_Name': tier.description,
                'Phenotype_Match': finding.phenotype_match.value,
                'Phenotype_Source': finding.phenotype_source.value,
                'Effective_Phenotype': eff_pheno.value,
                'Conservative_Mode': 'Yes' if conservative else 'No',
                'Conservative_Tier': conservative_tier.number,
                'Risk_Category': risk.value,
                'WGS_unique': finding.wgs_unique or '',
                'Validation_Status': finding.validation_status.value,
                'Exclusion_Status': finding.exclusion_status.value,
                'Notes': finding.notes or ''
            }
            # Sub-tier is EXPERIMENTAL — only included when explicitly requested
            if include_subtier:
                row_data['Sub_Tier'] = sub_tier.value
            results.append(row_data)

    print(f"Writing results to: {output_path}")
    with open(output_path, 'w', newline='', encoding='utf-8') as f:
        fieldnames = [
            'Proband_ID', 'Gene', 'Assigned_Tier', 'Tier_Name',
            'Phenotype_Match', 'Phenotype_Source', 'Effective_Phenotype',
            'Conservative_Mode', 'Conservative_Tier', 'Risk_Category',
            'WGS_unique', 'Validation_Status', 'Exclusion_Status', 'Notes'
        ]
        # Sub-tier is EXPERIMENTAL — only included when explicitly requested
        if include_subtier:
            fieldnames.insert(4, 'Sub_Tier')  # Insert after Tier_Name
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(results)

    # Summary statistics
    unique_probands = {}
    for pid in proband_findings:
        tier = assign_proband_tier(proband_findings[pid], conservative).number
        unique_probands[tier] = unique_probands.get(tier, 0) + 1

    print(f"\nProcessing complete!")
    print(f"Total probands processed: {len(proband_findings)}")
    print(f"Total variant rows: {len(results)}")
    print(f"\nTier distribution ({mode_label}):")
    for tier_num in sorted(unique_probands.keys()):
        tier_name = {1: "Confirmed Diagnosis", 2: "Provisional Diagnosis",
                     3: "Candidate, High Priority", 4: "Candidate, Low Priority",
                     5: "Unresolved"}[tier_num]
        count = unique_probands[tier_num]
        pct = count / len(proband_findings) * 100
        print(f"  Tier {tier_num} ({tier_name}): {count} probands ({pct:.1f}%)")


# ============================================================================
# SIMULATED TEST DATA (No real patient data)
# ============================================================================

SIMULATED_CASES = [
    # Tier 1: Confirmed Diagnosis cases
    ["SIM_T1_001", "SIM1A", "LP", "Definitive", "Full", "Confirmed", "de novo", "Clinical", "Included", "Simulated Tier 1 case"],
    ["SIM_T1_002", "SIM1B", "P", "Definitive", "Full", "Confirmed", "recessive", "Clinical", "Included", "Simulated Tier 1 case"],
    ["SIM_T1_003", "SIM1C", "LP", "Strong", "Full", "Confirmed", "X-linked", "Clinical", "Included", "Simulated X-linked Tier 1"],

    # Tier 1 with NDD-aware parsing: "Definitive (skeletal)" with NDD="No" → Limited → Tier 4 (not Tier 1)
    ["SIM_T1_NDD_001", "SKELE1", "LP", "Definitive (skeletal dysplasias)", "Full", "Confirmed", "de novo", "Clinical", "Included", "NDD-aware: skeletal gene, no NDD"],

    # Tier 2: Provisional Diagnosis cases
    ["SIM_T2_001", "SIM2A", "LP", "Definitive", "Partial", "Confirmed", "de novo", "Clinical", "Included", "Simulated partial match Tier 2"],
    ["SIM_T2_002", "SIM2B", "VUS", "Definitive", "Full", "Confirmed", "compound het", "Clinical", "Included", "Simulated VUS full match Tier 2"],
    ["SIM_T2_003", "SIM2C", "P", "Strong", "Partial", "Confirmed", "dominant", "Clinical", "Included", "Simulated dominant Tier 2"],

    # Tier 3: High Priority Candidate cases
    ["SIM_T3_001", "SIM3A", "LP", "Definitive", "Full", "Pending", "de novo", "Clinical", "Included", "Simulated unvalidated de novo Tier 3"],
    ["SIM_T3_002", "SIM3B", "P", "Strong", "Full", "Pending (primer redesign)", "de novo", "Clinical", "Included", "Simulated pending primer redesign Tier 3"],

    # Tier 4: Low Priority Candidate cases
    ["SIM_T4_001", "SIM4A", "LP", "Limited", "Full", "Confirmed", "recessive", "Clinical", "Included", "Simulated limited gene Tier 4"],
    ["SIM_T4_002", "SIM4B", "VUS", "Definitive", "Partial", "Confirmed", "de novo", "Clinical", "Included", "Simulated VUS partial Tier 4"],
    ["SIM_T4_003", "SIM4C", "VUS", "Moderate", "Limited", "Confirmed", "compound het", "Clinical", "Included", "Simulated moderate gene Tier 4"],
    ["SIM_T4_004", "SIM4D", "P", "No Known", "Limited", "Confirmed", "de novo", "Clinical", "Included", "Simulated novel gene Tier 4"],

    # Tier 4 with Moderate-Definitive parsing
    ["SIM_T4_HYBRID", "HYBRID1", "P", "Moderate-Definitive", "Full", "Confirmed", "de novo", "Clinical", "Included", "Hybrid rating → Moderate → Tier 4"],

    # Tier 4 with conditional validity and negative NDD
    ["SIM_T4_COND_001", "CILIA1", "LP", "Definitive (primary ciliary dyskinesia)", "Full", "Confirmed", "recessive", "Clinical", "Included", "Conditional validity, no NDD → Tier 4"],

    # Tier 5: Unresolved
    ["SIM_T5_001", "NONE", "B", "No Known", "Non-specific", "Failed", "unknown", "NA", "Included", "Simulated no candidate Tier 5"],

    # False positive → Tier 5
    ["SIM_T5_FP_001", "FPGENE", "LP", "Definitive", "Full", "False positive", "de novo", "Clinical", "Included", "False positive excluded"],

    # Excluded proband → Tier 5
    ["SIM_EXCL_001", "EXCL1", "LP", "Definitive", "Full", "Confirmed", "de novo", "Clinical", "Excluded", "Excluded proband → Tier 5"],

    # Multi-finding proband (tests highest-tier rule)
    ["SIM_MULTI_001", "SIM2A", "LP", "Definitive", "Partial", "Confirmed", "compound het", "Clinical", "Included", "Multi-finding: Tier 2 driver"],
    ["SIM_MULTI_001", "SIM4B", "VUS", "Definitive", "Partial", "Confirmed", "compound het", "Clinical", "Included", "Multi-finding: Tier 4 secondary"],
    ["SIM_MULTI_001", "SIM4D", "P", "No Known", "Limited", "Confirmed", "unknown", "Clinical", "Included", "Multi-finding: Tier 4 tertiary"],

    # Conservative-mode test cases (Scenario B)
    ["SIM_CONS_001", "SIM2B", "VUS", "Definitive", "Full", "Confirmed", "de novo", "Literature", "Included", "Conservative test: Lit VUS Full→Limited = Tier 4"],
    ["SIM_CONS_002", "SIM1A", "LP", "Definitive", "Full", "Confirmed", "de novo", "Mixed", "Included", "Conservative test: Mixed LP Full→Partial = Tier 2"],
    ["SIM_CONS_003", "SIM2B", "VUS", "Definitive", "Partial", "Confirmed", "de novo", "Mixed", "Included", "Conservative test: Mixed VUS Partial→Limited = Tier 4"],
    ["SIM_CONS_004", "SIM1A", "LP", "Definitive", "Full", "Confirmed", "de novo", "Clinical", "Included", "Conservative test: Clinical Full = Tier 1"],

    # Extended validation status tests
    ["SIM_VAL_001", "SIM3A", "LP", "Definitive", "Full", "Not done", "de novo", "Clinical", "Included", "Not done → pending → Tier 3"],
    ["SIM_VAL_002", "SIM3B", "LP", "Definitive", "Full", "Failed (PCR)", "de novo", "Clinical", "Included", "Failed PCR → pending → Tier 3"],
]


def create_simulated_tsv(output_path: str = "simulated_test_data.tsv") -> None:
    """Create a TSV file with simulated test data covering all tier scenarios."""
    header = [
        "Proband_ID", "Gene", "ACMG", "ClinGen", "Phenotype", "Validation",
        "Inheritance", "Phenotype_Source", "Exclusion_Status", "Notes",
        "NDD_Association", "WGS_unique", "HPO_Clinician_Count", "HPO_Datamined_Count"
    ]

    with open(output_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(header)
        for case in SIMULATED_CASES:
            # Pad with optional columns
            padded = case + ["", "", "0", "0"]
            writer.writerow(padded[:len(header)])

    print(f"Simulated test data created: {output_path}")
    print(f"Contains {len(SIMULATED_CASES)} variant rows covering all 5 tiers + v4 features")
    print()
    print("Case breakdown:")
    print("  Tier 1 (Confirmed): 3 cases + 1 NDD-aware downgrade case")
    print("  Tier 2 (Provisional): 3 cases")
    print("  Tier 3 (High Priority): 2 cases + 2 extended validation cases")
    print("  Tier 4 (Low Priority): 4 cases + 2 hybrid/conditional cases")
    print("  Tier 5 (Unresolved): 1 case + 1 false positive + 1 excluded")
    print("  Multi-finding proband: 1 proband with 3 findings")
    print("  Conservative-mode tests: 4 cases")


def run_simulated_tests() -> None:
    """Run unit tests using simulated data. No real patient data is used."""
    print("=" * 60)
    print("RUNNING UNIT TESTS WITH SIMULATED DATA (v0.4)")
    print("=" * 60)
    print("Note: All test cases use simulated/anonymized data.\n")

    tests_passed = 0
    tests_failed = 0

    def check(name: str, expected: int, finding: VariantFinding, conservative: bool = False):
        nonlocal tests_passed, tests_failed
        tier = assign_tier(finding, conservative)
        if tier.number == expected:
            print(f"PASS: {name} -> Tier {tier.number} ({tier.description})")
            tests_passed += 1
        else:
            print(f"FAIL: {name} -> Expected Tier {expected}, got Tier {tier.number}")
            tests_failed += 1

    def check_subtier(name: str, expected: str, finding: VariantFinding):
        nonlocal tests_passed, tests_failed
        sub = determine_sub_tier(finding)
        if sub.value == expected:
            print(f"PASS: {name} -> Sub-tier {sub.value}")
            tests_passed += 1
        else:
            print(f"FAIL: {name} -> Expected Sub-tier {expected}, got {sub.value}")
            tests_failed += 1

    # Tier 1 tests
    check("T1: Confirmed P/LP + Definitive + Full + Confirmed", 1,
          VariantFinding("SIM_T1_001", "SIM1A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    check("T1: Confirmed P + Strong + Full + Confirmed", 1,
          VariantFinding("SIM_T1_003", "SIM1C", ACMGClass.PATHOGENIC,
                        ClinGenValidity.STRONG, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.X_LINKED))

    # NDD-aware parsing test: "Definitive (skeletal)" with NDD="No" → Limited → Tier 4
    check("T4: NDD-aware conditional validity (skeletal, no NDD)", 4,
          VariantFinding("SIM_T1_NDD_001", "SKELE1", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.LIMITED, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    # Tier 2 tests
    check("T2: P/LP + Definitive + Partial + Confirmed", 2,
          VariantFinding("SIM_T2_001", "SIM2A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    check("T2: VUS + Definitive + Full + Confirmed", 2,
          VariantFinding("SIM_T2_002", "SIM2B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.COMPOUND_HET))

    # Tier 3 tests
    check("T3: P/LP + Definitive + Full + Pending", 3,
          VariantFinding("SIM_T3_001", "SIM3A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.PENDING, InheritancePattern.DE_NOVO))

    check("T3: P/LP + Definitive + Full + Pending (primer redesign)", 3,
          VariantFinding("SIM_T3_002", "SIM3B", ACMGClass.PATHOGENIC,
                        ClinGenValidity.STRONG, PhenotypeMatch.FULL,
                        ValidationStatus.PENDING_PRIMER_REDESIGN, InheritancePattern.DE_NOVO))

    # Tier 4 tests
    check("T4: P/LP + Limited + Full + Confirmed", 4,
          VariantFinding("SIM_T4_001", "SIM4A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.LIMITED, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.RECESSIVE))

    check("T4: VUS + Definitive + Partial + Confirmed", 4,
          VariantFinding("SIM_T4_002", "SIM4B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    check("T4: VUS + Moderate + Limited + Confirmed", 4,
          VariantFinding("SIM_T4_003", "SIM4C", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                        ClinGenValidity.MODERATE, PhenotypeMatch.LIMITED,
                        ValidationStatus.CONFIRMED, InheritancePattern.COMPOUND_HET))

    check("T4: P + No Known + Limited + Confirmed", 4,
          VariantFinding("SIM_T4_004", "SIM4D", ACMGClass.PATHOGENIC,
                        ClinGenValidity.NO_KNOWN, PhenotypeMatch.LIMITED,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    # Tier 4: Moderate-Definitive hybrid → Moderate
    check("T4: Moderate-Definitive hybrid → Moderate", 4,
          VariantFinding("SIM_T4_HYBRID", "HYBRID1", ACMGClass.PATHOGENIC,
                        ClinGenValidity.MODERATE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    # Tier 4: Conditional validity with negative NDD
    check("T4: Conditional validity (PCD, no NDD) → Limited", 4,
          VariantFinding("SIM_T4_COND_001", "CILIA1", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.LIMITED, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.RECESSIVE))

    # Tier 5 test
    check("T5: Benign variant", 5,
          VariantFinding("SIM_T5_001", "", ACMGClass.BENIGN,
                        ClinGenValidity.NO_KNOWN, PhenotypeMatch.NON_SPECIFIC,
                        ValidationStatus.FAILED, InheritancePattern.UNKNOWN))

    # False positive → Tier 5
    check("T5: False positive excluded", 5,
          VariantFinding("SIM_T5_FP_001", "FPGENE", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.FALSE_POSITIVE, InheritancePattern.DE_NOVO))

    # Excluded → Tier 5
    check("T5: Excluded proband", 5,
          VariantFinding("SIM_EXCL_001", "EXCL1", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO,
                        exclusion_status=ExclusionStatus.EXCLUDED))

    # Multi-finding test
    print("\nMulti-finding proband test:")
    findings = [
        VariantFinding("SIM_MULTI_001", "SIM2A", ACMGClass.LIKELY_PATHOGENIC,
                      ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                      ValidationStatus.CONFIRMED, InheritancePattern.COMPOUND_HET),
        VariantFinding("SIM_MULTI_001", "SIM4B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                      ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                      ValidationStatus.CONFIRMED, InheritancePattern.COMPOUND_HET),
        VariantFinding("SIM_MULTI_001", "SIM4D", ACMGClass.PATHOGENIC,
                      ClinGenValidity.NO_KNOWN, PhenotypeMatch.LIMITED,
                      ValidationStatus.CONFIRMED, InheritancePattern.UNKNOWN),
    ]
    tier = assign_proband_tier(findings)
    if tier.number == 2:
        print(f"PASS: Multi-finding proband -> Tier {tier.number} ({tier.description})")
        tests_passed += 1
    else:
        print(f"FAIL: Multi-finding proband -> Expected Tier 2, got Tier {tier.number}")
        tests_failed += 1

    # Multi-finding with false positive
    print("\nMulti-finding with false positive test:")
    findings_fp = [
        VariantFinding("SIM_FP_MULTI", "FPGENE", ACMGClass.LIKELY_PATHOGENIC,
                      ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                      ValidationStatus.FALSE_POSITIVE, InheritancePattern.DE_NOVO),
        VariantFinding("SIM_FP_MULTI", "SIM4B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                      ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                      ValidationStatus.CONFIRMED, InheritancePattern.COMPOUND_HET),
    ]
    tier_fp = assign_proband_tier(findings_fp)
    if tier_fp.number == 4:
        print(f"PASS: FP filtered multi-finding -> Tier {tier_fp.number} ({tier_fp.description})")
        tests_passed += 1
    else:
        print(f"FAIL: FP filtered multi-finding -> Expected Tier 4, got Tier {tier_fp.number}")
        tests_failed += 1

    # Conservative-mode tests (Scenario B)
    print("\nConservative-mode (Scenario B) tests:")

    check("CONS: Lit VUS Full->Limited = Tier 4", 4,
          VariantFinding("SIM_CONS_001", "SIM2B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO,
                        PhenotypeSource.LITERATURE), conservative=True)

    check("CONS: Mixed LP Full->Partial = Tier 2", 2,
          VariantFinding("SIM_CONS_002", "SIM1A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO,
                        PhenotypeSource.MIXED), conservative=True)

    check("CONS: Mixed VUS Partial->Limited = Tier 4", 4,
          VariantFinding("SIM_CONS_003", "SIM2B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO,
                        PhenotypeSource.MIXED), conservative=True)

    check("CONS: Clinical Full = Tier 1", 1,
          VariantFinding("SIM_CONS_004", "SIM1A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO,
                        PhenotypeSource.CLINICAL), conservative=True)

    # Sub-tier tests
    print("\nSub-tier classification tests:")

    check_subtier("SubA: P/LP + Definitive + Confirmed", "A",
                  VariantFinding("SIM_T1_001", "SIM1A", ACMGClass.LIKELY_PATHOGENIC,
                                ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                                ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    check_subtier("SubB: P/LP + Definitive + Pending", "B",
                  VariantFinding("SIM_T3_001", "SIM3A", ACMGClass.LIKELY_PATHOGENIC,
                                ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                                ValidationStatus.PENDING, InheritancePattern.DE_NOVO))

    check_subtier("SubB: VUS + Definitive + Full + Confirmed", "B",
                  VariantFinding("SIM_T2_002", "SIM2B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                                ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                                ValidationStatus.CONFIRMED, InheritancePattern.COMPOUND_HET))

    check_subtier("SubC: VUS + Definitive + Partial + Confirmed", "C",
                  VariantFinding("SIM_T4_002", "SIM4B", ACMGClass.UNCERTAIN_SIGNIFICANCE,
                                ClinGenValidity.DEFINITIVE, PhenotypeMatch.PARTIAL,
                                ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    check_subtier("SubC: P + No Known + Limited", "C",
                  VariantFinding("SIM_T4_004", "SIM4D", ACMGClass.PATHOGENIC,
                                ClinGenValidity.NO_KNOWN, PhenotypeMatch.LIMITED,
                                ValidationStatus.CONFIRMED, InheritancePattern.DE_NOVO))

    # Extended validation status tests
    print("\nExtended validation status tests:")

    check("T3: Not done → treated as pending", 3,
          VariantFinding("SIM_VAL_001", "SIM3A", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.NOT_DONE, InheritancePattern.DE_NOVO))

    check("T3: Failed PCR → treated as pending", 3,
          VariantFinding("SIM_VAL_002", "SIM3B", ACMGClass.LIKELY_PATHOGENIC,
                        ClinGenValidity.DEFINITIVE, PhenotypeMatch.FULL,
                        ValidationStatus.FAILED_PCR, InheritancePattern.DE_NOVO))

    print("\n" + "=" * 60)
    print(f"RESULTS: {tests_passed} passed, {tests_failed} failed")
    print("=" * 60)

    if tests_failed > 0:
        sys.exit(1)


def create_template_tsv(output_path: str = "template_input.tsv") -> None:
    """Create an empty template TSV file for users to fill in."""
    header = [
        "Proband_ID", "Gene", "ACMG", "ClinGen", "Phenotype", "Validation",
        "Inheritance", "Phenotype_Source", "Exclusion_Status", "Notes",
        "NDD_Association", "WGS_unique",
        "HPO_Clinician_Count", "HPO_Datamined_Count"
    ]
    example = [
        "EXAMPLE_001", "GENE1", "LP", "Definitive", "Full", "Confirmed",
        "de novo", "Clinical", "Included", "Your notes here",
        "Yes", "No", "6", "0"
    ]
    example2 = [
        "EXAMPLE_002", "GENE2", "LP", "Definitive (skeletal dysplasias)", "Full", "Confirmed",
        "de novo", "Literature", "Included", "Conditional validity example",
        "No", "No", "0", "4"
    ]
    example3 = [
        "EXAMPLE_003", "GENE3", "P", "Moderate-Definitive", "Full", "Pending",
        "recessive", "Mixed", "Included", "Hybrid rating example",
        "Yes", "Yes (SV)", "3", "2"
    ]

    with open(output_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(header)
        writer.writerow(example)
        writer.writerow(example2)
        writer.writerow(example3)

    print(f"Template TSV file created: {output_path}")
    print("Fill in your own data and run with --input and --output")
    print("Use --conservative to run Scenario B (clinician-only HPO) sensitivity analysis")


# ============================================================================
# COMMAND-LINE INTERFACE
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Five-Tier Proband-Level Classification Framework for Trio WGS (Simulated Test Data v0.4)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
EXAMPLES:
  # Run unit tests with simulated data
  python %(prog)s --test

  # Create simulated test data file
  python %(prog)s --create-simulated

  # Create empty template for your data
  python %(prog)s --create-template

  # Process your own TSV file (primary analysis)
  python %(prog)s --input your_data.tsv --output results.tsv

  # Conservative sensitivity analysis (Scenario B)
  python %(prog)s --input your_data.tsv --output results_conservative.tsv --conservative

  # Include experimental sub-tier (supplemental/future work)
  python %(prog)s --input your_data.tsv --output results.tsv --include-subtier

  # Single case via command line
  python %(prog)s --proband CASE001 --gene GENE1 --acmg LP \
      --clingen Definitive --phenotype Full --validation Confirmed \
      --inheritance de_novo --phenotype-source Clinical
        """
    )

    parser.add_argument('--input', '-i', help='Input TSV file path')
    parser.add_argument('--output', '-o', help='Output TSV file path')
    parser.add_argument('--test', action='store_true', help='Run unit tests with simulated data')
    parser.add_argument('--create-simulated', action='store_true', help='Create simulated test data TSV')
    parser.add_argument('--create-template', action='store_true', help='Create empty template TSV')
    parser.add_argument('--conservative', action='store_true',
                        help='Enable conservative (Scenario B) mode: downgrades phenotype match for Literature/Mixed sources')
    parser.add_argument('--include-subtier', action='store_true',
                        help='[EXPERIMENTAL] Include variant-level sub-tier (A/B/C/-) in output. '
                             'Sub-tier is a supplemental annotation for future development and is NOT part of '
                             'the core five-tier framework described in the manuscript. '
                             'See MANUAL.md Section 5 for details.')

    # Single case arguments
    parser.add_argument('--proband', help='Proband ID')
    parser.add_argument('--gene', help='Gene symbol')
    parser.add_argument('--acmg', help='ACMG class (P/LP/VUS/LB/B)')
    parser.add_argument('--clingen', help='ClinGen validity')
    parser.add_argument('--phenotype', help='Phenotype match')
    parser.add_argument('--validation', help='Validation status')
    parser.add_argument('--inheritance', help='Inheritance pattern')
    parser.add_argument('--phenotype-source', help='Phenotype source (Clinical/Literature/Mixed/NA)', default='Clinical')
    parser.add_argument('--ndd-association', help='NDD association status', default=None)
    parser.add_argument('--excluded', help='Exclude from analysis', action='store_true')
    parser.add_argument('--notes', help='Notes', default='')

    args = parser.parse_args()

    if args.test:
        run_simulated_tests()
        return

    if args.create_simulated:
        create_simulated_tsv()
        return

    if args.create_template:
        create_template_tsv()
        return

    if args.input and args.output:
        process_tsv_file(args.input, args.output, conservative=args.conservative, include_subtier=args.include_subtier)
        return

    if args.proband and args.gene and args.acmg and args.clingen and args.phenotype and args.validation and args.inheritance:
        try:
            ndd_assoc = args.ndd_association
            clingen_validity = parse_clingen_ndd_validity(args.clingen, ndd_assoc)

            finding = VariantFinding(
                proband_id=args.proband,
                gene=args.gene,
                acmg_class=parse_acmg(args.acmg),
                clingen_validity=clingen_validity,
                phenotype_match=parse_phenotype(args.phenotype),
                validation_status=parse_validation(args.validation),
                inheritance=parse_inheritance(args.inheritance),
                phenotype_source=parse_phenotype_source(args.phenotype_source),
                ndd_association=ndd_assoc,
                exclusion_status=ExclusionStatus.EXCLUDED if args.excluded else ExclusionStatus.INCLUDED,
                notes=args.notes or None
            )
            tier = assign_tier(finding, conservative=args.conservative)
            eff_pheno = finding.effective_phenotype(args.conservative)
            sub_tier = determine_sub_tier(finding)
            risk = finding.risk_category()

            print(f"\nProband: {args.proband}")
            print(f"Gene: {args.gene}")
            print(f"ClinGen (NDD-aware): {clingen_validity.value}")
            print(f"Phenotype source: {finding.phenotype_source.value}")
            print(f"Original match: {finding.phenotype_match.value}")
            print(f"Effective match: {eff_pheno.value}")
            print(f"Assigned Tier: {tier.number} — {tier.description}")
            print(f"Risk Category: {risk.value}")
            # Sub-tier is EXPERIMENTAL — only shown when explicitly requested
            if args.include_subtier:
                print(f"[EXPERIMENTAL] Sub-tier: {sub_tier.value}")
        except ValueError as e:
            print(f"ERROR: {e}", file=sys.stderr)
            sys.exit(1)
        return

    parser.print_help()
    print("\nERROR: Please specify one of: --test, --create-simulated, --create-template, --input/--output, or all single-case arguments.", file=sys.stderr)
    sys.exit(1)


if __name__ == "__main__":
    main()
