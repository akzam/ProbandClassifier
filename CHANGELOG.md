# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.4.0] – 2026-05-22

### Added
- NDD-aware ClinGen validity parsing (`parse_clingen_ndd_validity()`)
  - Handles conditional ratings (e.g., "Definitive (skeletal dysplasias)")
  - Handles hybrid ratings (e.g., "Moderate-Definitive" → Moderate)
  - Handles explicit NDD limitations (e.g., "Definitive (ataxia); Limited (NDD)")
- Extended validation statuses: `Pending_primer_redesign`, `Failed_pcr`, `False_positive`, `Not_done`
- Asymmetric validation strategy (de novo vs. inherited)
- Sub-tier classification (A/B/C/-) — **EXPERIMENTAL / FUTURE DEVELOPMENT**
- Risk category tracking (NONE/LOW/MODERATE/HIGH/N/A)
- Exclusion status handling (Included/Excluded)
- WGS-unique status field
- Output columns: `Sub_Tier`, `Conservative_Tier`, `Risk_Category`, `WGS_unique`, `Exclusion_Status`, `Validation_Status`
- `--include-subtier` flag for optional sub-tier output
- `--conservative` flag for Scenario B sensitivity analysis
- Simulated test data expanded to 27 rows (29 unit tests)

### Changed
- Renamed main script from `five_tier_framework_simulated_v0.4.py` to `probandclassifier.py`
- License changed from MIT to **CC BY-NC 4.0** (non-commercial use only)
- Phenotype source inference updated for v4 HPO coverage (all probands now have clinician HPO)
- Conservative mode gap narrowed due to comprehensive clinician HPO coverage
- ClinGen parsing now NDD-context aware rather than overall validity

### Fixed
- NDD-aware parsing prevents overcalling in genes with non-NDD definitive validity
- False positive variants now excluded from tier consideration before best-tier rule
- Excluded probands correctly forced to Tier 5

## [0.3.0] – 2026-05-21

### Added
- Phenotype source tracking (Clinical / Literature / Mixed / NA)
- Conservative sensitivity analysis mode (`--conservative`)
- Auto-inference of phenotype source from HPO counts
- Output columns: `Phenotype_Match`, `Phenotype_Source`, `Effective_Phenotype`, `Conservative_Mode`
- 4 conservative-mode unit tests
- Template TSV with phenotype source examples

## [0.2.0] – 2025-05-19

### Added
- Initial public prototype
- Rule-based tier assignment for 5-tier framework
- Simulated test data covering all tier scenarios
- TSV input/output support
- 11 unit tests
- Command-line interface

## [0.1.0] – 2025-05-15

### Added
- Internal prototype for manuscript cohort analysis
- Basic tier logic (Tiers 1–5)
- ACMG/AMP and ClinGen integration
- Phenotype match and validation status handling
