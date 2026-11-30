# Atlas inventory — screening audit trail

Mechanical application of `atlas/screening_strategy.md`. `screen.py` queries SRA via NCBI
eutils (allowed host), pulls per-run metadata, and applies the pre-specified rules.

## Outputs (per species × tissue)
- `<species>_<tissue>_runs.tsv` — every run returned, with `_pass` + `_reasons` (full audit).
- `<species>_<tissue>_studies.tsv` — BioProject rollup with `include` (YES if ≥3 qualifying bulk
  runs) + reason + study title.

## Run
```
python3 atlas/inventory/screen.py --species zebrafish --taxid 7955 \
    --tissue cardiac --terms 'heart OR cardiac OR myocardium OR ventricle OR cardiomyocyte' \
    --sciname 'Danio rerio' --retmax 600
```

## v1 scope (done)
- Bulk full-length RNA-seq only (strategy=RNA-Seq, source=TRANSCRIPTOMIC, biomol_rna).
- scRNA/3′-tag/spatial EXCLUDED via keyword screen of run fields + BioProject title/description.
- PE avgLength ≥150, SE ≥75; Illumina/BGISEQ platforms; exact ScientificName guard.
- Study included only with ≥3 qualifying runs.

## v2 (next, per strategy doc)
- **WT/control-arm separation**: many included studies are perturbation/disease models; only the
  WT/control samples are usable. Needs BioSample attribute parsing (genotype/treatment).
- **Developmental-stage binning**: pull BioSample `dev_stage`/`age` → species bins (strategy §5).
- **Tissue-identity QC** (marker genes) happens post-quantification, not at screening.
- esearch pagination beyond `--retmax` for exhaustive coverage.
- ≥3 **independent** studies per (species × tissue × stage) cell before a claim is non-provisional.

## Status
| species | tissue | screened | studies passing | notes |
|---|---|---|---|---|
| zebrafish | cardiac | ✓ | 21 | v1 (study-level); WT-arm + stage binning pending |
