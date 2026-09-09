#!/usr/bin/env bash
# Local OpenSAFELY workflow validation, using the actual ehrQL and R images.
# All outputs are synthetic and are written to the usual local output folder.
set -euo pipefail
cd "$(dirname "$0")/.."
validation_dir="metadata/within_bsi_local_validation_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$validation_dir/native" "$validation_dir/supplied_tables"

# First validate the unmodified production pipeline and all dependencies.
opensafely run --force-run-dependencies --timestamps --concurrency 2 within_bsi_full_release \
  2>&1 | tee "$validation_dir/native_pipeline.log"
cp metadata/generate_dataset.log metadata/generate_full_factors_cases.log \
  metadata/within_bsi_full_*.log "$validation_dir/native/"

# Then use the existing deterministic dummy tables to exercise models with
# both outcomes. Keep the production project.yaml unchanged. Only these two
# local ehrQL invocations replace automatically generated dummy inputs.
python3 dev/prepare_within_bsi_dummy_tables.py
opensafely exec ehrql:v1 generate-dataset analysis/dataset_definition.py \
  --output output/dataset.csv.gz --dummy-tables metadata/within_bsi_dummy_tables \
  2>&1 | tee "$validation_dir/supplied_tables/generate_dataset.log"
opensafely exec ehrql:v1 generate-dataset analysis/dataset_definition_full_factors_cases.py \
  --output output/full_factors/cases.csv.gz --dummy-tables metadata/within_bsi_dummy_tables \
  2>&1 | tee "$validation_dir/supplied_tables/generate_full_factors_cases.log"

# Explicitly select all four actions so previous successful local results do
# not cause any model action to be skipped. The two extracts above are reused.
opensafely run --timestamps --concurrency 2 \
  within_bsi_full_all within_bsi_full_CA within_bsi_full_HA within_bsi_full_release \
  2>&1 | tee "$validation_dir/supplied_tables_pipeline.log"
cp metadata/within_bsi_full_*.log "$validation_dir/supplied_tables/"
