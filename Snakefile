# LactoMap — top-level Snakefile.
# Stages A→F per CLAUDE.md. Each stage lives in workflow/rules/.

from snakemake.utils import min_version, validate
import os

min_version("8.0")

configfile: "config/params.yaml"
validate(config, "workflow/schemas/config.schema.yaml")

# Cohort manifest (TCGA + GEO accessions). Validate columns.
import pandas as pd
samples = (
    pd.read_csv("config/samples.tsv", sep="\t", dtype=str)
      .set_index("sample_id", drop=False)
)
validate(samples.to_dict('records'), "workflow/schemas/samples.schema.yaml")

GEO_COHORTS = config["project"].get("validation_cohorts", []) or []

# Shared wildcard constraints — keeps DAG unambiguous.
wildcard_constraints:
    cohort   = r"[A-Za-z0-9_\-]+",
    geo_acc  = r"GSE[0-9]+",
    stage    = r"stage_[a-f]",

include: "workflow/rules/common.smk"
include: "workflow/rules/stage_a_acquisition.smk"
include: "workflow/rules/stage_b_preprocessing.smk"
include: "workflow/rules/stage_c_discovery.smk"
include: "workflow/rules/stage_d_modeling.smk"
include: "workflow/rules/stage_e_validation.smk"
include: "workflow/rules/stage_f_reporting.smk"
include: "workflow/rules/stage_scrna.smk"  # layered on top of A-F, not lettered -- see its header

# Default target: full pipeline through Stage F report.
# Targets resolve through the registry (A()), so they follow the active
# project/dataset/cohort automatically.
rule all:
    input:
        A("final_report"),
        A("risk_scores"),

        # Stage D.8 — optimism-corrected internal validation
        A("optimism_cv_metrics"),
        A("optimism_cv_evaluations"),
        A("optimism_cv_plot"),

        A("figure_overview"),
