# LactoMap — Snakemake driver.
# Wraps common commands so contributors don't memorize flags.

SHELL        := /usr/bin/env bash
PROFILE      ?= profiles/default
CORES        ?= 8
TARGET       ?=

.PHONY: help env env-update lint dryrun dag rulegraph run run-target \
        report unlock clean clean-results clean-all touch-checkpoints

help:
	@awk 'BEGIN{FS=":.*##"; printf "Targets:\n"} \
	      /^[a-zA-Z0-9_-]+:.*##/ {printf "  %-18s %s\n", $$1, $$2}' $(MAKEFILE_LIST)

env:               ## Create the snakemake conda env (one-time)
	mamba env create -f workflow/envs/snakemake.yaml || \
	  conda env create -f workflow/envs/snakemake.yaml

env-update:        ## Update the snakemake conda env
	mamba env update -f workflow/envs/snakemake.yaml --prune

lint:              ## Static check of all rules
	snakemake --lint

dryrun:            ## Show what would run without executing
	snakemake --profile $(PROFILE) -n --reason --printshellcmds

dag:               ## Render full DAG (PDF)
	snakemake --dag | dot -Tpdf > results/figures/dag.pdf

rulegraph:         ## Render rule-level dependency graph
	snakemake --rulegraph | dot -Tpdf > results/figures/rulegraph.pdf

run:               ## Run the full pipeline (rule all)
	snakemake --profile $(PROFILE) --cores $(CORES)

run-target:        ## Run a specific target:  make run-target TARGET=results/tables/risk_scores.tsv
	@test -n "$(TARGET)" || (echo "Set TARGET=<path>"; exit 1)
	snakemake --profile $(PROFILE) --cores $(CORES) $(TARGET)

report:            ## Build snakemake HTML report
	snakemake --report reports/snakemake_report.html

unlock:            ## Release a stale lock from a killed run
	snakemake --unlock

clean:             ## Remove logs, benchmarks, checkpoint flags
	rm -rf logs/* results/figures/dag.pdf results/figures/rulegraph.pdf

clean-results:     ## Remove all computed results (KEEPS raw/processed data)
	rm -rf results/figures/* results/tables/* results/models/* reports/*.html

clean-all: clean clean-results  ## Wipe everything regeneratable
	rm -rf .snakemake
