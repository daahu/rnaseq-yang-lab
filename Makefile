# Bulk RNA-seq pipeline - shortcuts
#   make setup                      Python (uv) + R (renv) environments
#   make image                      build the Docker image with the command-line tools
#   make run CONFIG=config/x.yaml   run the pipeline
#   make test                       synthetic v5.5 test (entry: counts, no Docker needed)

CONFIG   ?= config/config.yaml
CORES    ?= 4
IMAGE    ?= rnaseq-tools:latest
PLATFORM ?=
SMK       = uv run snakemake -s workflow/Snakefile --cores $(CORES)

.PHONY: help setup setup-python setup-r image run dryrun report test test-data clean-test dag

help:
	@grep -E '^#   make' Makefile | sed 's/^#   //'

setup: setup-python setup-r

setup-python:
	uv sync

setup-r:
	cd analysis && Rscript setup_renv.R

image:
	docker build $(if $(PLATFORM),--platform $(PLATFORM),) -t $(IMAGE) -f docker/Dockerfile .

run:
	$(SMK) --configfile $(CONFIG)

dryrun:
	$(SMK) --configfile $(CONFIG) -n

# re-render only the report (e.g. after editing analysis/report.qmd)
report:
	$(SMK) --configfile $(CONFIG) --forcerun report

dag:
	$(SMK) --configfile $(CONFIG) --dag | dot -Tpdf > dag.pdf

test-data:
	uv run python test/make_test_data.py

test:
	$(SMK) --configfile test/config_test.yaml
	@echo "Test report: $$(ls results_test/report/*.html)"

clean-test:
	rm -rf results_test
