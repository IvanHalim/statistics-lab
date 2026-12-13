PYTHON ?= python3
.PHONY: test results smoke studies notebooks batch examples check-sources package
test:
	Rscript --vanilla tests/run_tests.R
	Rscript --vanilla scripts/test_studies.R
results:
	Rscript --vanilla scripts/regenerate_results.R
smoke:
	Rscript --vanilla scripts/run_experiments.R smoke
studies:
	Rscript --vanilla scripts/run_experiments.R reference
notebooks:
	$(PYTHON) scripts/execute_notebooks.py
batch:
	$(PYTHON) scripts/execute_notebooks.py --batch
examples:
	$(PYTHON) scripts/execute_examples.py
check-sources:
	$(PYTHON) scripts/build_notebooks.py --check
package:
	R CMD build .
