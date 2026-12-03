.PHONY: test results notebooks batch check-sources package
test:
	Rscript --vanilla tests/run_tests.R
results:
	Rscript --vanilla scripts/regenerate_results.R
notebooks:
	python scripts/execute_notebooks.py
batch:
	python scripts/execute_notebooks.py --batch
check-sources:
	python scripts/build_notebooks.py --check
package:
	R CMD build .
