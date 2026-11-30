.PHONY: setup demo test benchmark clean

setup:
	Rscript scripts/00_install_deps.R

demo:
	Rscript scripts/01_demo_pure_r.R

test:
	Rscript tests/test_gibbs_equivalence.R

benchmark:
	Rscript scripts/02_benchmark_rcpp_speedup.R
	Rscript scripts/03_ld_mismatch_grid.R

clean:
	rm -f src/*.o src/*.so results/*.png results/*.pdf results/*.csv
