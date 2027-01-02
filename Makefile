CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp
PY       ?= python3
JL       ?= julia --project=julia -t auto

.PHONY: all test check figures tables reference julia julia-test clean
all: bin/dgsa

bin/dgsa: src/dgsa.cpp
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $<

test: bin/dgsa        ## exact relations, locators, stored data and the solver (about a minute)
	$(PY) -m pytest -q tests

check: bin/dgsa       ## rerun six short cases and compare the fields byte for byte (about two minutes)
	rm -rf data/rerun_check
	$(PY) scripts/run_cases.py --name sod_teno_200 --name rotated_8_teno_hllc_100 --name wedge_cart_muscl_hlle_100 --name wedge_rays_teno_hllc_100 --name cyl_muscl_hlle_24 --name cyl_teno_hllc_24 --check --out data/rerun_check

figures tables:       ## figures and the printed tables in data/tables/
	@mkdir -p data/tables
	$(PY) python/verification.py > data/tables/verification.txt
	$(PY) python/locators.py > data/tables/locators.txt
	$(PY) python/rotated.py > data/tables/rotated.txt
	$(PY) python/wedge.py > data/tables/wedge.txt
	$(PY) python/cylinder.py > data/tables/cylinder.txt
	$(PY) python/alignment.py > data/tables/alignment.txt

reference:            ## recompute the shock-fitted reference flows (two minutes)
	$(PY) python/reference.py

julia:                ## the same tables and figures in Julia, in julia/tables/ and julia/figures/
	$(JL) -e 'using Pkg; Pkg.instantiate()'
	$(JL) julia/scripts/analysis.jl

julia-test: bin/dgsa  ## checks of the Julia version, and of its tables against Python's
	$(JL) -e 'using Pkg; Pkg.instantiate()'
	$(JL) julia/test/runtests.jl

clean:
	rm -rf bin data/rerun_check python/__pycache__ tests/__pycache__ .pytest_cache
