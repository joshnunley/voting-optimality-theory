PYTHON ?= python3
.PHONY: check paper
check:
	$(PYTHON) -B checks/priorities.py
	$(PYTHON) -B checks/accuracy.py
	$(PYTHON) -B checks/verify_structure.py
	$(PYTHON) -B checks/verify_optimality.py

paper: results/priority-ballots.csv paper/main.tex paper/interactions.tex paper/figure.py
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/figure.py
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=tmp/pdfs paper/main.tex
	cp tmp/pdfs/main.pdf output/pdf/priority-ballots.pdf
