PYTHON ?= python3
LATEX = latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=tmp/pdfs
.PHONY: check paper main companion hidden rankings memory learning tensor links shared completion perception agendas majority menus slates feasible rounded scoring unanimity records representatives additive calibration grades ties plurality runoffs
check:
	$(PYTHON) -B checks/foundations.py
	$(PYTHON) -B checks/additive.py
	$(PYTHON) -B checks/additive_runoff.py
	$(PYTHON) -B checks/finite_ranks.py
	$(PYTHON) -B checks/grade_moments.py
	$(PYTHON) -B checks/grade_certificates.py
	$(PYTHON) -B checks/tie_summary.py
	$(PYTHON) -B checks/plurality.py
	$(PYTHON) -B checks/runoff_counts.py
	$(PYTHON) -B checks/identity.py
	$(PYTHON) -B checks/hidden_interactions.py
	$(PYTHON) -B checks/ordinal_information.py
	$(PYTHON) -B checks/memory.py
	$(PYTHON) -B checks/learning.py
	$(PYTHON) -B checks/tensor.py
	$(PYTHON) -B checks/links.py
	$(PYTHON) -B checks/shared.py
	$(PYTHON) -B checks/hidden_types.py
	$(PYTHON) -B checks/approval_certificate.py
	$(PYTHON) -B checks/two_approvals.py
	$(PYTHON) -B checks/slates.py
	$(PYTHON) -B checks/feasible.py
	$(PYTHON) -B checks/scoring.py
	$(PYTHON) -B checks/tally_records.py
	$(PYTHON) -B checks/unanimity.py
	$(PYTHON) -B checks/flags.py
	$(PYTHON) -B checks/flag_moments.py
	$(PYTHON) -B checks/reopening.py
	$(PYTHON) -B checks/robust_rankings.py
	$(PYTHON) -B checks/priorities.py
	$(PYTHON) -B checks/accuracy.py
	$(PYTHON) -B checks/verify_structure.py
	$(PYTHON) -B checks/verify_optimality.py

paper: main companion hidden rankings memory learning tensor links shared completion perception agendas majority menus slates feasible rounded scoring unanimity records representatives additive calibration grades ties plurality runoffs

main: paper/main.tex paper/information.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/main.tex
	cp tmp/pdfs/main.pdf output/pdf/voting-optimality.pdf

companion: results/priority-ballots.csv paper/priority.tex paper/style.tex paper/interactions.tex paper/figure.py
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/figure.py
	$(LATEX) -jobname=priorities paper/priority.tex
	cp tmp/pdfs/priorities.pdf output/pdf/priority-ballots.pdf

hidden: paper/hidden.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/hidden.tex
	cp tmp/pdfs/hidden.pdf output/pdf/hidden-interactions.pdf

rankings: paper/rankings.tex paper/rank_curves.py paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/rank_curves.py
	$(LATEX) paper/rankings.tex
	cp tmp/pdfs/rankings.pdf output/pdf/robust-rankings.pdf

memory: paper/memory.tex paper/reopening.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/memory.tex
	cp tmp/pdfs/memory.pdf output/pdf/memory.pdf

learning: paper/learning.tex paper/stable.tex paper/experiments.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/learning.tex
	cp tmp/pdfs/learning.pdf output/pdf/learning.pdf

tensor: results/package-limits.csv paper/package_figure.py paper/tensor.tex paper/classes.tex paper/packages.tex paper/package_limit.tex paper/trait_order.tex paper/tensor_checks.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/package_figure.py
	$(LATEX) paper/tensor.tex
	cp tmp/pdfs/tensor.pdf output/pdf/tensor.pdf

links: paper/links.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/links.tex
	cp tmp/pdfs/links.pdf output/pdf/links.pdf

shared: paper/shared.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/shared.tex
	cp tmp/pdfs/shared.pdf output/pdf/shared.pdf

completion: paper/completion.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/completion.tex
	cp tmp/pdfs/completion.pdf output/pdf/completion.pdf

perception: paper/perception.tex paper/boundary.tex paper/singular.tex paper/strata.tex paper/flag_expansion.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/perception.tex
	cp tmp/pdfs/perception.pdf output/pdf/perception.pdf

agendas: paper/agendas.tex paper/three_blocks.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/agendas.tex
	cp tmp/pdfs/agendas.pdf output/pdf/agendas.pdf

majority: paper/majority.tex paper/shared_approval.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/majority.tex
	cp tmp/pdfs/majority.pdf output/pdf/majority.pdf

menus: paper/menus.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/menus.tex
	cp tmp/pdfs/menus.pdf output/pdf/menus.pdf

slates: paper/slates.tex paper/style.tex results/slates.csv paper/large_figure.py
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/large_figure.py
	$(LATEX) paper/slates.tex
	cp tmp/pdfs/slates.pdf output/pdf/slates.pdf

feasible: paper/feasible.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/feasible.tex
	cp tmp/pdfs/feasible.pdf output/pdf/feasible.pdf

rounded: paper/rounded.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/rounded.tex
	cp tmp/pdfs/rounded.pdf output/pdf/rounded.pdf

scoring: paper/scoring.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/scoring.tex
	cp tmp/pdfs/scoring.pdf output/pdf/scoring.pdf

unanimity: paper/unanimity.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/unanimity.tex
	cp tmp/pdfs/unanimity.pdf output/pdf/unanimity.pdf

records: paper/records.tex paper/style.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/records.tex
	cp tmp/pdfs/records.pdf output/pdf/records.pdf

representatives: paper/representatives.tex paper/style.tex results/representatives.csv paper/representative_figure.py
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/representative_figure.py
	$(LATEX) paper/representatives.tex
	cp tmp/pdfs/representatives.pdf output/pdf/representatives.pdf

additive: paper/additive.tex
	mkdir -p tmp/pdfs output/pdf
	$(LATEX) paper/additive.tex
	cp tmp/pdfs/additive.pdf output/pdf/additive.pdf

.PHONY: additive-arxiv
additive-arxiv: additive examples/four_ranks.py paper/package_additive.py notes/additive-checks.txt checks/additive.py checks/additive_counts.cpp results/additive.csv
	$(PYTHON) -B checks/additive.py
	$(PYTHON) -B paper/package_additive.py

calibration: paper/calibration.tex paper/finite_ranks.tex paper/style.tex paper/calibration_figure.py results/calibration.csv results/rank-data.csv
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/calibration_figure.py
	$(LATEX) paper/calibration.tex
	cp tmp/pdfs/calibration.pdf output/pdf/calibration.pdf

grades: paper/grades.tex paper/style.tex paper/grade_figure.py paper/calibration_figure.py results/grades-groups.csv results/grades-summary.csv results/grades-joint.csv
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/grade_figure.py
	$(LATEX) paper/grades.tex
	cp tmp/pdfs/grades.pdf output/pdf/grades.pdf

ties: paper/ties.tex paper/style.tex paper/tie_figure.py paper/calibration_figure.py results/ties-gaps.csv results/ties-example.csv results/ties-summary.csv
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/tie_figure.py
	$(LATEX) paper/ties.tex
	cp tmp/pdfs/ties.pdf output/pdf/ties.pdf

plurality: paper/plurality.tex paper/style.tex paper/plurality_figure.py paper/calibration_figure.py checks/plurality.py
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/plurality_figure.py
	$(LATEX) paper/plurality.tex
	cp tmp/pdfs/plurality.pdf output/pdf/plurality.pdf

runoffs: paper/runoffs.tex paper/style.tex paper/runoff_figure.py paper/calibration_figure.py results/runoffs-pairs.csv
	mkdir -p tmp/pdfs output/pdf
	$(PYTHON) -B paper/runoff_figure.py
	$(LATEX) paper/runoffs.tex
	cp tmp/pdfs/runoffs.pdf output/pdf/runoffs.pdf
