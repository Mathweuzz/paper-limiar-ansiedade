# Reprodução completa: make all
PY ?= python3
R  ?= 500

.PHONY: all simulacao exemplo figuras paper clean

all: simulacao exemplo figuras paper

simulacao:            ## Monte Carlo (48 cenários x R réplicas; ~1-2 h em 12 núcleos)
	$(PY) src/simulacao.py $(R)

exemplo:              ## Exemplo ilustrativo e Figuras 1 a 3
	$(PY) src/exemplo.py

figuras:              ## Figura 4 e Tabela 1 a partir dos resultados salvos
	$(PY) src/figuras_simulacao.py

paper:                ## Compila o PDF (duas passagens)
	cd paper && pdflatex -interaction=nonstopmode paper.tex && pdflatex -interaction=nonstopmode paper.tex

clean:
	cd paper && rm -f *.aux *.log *.out *.toc
