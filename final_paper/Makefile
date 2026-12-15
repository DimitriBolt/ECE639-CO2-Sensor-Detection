# Run from final_paper, keeping the parent project's archived figure paths.
BUILD ?= .build
FLAGS = -xelatex -interaction=nonstopmode -file-line-error -halt-on-error
EN = ECE639_Final_Paper_EN
RU = ECE639_Final_Paper_RU

.PHONY: all en ru verify check
all: en ru

en:
	mkdir -p "$(BUILD)/en"
	latexmk $(FLAGS) -outdir="$(BUILD)/en" -jobname=$(EN) main.tex
	cp "$(BUILD)/en/$(EN).pdf" "$(EN).pdf"

ru:
	mkdir -p "$(BUILD)/ru"
	latexmk $(FLAGS) -outdir="$(BUILD)/ru" -jobname=$(RU) ru.tex
	cp "$(BUILD)/ru/$(RU).pdf" "$(RU).pdf"

verify:
	python3 verify.py

check: all verify
	python3 check_pdf.py "$(BUILD)"
