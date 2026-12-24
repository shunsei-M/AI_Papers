PATH := /Library/TeX/texbin:$(PATH)
export PATH

.PHONY: test validate paper-en paper-ja paper clean-aux

test:
	python3 -m unittest discover -s tests -v

validate:
	python3 references/_external/agent-native-paper/scripts/swh_artifact_cli.py validate \
		--repo-dir . --output /tmp/ai_paper_01_validate.json

paper-en:
	cd paper && pdflatex -interaction=nonstopmode AI_Paper_01-en.tex \
		&& bibtex AI_Paper_01-en \
		&& pdflatex -interaction=nonstopmode AI_Paper_01-en.tex \
		&& pdflatex -interaction=nonstopmode AI_Paper_01-en.tex

paper-ja:
	cd paper && lualatex -interaction=nonstopmode AI_Paper_01-ja.tex \
		&& bibtex AI_Paper_01-ja \
		&& lualatex -interaction=nonstopmode AI_Paper_01-ja.tex \
		&& lualatex -interaction=nonstopmode AI_Paper_01-ja.tex

paper: paper-en paper-ja

clean-aux:
	rm -f paper/*.aux paper/*.bbl paper/*.blg paper/*.log paper/*.out paper/*.toc paper/*.fls paper/*.fdb_latexmk
