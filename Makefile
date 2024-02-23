target = -t latex --include-in-header inc/header.tex --include-before-body inc/pre-body.tex
#filters = -F pandoc-plot -F pandoc-crossref -F pandoc-citeproc
#draft_filters = -F pandoc-crossref -F pandoc-citeproc
filters = -F pandoc-crossref
draft_filters = -F pandoc-crossref
pandocflags = $(target) $(filters)

#references.yaml: refs/references.bib
	#pandoc-citeproc --bib2yaml $^ > $@

thesis: config.yaml references.yaml chapter*.md appendix*.md
	pandoc $(pandocflags) \
		-o thesis.pdf \
		--number-sections \
		config.yaml \
		chapter*.md \
		appendix*.md

%.pdf: %.md
	pandoc $(target) $(draft_filters) \
		--number-sections \
		-M fontsize:12pt \
		-M linestretch:1.33 \
		-M classoption:draft \
		-o $@ $<

all: thesis

.PHONY: all thesis final refs/references.bib
