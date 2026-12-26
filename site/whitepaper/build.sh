#!/bin/sh
# Rebuild the whitepaper from the repo's result files: figures, number macros, two LaTeX passes.
# PDFLATEX can point at a specific binary, e.g. MiKTeX's pdflatex.exe.
set -e
cd "$(dirname "$0")"
python ../make_figs.py
python make_numbers.py
${PDFLATEX:-pdflatex} -interaction=nonstopmode -halt-on-error main.tex > /dev/null
${PDFLATEX:-pdflatex} -interaction=nonstopmode -halt-on-error main.tex > /dev/null
cp main.pdf holdfast_whitepaper.pdf
python -c "import re,sys; t=open('main.log',encoding='latin-1').read(); u=re.findall(r'(Reference|Citation) .* undefined', t); sys.exit('undefined refs: %s' % u) if u else print('ok: no undefined references')"
echo "wrote holdfast_whitepaper.pdf"
