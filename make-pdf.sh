#!/bin/bash -ex
sed '1,/<!--- TOC END -->/d' Home.md > Home-body.md
echo -e "---\ntitle: MMseqs2 User Guide\nauthor:\n- Martin Steinegger\n- Milot Mirdita\n- Lars von den Driesch\n- Clovis Galiez\n- Johannes Söding\n..." > userguide-header.yaml
cat userguide-header.yaml Home-body.md > userguide.md
pandoc -D latex > pdflatex.template
gsed -i 's/\[utf8\]/\[utf8x\]/g' pdflatex.template
awk '/\$documentclass\$/{print; print "\\newcommand{\\0}{\\textbackslash{}0}\n\\newcommand{\\tab}{\\textbackslash{}tab}";next}1' pdflatex.template > pdflatex.template_tmp
mv -f pdflatex.template_tmp pdflatex.template
pandoc userguide.md -o userguide.pdf --template=pdflatex.template --toc
chmod a+r userguide.pdf
