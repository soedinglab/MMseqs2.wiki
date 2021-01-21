#!/bin/sh -e
USE_TECTONIC=""
if $(command -v "tectonic" >/dev/null 2>/dev/null); then
    USE_TECTONIC="--pdf-engine=tectonic"
fi

cat Home.md \
    | sed '1,/<!--- TOC END -->/d' \
    | cat .pandoc/meta.yaml - \
    | pandoc \
        --from=markdown \
        -o userguide.pdf \
        --template=.pandoc/eisvogel.tex \
        --toc \
        ${USE_TECTONIC}

chmod a+r userguide.pdf

