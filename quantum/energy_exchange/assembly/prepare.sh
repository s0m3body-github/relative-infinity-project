#!/usr/bin/env bash
# Exact input subset of arXiv:1409.3100, figure 3. No colour decoding here.
set -euo pipefail
pdf=$1
printf '%s  %s\n' 0b46f9caead6bfc6d3ab1140ffbff00a24be6e429f8426fb9e396246c118d5ce "$pdf" | sha256sum --quiet -c -
for id in 1006 1007 1010 1011 1012 1020 1021; do
    qpdf --show-object=$id --raw-stream-data "$pdf" | base64 -w0
    printf '\n'
done
qpdf --show-object=267 --filtered-stream-data "$pdf" | sed -n '2073,2096p;2287,2310p;2501,2524p;2715,2738p' | base64 -w0
printf '\n'
