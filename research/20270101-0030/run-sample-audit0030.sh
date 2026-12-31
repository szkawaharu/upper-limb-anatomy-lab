#!/bin/bash
set -euo pipefail
tag=${1%%:*};a=${1##*:};G=../grid0030
( python research/20270101-0030/contact-sample0030.py "$tag" > "$G/$tag-contact.log" 2>&1 && python research/20270101-0030/compare-sample0030.py "$tag" "$a" > "$G/$tag-pairdiff.log" 2>&1 ) &
for k in v60DeltMid v60DeltPost;do
( python research/20270101-0030/tight-sample0030.py "$k" "$tag" "$a" shoulder > "$G/$tag-$k-shoulder.log" 2>&1 && python research/20270101-0030/tight-sample0030.py "$k" "$tag" "$a" others > "$G/$tag-$k-others.log" 2>&1 ) &
done
wait
