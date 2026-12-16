#!/bin/bash
# Run a command and keep its log small: drop pkdgrav3's per-sub-step lines (indented gravity
# statistics, rung tables, tree, ReSmooth, drift and domain lines; ~1.2 kB per sub-step) but keep SIDM lines, output and
# checkpoint messages, warnings and errors. Usage: logfilter.sh pkdgrav3 ARGS...
"$@" 2>&1 | grep --line-buffered -v -E '^ |^$|^Tree built|^ReSmooth|^Smooth|^Drift took|^Skipping Domain|^Doing Domain|^Domain Decomposition|^Reordering|^Calculating Gravity|^Gravity Calculated|^Total tiles|^Rung distribution|^free memory'
exit ${PIPESTATUS[0]}
