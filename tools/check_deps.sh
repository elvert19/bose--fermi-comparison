#!/bin/sh
cd "$(dirname "$0")/.." || exit 1
fail=0
bad() { echo "VIOLATION: $1"; fail=1; }

REPORT_HDRS='report\.h|ascii_plot\.h'
APP_HDRS='options\.h|menu\.h'

for f in include/*.h src/core/*.c src/physics/*.c; do
  case $f in include/report.h|include/ascii_plot.h) continue;; esac
  grep -nE '#include <stdio\.h>|printf|fopen|puts\(' "$f" | grep -v 'snprintf' >/dev/null && bad "$f does I/O"
  grep -nE "#include \"($REPORT_HDRS|$APP_HDRS)\"" "$f" >/dev/null && bad "$f includes an upper layer"
done
for f in src/report/*.c include/report.h include/ascii_plot.h; do
  grep -nE "#include \"($APP_HDRS)\"" "$f" >/dev/null && bad "$f includes the app layer"
done
for f in tests/*.c; do
  grep -nE "#include \"($REPORT_HDRS|$APP_HDRS)\"" "$f" >/dev/null && bad "$f includes an upper layer"
done
for f in include/*.h; do
  for g in $(grep -oE '#include "[a-z_]+\.h"' "$f" | sed 's/#include "//;s/"//'); do
    grep -q "#include \"$(basename "$f")\"" "include/$g" 2>/dev/null && bad "cycle $f <-> $g"
  done
done
[ $fail = 0 ] && echo "layering OK"
exit $fail
