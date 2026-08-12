#!/bin/sh
# Regenerate qCLS_User_Manual.pdf from qCLS_User_Manual.md.
#
# Routed through HTML rather than LaTeX: pandoc 3.x emits
# \includegraphics[alt={...}], which the LaTeX here does not support, and its
# \pandocbounded wrapper then fails with "Dimension too large". Chrome renders
# the same markdown with the figures intact.
#
# Requires pandoc and Google Chrome.
set -e
cd "$(dirname "$0")"
pandoc qCLS_User_Manual.md -s --embed-resources --css=manual_style.css -o /tmp/qcls_manual.html
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" \
  --headless --disable-gpu --no-sandbox --no-pdf-header-footer \
  --print-to-pdf="qCLS_User_Manual.pdf" "file:///tmp/qcls_manual.html"
echo "wrote qCLS_User_Manual.pdf"
