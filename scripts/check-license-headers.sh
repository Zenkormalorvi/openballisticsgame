#!/bin/sh
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

# Fails if any source file lacks the MPL-2.0 Exhibit A notice.
status=0
files=$(git ls-files --cached --others --exclude-standard \
  '*.rs' '*.ts' '*.js' '*.mjs' '*.cjs' '*.sh' | grep -v -e '^packages/.*/pkg/' -e '^packages/.*/wasm/' || true)
for f in $files; do
  if ! head -n 6 "$f" | grep -q 'This Source Code Form is subject to the terms of the Mozilla Public'; then
    echo "missing MPL-2.0 header: $f"
    status=1
  fi
done
exit $status
