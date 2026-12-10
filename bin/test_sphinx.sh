#! /usr/bin/env bash

set -o errexit

echo "Testing SPHINX"
cd doc
make html
python - <<'PYTEST'
import pickle
from sphinx import addnodes

with open('_build/doctrees/modules/simplify/simplify.doctree', 'rb') as f:
    page = pickle.load(f)
signatures = [s for s in page.findall(addnodes.desc_signature)
              if s.get('fullname') == 'simplify']
assert len(signatures) == 1 and 'ratio=1.7' in signatures[0].astext()
PYTEST
make man
make latexpdf LATEXMKOPTS="-halt-on-error -xelatex -silent" || {
    echo "An error had occurred during the LaTeX build";
    tail -n 1000 _build/latex/*.log;
    sleep 1; # A guard against the CI running tail concurrently.
    exit 1;
}
