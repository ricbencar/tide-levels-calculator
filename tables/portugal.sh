#!/usr/bin/env bash
set -e

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
if [[ ! -x ./table ]]; then
    chmod u+x ./table
fi

exec ./table --startyear 2027 --endyear 2030 --database portugal.tcd \
    --infer --include-offsets --output tables_portugal_2027-30.pdf
