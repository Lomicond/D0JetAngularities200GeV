#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"

REPLACEMENT="$(printf '%s' "$PROJECT_DIR" | sed 's/[\\&|]/\\&/g')"

PATTERN='/(gpfs/mnt/)?gpfs01/star/pwg/lomicond/Ondrej/Jets/D0JetAngularities/'

while IFS= read -r -d '' file; do
    if grep -Eq "$PATTERN" "$file"; then
        
        if [[ ! -e "${file}.bak" ]]; then
            cp -p -- "$file" "${file}.bak"
        fi

        sed -E -i "s|${PATTERN}|${REPLACEMENT}/|g" "$file"
        printf 'Changed: %s\n' "$file"
    fi
done < <(find "$PROJECT_DIR" -type d -name .git -prune \
         -o -type f -name '*.xml' ! -name '*.session.xml' -print0)

printf 'Done. The path: %s\n' "$PROJECT_DIR"
