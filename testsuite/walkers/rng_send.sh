#!/bin/bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# B15 and B14 operator dispatch. Usage in each PLAN section 9.
set -eo pipefail
umask 077
exec python3 -B "$(dirname "$0")/m4_dispatch.py" "$@"
