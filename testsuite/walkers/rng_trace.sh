#!/bin/bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# Keep the application's two streams out of the profiler's own diagnostics.
"$@" >stdout 2>stderr
rc=$?
printf '%s\n' "$rc" >exit
exit "$rc"
