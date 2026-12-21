//  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
#include <signal.h>
#include <sys/resource.h>

/* Fortran runtimes may install their own SIGXFSZ handler during startup.
   Set the limit in the test process immediately before staging a new file.
   The system call then fails without terminating the process. */
int limit_text_file(int bytes)
{
    struct rlimit limit = {bytes, bytes};
    if (signal(SIGXFSZ, SIG_IGN) == SIG_ERR) return -1;
    return setrlimit(RLIMIT_FSIZE, &limit);
}
