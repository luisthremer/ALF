/*  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
    LICENSES/LicenseRef-ALF-additional-terms.txt. */

/* Test code of restart_append.py (#266), not part of ALF.out: linked with -Wl,--wrap into a second ALF.
   ALF_H5FAIL = <call>:<end of the dataset or file name>[:n][,...]: from the n-th matching call (only that one;
   n = 1 if left out) the call reports a failure. call is H5Dset_extent, H5Dwrite, H5Dclose, H5Fclose or
   H5Fclose_after_write: the first H5Fclose after that dataset was written, the close of the writer that appended it.
   H5Fopen_after_write: the first H5Fopen after that dataset was written, the open for the next observable.
   ALF_H5FAILFILE, if set, restricts the faults to files whose name contains it.
   hid_t is a 64 bit integer since HDF5 1.10. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

ssize_t H5Iget_name(int64_t id, char *name, size_t size);
ssize_t H5Fget_name(int64_t id, char *name, size_t size);
int __real_H5Dset_extent(int64_t set, const void *dims);
int __real_H5Dwrite(int64_t set, int64_t type, int64_t mem, int64_t file, int64_t plist, const void *data);
int __real_H5Dclose(int64_t set);
int __real_H5Fclose(int64_t file);
int64_t __real_H5Fopen(const char *name, unsigned flags, int64_t plist);

static int hit(const char *call, ssize_t (*name_of)(int64_t, char *, size_t), int64_t id)
{
    static int seen[8];
    const char *want = getenv("ALF_H5FAIL"), *file = getenv("ALF_H5FAILFILE");
    size_t k = strlen(call), m, n;
    char name[4096], path[4096];
    int entry, fail = 0;

    if (!want || name_of(id, name, sizeof name) <= 0) return 0;
    if (file && (H5Fget_name(id, path, sizeof path) <= 0 || !strstr(path, file))) return 0;
    n = strlen(name);
    for (entry = 0; entry < 8 && *want; entry++) {
        const char *end = want + strcspn(want, ","), *next = *end ? end + 1 : end;
        if (!strncmp(want, call, k) && want[k] == ':') {
            const char *suffix = want + k + 1, *colon = memchr(suffix, ':', (size_t)(end - suffix));
            m = (size_t)((colon ? colon : end) - suffix);
            if (n >= m && !strncmp(name + n - m, suffix, m) && ++seen[entry] == (colon ? atoi(colon + 1) : 1)) fail = 1;
        }
        want = next;
    }
    if (fail) fprintf(stderr, "ALF_H5FAIL fired: %s %s\n", call, name);
    return fail;
}

int __wrap_H5Dset_extent(int64_t set, const void *dims)
{
    if (hit("H5Dset_extent", H5Iget_name, set)) return -1;
    return __real_H5Dset_extent(set, dims);
}

static int armed, unopened;

int __wrap_H5Dwrite(int64_t set, int64_t type, int64_t mem, int64_t file, int64_t plist, const void *data)
{
    if (hit("H5Fclose_after_write", H5Iget_name, set)) armed = 1;
    if (hit("H5Fopen_after_write", H5Iget_name, set)) unopened = 1;
    if (hit("H5Dwrite", H5Iget_name, set)) return -1;
    return __real_H5Dwrite(set, type, mem, file, plist, data);
}

/* The handle is closed, only the report is a failure. */
int __wrap_H5Dclose(int64_t set)
{
    int fail = hit("H5Dclose", H5Iget_name, set), rc = __real_H5Dclose(set);
    return fail ? -1 : rc;
}

int __wrap_H5Fclose(int64_t file)
{
    int fail = hit("H5Fclose", H5Fget_name, file) || armed, rc = __real_H5Fclose(file);
    armed = 0;
    return fail ? -1 : rc;
}

int64_t __wrap_H5Fopen(const char *name, unsigned flags, int64_t plist)
{
    if (unopened) {
        unopened = 0;
        fprintf(stderr, "ALF_H5FAIL fired: H5Fopen %s\n", name);
        return -1;
    }
    return __real_H5Fopen(name, flags, plist);
}
