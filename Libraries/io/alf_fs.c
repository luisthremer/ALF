/*  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
    LICENSES/LicenseRef-ALF-additional-terms.txt. */

/* POSIX file-system calls and a digest that Fortran cannot express portably
   (restart preflight and publication, #373). Interfaces in fs_mod.F90. */
#define _POSIX_C_SOURCE 200809L
#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>

/* Entry names of a folder without "." and "..", each NUL terminated. Returns
   the bytes needed or -1; buf holds them all only if the result is <= cap. */
long alf_dir_list(const char *path, char *buf, long cap)
{
    DIR *dir = opendir(path);
    struct dirent *entry;
    long used = 0;

    if (!dir) return -1;
    for (;;) {
        long len;
        errno = 0;
        entry = readdir(dir);
        if (!entry) break;
        if (!strcmp(entry->d_name, ".") || !strcmp(entry->d_name, "..")) continue;
        len = (long)strlen(entry->d_name) + 1;
        if (used + len <= cap) memcpy(buf + used, entry->d_name, (size_t)len);
        used += len;
    }
    if (errno) used = -1;
    if (closedir(dir)) used = -1;
    return used;
}

/* fsync of a file or a folder: 0 on success, -1 otherwise. */
int alf_fsync(const char *path)
{
    int fd = open(path, O_RDONLY);
    int rc;

    if (fd < 0) return -1;
    rc = fsync(fd);
    if (close(fd)) rc = -1;
    return rc ? -1 : 0;
}

/* FNV-1a, 64 bit, continued from hash. Unsigned arithmetic wraps by definition. */
uint64_t alf_fnv1a64(uint64_t hash, const void *data, long n)
{
    const unsigned char *p = data;
    long i;

    for (i = 0; i < n; i++) {
        hash ^= p[i];
        hash *= UINT64_C(0x100000001b3);
    }
    return hash;
}
