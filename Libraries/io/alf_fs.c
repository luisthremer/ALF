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
#include <sys/stat.h>
#include <sys/types.h>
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

/* Append n bytes and bring them to the disk: 0 on success, -1 otherwise. old is
   the length before, -1 if the file is new, -2 if it could not be opened (then
   nothing changed). A file system without fsync is no failure, a full one is. */
int alf_append(const char *path, const char *data, int64_t n, int64_t *old)
{
    struct stat info;
    int existed = stat(path, &info) == 0;
    int fd = open(path, O_WRONLY | O_CREAT | O_APPEND, 0666);
    int rc = 0;

    *old = -2;
    if (fd < 0) return -1;
    if (existed && fstat(fd, &info)) {
        close(fd);
        return -1;
    }
    *old = existed ? (int64_t)info.st_size : -1;
    while (n > 0) {
        /* some systems refuse more than 2^31-1 bytes in one call */
        ssize_t done = write(fd, data, n > 1073741824 ? (size_t)1073741824 : (size_t)n);
        if (done < 0 && errno == EINTR) continue;
        if (done <= 0) {
            rc = -1;
            break;
        }
        data += done;
        n -= done;
    }
    if (!rc && fsync(fd) && errno != EINVAL && errno != ENOSYS && errno != ENOTSUP) rc = -1;
    if (close(fd)) rc = -1;
    return rc;
}

/* Cut a file to n bytes: 0 on success, -1 otherwise. */
int alf_truncate(const char *path, int64_t n)
{
    return truncate(path, (off_t)n);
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
