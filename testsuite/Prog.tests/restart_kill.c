/*  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
    LICENSES/LicenseRef-ALF-additional-terms.txt. */

/* Test library of restart_sets.py (#373): SIGKILL ALF.out at one chosen file operation of a publication.
   Preloaded (LD_PRELOAD, DYLD_INSERT_LIBRARIES); ALF.out has no code for it.
   ALF_KILL = <event>:<end of the path>:<n>, the n-th matching call of one process:
     sync         before fsync of a path ending so
     rename       before rename of a source ending so
     renamed      after that rename
     remove       before remove of a path ending so
   Linux only: ALF_FULL = <end of the path>, every write to such a path fails as on a full disk;
   ALF_TRACE = <file>, one line per fsync, rename and remove. */
#define _GNU_SOURCE
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#ifndef __APPLE__
#include <dlfcn.h>
#include <errno.h>
#endif

static int seen;

static void event(const char *kind, const char *path)
{
    const char *want = getenv("ALF_KILL"), *colon;
    size_t k = strlen(kind), m, n;

    if (getenv("ALF_TRACE")) {
        FILE *log = fopen(getenv("ALF_TRACE"), "a");
        if (log) { fprintf(log, "%s %s\n", kind, path); fclose(log); }
    }
    if (!want || strncmp(want, kind, k) || want[k] != ':') return;
    want += k + 1;
    colon = strchr(want, ':');
    if (!colon) return;
    m = (size_t)(colon - want);
    n = strlen(path);
    if (n < m || strncmp(path + n - m, want, m)) return;
    if (++seen != atoi(colon + 1)) return;
    fprintf(stderr, "ALF_KILL fired: %s %s\n", kind, path);
    fflush(stderr);
    raise(SIGKILL);
}

static int after_rename(const char *old, int rc)
{
    if (!rc) event("renamed", old);
    return rc;
}

static int path_of(int fd, char *path, size_t size)
{
#ifdef __APPLE__
    (void)size;
    return fcntl(fd, F_GETPATH, path) == 0;
#else
    char link[64];
    ssize_t n;
    snprintf(link, sizeof link, "/proc/self/fd/%d", fd);
    n = readlink(link, path, size - 1);
    if (n < 0) return 0;
    path[n] = 0;
    return 1;
#endif
}

static void before_sync(int fd)
{
    char path[4096];
    if (path_of(fd, path, sizeof path)) event("sync", path);
}

#ifdef __APPLE__
static int my_rename(const char *old, const char *new_)
{
    event("rename", old);
    return after_rename(old, rename(old, new_));
}
static int my_remove(const char *path) { event("remove", path); return remove(path); }
static int my_fsync(int fd) { before_sync(fd); return fsync(fd); }

#define INTERPOSE(mine, theirs) \
    __attribute__((used, section("__DATA,__interpose"))) static struct { const void *a, *b; } \
    interpose_##theirs = { (const void *)mine, (const void *)theirs };
INTERPOSE(my_rename, rename)
INTERPOSE(my_remove, remove)
INTERPOSE(my_fsync, fsync)
#else
ssize_t write(int fd, const void *data, size_t n)
{
    static ssize_t (*real)(int, const void *, size_t);
    const char *full = getenv("ALF_FULL");
    char path[4096];
    if (!real) real = (ssize_t (*)(int, const void *, size_t))dlsym(RTLD_NEXT, "write");
    if (full && fd > 2 && path_of(fd, path, sizeof path)) {
        size_t m = strlen(full), l = strlen(path);
        if (l >= m && !strcmp(path + l - m, full)) {
            fprintf(stderr, "ALF_FULL fired: %s\n", path);
            errno = ENOSPC;
            return -1;
        }
    }
    return real(fd, data, n);
}
int rename(const char *old, const char *new_)
{
    int (*real)(const char *, const char *) = (int (*)(const char *, const char *))dlsym(RTLD_NEXT, "rename");
    event("rename", old);
    return after_rename(old, real(old, new_));
}
int remove(const char *path)
{
    int (*real)(const char *) = (int (*)(const char *))dlsym(RTLD_NEXT, "remove");
    event("remove", path);
    return real(path);
}
int fsync(int fd)
{
    int (*real)(int) = (int (*)(int))dlsym(RTLD_NEXT, "fsync");
    before_sync(fd);
    return real(fd);
}
#endif
