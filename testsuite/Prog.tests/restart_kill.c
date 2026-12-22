/*  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
    LICENSES/LicenseRef-ALF-additional-terms.txt. */

/* Test library of restart_sets.py (#373): SIGKILL ALF.out at one chosen file operation of a publication.
   Preloaded (LD_PRELOAD, DYLD_INSERT_LIBRARIES); ALF.out has no code for it.
   ALF_KILL = <event>:<end of the path>:<n>, the n-th matching call of one process:
     sync         before fsync of a path ending so
     rename       before rename of a source ending so
     renamed      after that rename
     remove       before remove of a path ending so */
#define _GNU_SOURCE
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#ifndef __APPLE__
#include <dlfcn.h>
#endif

static int seen;

static void event(const char *kind, const char *path)
{
    const char *want = getenv("ALF_KILL"), *colon;
    size_t k = strlen(kind), m, n;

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

static void before_sync(int fd)
{
    char path[4096];
#ifdef __APPLE__
    if (fcntl(fd, F_GETPATH, path)) return;
#else
    char link[64];
    ssize_t n;
    snprintf(link, sizeof link, "/proc/self/fd/%d", fd);
    n = readlink(link, path, sizeof path - 1);
    if (n < 0) return;
    path[n] = 0;
#endif
    event("sync", path);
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
