/*  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
    LICENSES/LicenseRef-ALF-additional-terms.txt. */

/* Test library of restart_sets.py (#373): SIGKILL ALF.out at one chosen file operation of a publication.
   Preloaded (LD_PRELOAD, DYLD_INSERT_LIBRARIES); ALF.out has no code for it.
   ALF_KILL = <event>:<end of the path>:<n>, the n-th matching call of one process:
     sync         before fsync of a path ending so
     rename       before rename of a source ending so
     renamed      after that rename
     remove       before remove of a path ending so
   Linux only: ALF_FULL = <end of the path>, such a file is on a full disk, however the runtime writes it: write,
   pwrite and writev fail; fwrite, fputc and fputs report success and lose the data, and fflush and fclose fail;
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
#include <stdio_ext.h>
#include <sys/uio.h>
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
/* The next definition of a function this library replaces. */
#define REAL(name) static __typeof__(name) *real; if (!real) real = (__typeof__(name) *)dlsym(RTLD_NEXT, #name)

static int full(int fd)
{
    const char *want = getenv("ALF_FULL");
    char path[4096];
    size_t m, l;

    if (!want || fd <= 2 || !path_of(fd, path, sizeof path)) return 0;
    m = strlen(want);
    l = strlen(path);
    if (l < m || strcmp(path + l - m, want)) return 0;
    fprintf(stderr, "ALF_FULL fired: %s\n", path);
    errno = ENOSPC;
    return 1;
}

static int full_stream(FILE *f) { return f && __fwritable(f) && full(fileno(f)); }

ssize_t write(int fd, const void *data, size_t n)
{
    REAL(write);
    return full(fd) ? -1 : real(fd, data, n);
}
ssize_t pwrite(int fd, const void *data, size_t n, off_t at)
{
    REAL(pwrite);
    return full(fd) ? -1 : real(fd, data, n, at);
}
ssize_t pwrite64(int fd, const void *data, size_t n, off64_t at)
{
    REAL(pwrite64);
    return full(fd) ? -1 : real(fd, data, n, at);
}
ssize_t writev(int fd, const struct iovec *parts, int n)
{
    REAL(writev);
    return full(fd) ? -1 : real(fd, parts, n);
}
/* A stream keeps what it is given in its buffer: the full disk shows when the buffer is written out. */
size_t fwrite(const void *data, size_t each, size_t n, FILE *f)
{
    REAL(fwrite);
    return full_stream(f) ? n : real(data, each, n, f);
}
#undef putc
int fputc(int c, FILE *f)
{
    REAL(fputc);
    return full_stream(f) ? (unsigned char)c : real(c, f);
}
int putc(int c, FILE *f)
{
    REAL(putc);
    return full_stream(f) ? (unsigned char)c : real(c, f);
}
int fputs(const char *text, FILE *f)
{
    REAL(fputs);
    return full_stream(f) ? 1 : real(text, f);
}
int fflush(FILE *f)
{
    REAL(fflush);
    if (!full_stream(f)) return real(f);
    __fpurge(f);    /* also what reached the buffer by a way not replaced here */
    errno = ENOSPC;
    return EOF;
}
int fclose(FILE *f)
{
    REAL(fclose);
    if (!full_stream(f)) return real(f);
    __fpurge(f);
    real(f);
    errno = ENOSPC;
    return EOF;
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
