/*  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
    LICENSES/LicenseRef-ALF-additional-terms.txt. */

/* Test program of restart_sets.py (#373): restart_kill.c must let every way a runtime may write a file fail.
   usage: restart_full_probe <write|pwrite|writev|fwrite|fputc|fflush> <path>. Exit 0 if every call reported success.
   restart_sets.py also runs it with ALF_SHORT and ALF_GARBLE, where the calls succeed and the file is wrong.
   Linux only. */
#define _GNU_SOURCE
#include <fcntl.h>
#include <stdio.h>
#include <string.h>
#include <sys/uio.h>
#include <unistd.h>

int main(int argc, char **argv)
{
    static char text[] = "0123456789";
    const char *way;
    int bad = 0;

    if (argc != 3) return 2;
    way = argv[1];
    if (*way == 'f') {
        FILE *f = fopen(argv[2], "w");
        if (!f) return 2;
        if (!strcmp(way, "fputc")) for (int i = 0; i < 10; i++) bad |= fputc(text[i], f) == EOF;
        else bad |= fwrite(text, 1, 10, f) != 10;
        if (!strcmp(way, "fflush")) {
            /* the only report: the close that follows is not looked at */
            bad |= fflush(f) != 0;
            fclose(f);
        } else {
            bad |= fclose(f) != 0;
        }
    } else {
        int fd = open(argv[2], O_WRONLY | O_CREAT | O_TRUNC, 0600);
        struct iovec part = { text, 10 };
        if (fd < 0) return 2;
        if (!strcmp(way, "pwrite")) bad |= pwrite(fd, text, 10, 0) != 10;
        else if (!strcmp(way, "writev")) bad |= writev(fd, &part, 1) != 10;
        else bad |= write(fd, text, 10) != 10;
        bad |= close(fd) != 0;
    }
    return bad;
}
