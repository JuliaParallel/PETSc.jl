/* Run a program with transparent huge pages turned off for it: the flag survives exec and is
 * inherited by children, and khugepaged skips the process.
 * Usage: nothp program [args...]
 * Build: gcc -O2 -o nothp nothp.c */
#include <stdio.h>
#include <sys/prctl.h>
#include <unistd.h>

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: nothp program [args...]\n");
        return 2;
    }
    if (prctl(PR_SET_THP_DISABLE, 1, 0, 0, 0) != 0) {
        perror("nothp: prctl(PR_SET_THP_DISABLE)");
        return 1;
    }
    execvp(argv[1], argv + 1);
    perror("nothp: execvp");
    return 127;
}
