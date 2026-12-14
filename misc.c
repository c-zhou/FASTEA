/*********************************************************************************
 * MIT License                                                                   *
 *                                                                               *
 * Copyright (c) 2026 Chenxi Zhou <chnx.zhou@gmail.com>                          *
 *                                                                               *
 * Permission is hereby granted, free of charge, to any person obtaining a copy  *
 * of this software and associated documentation files (the "Software"), to deal *
 * in the Software without restriction, including without limitation the rights  *
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell     *
 * copies of the Software, and to permit persons to whom the Software is         *
 * furnished to do so, subject to the following conditions:                      *
 *                                                                               *
 * The above copyright notice and this permission notice shall be included in    *
 * all copies or substantial portions of the Software.                           *
 *                                                                               *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR    *
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,      *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE   *
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER        *
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, *
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE *
 * SOFTWARE.                                                                     *
 *********************************************************************************/

/********************************** Revision History *****************************
 *                                                                               *
 * 02/12/26 - Chenxi Zhou: Created                                               *
 *                                                                               *
 *********************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/time.h>

#include "misc.h"

void *Malloc(size_t n, const char *what)
{
    void *p;

    p = malloc(n);
    if (p == NULL && n > 0) {
        fprintf(stderr, "[E::%s] out of memory (%s, %zu bytes)\n", __func__, what, n);
        exit(1);
    }
    return p;
}

void *Calloc(size_t n, size_t s, const char *what)
{
    void *p;

    p = calloc(n, s);
    if (p == NULL && n > 0 && s > 0) {
        fprintf(stderr, "[E::%s] out of memory (%s, %zu bytes)\n", __func__, what, n * s);
        exit(1);
    }
    return p;
}

void *Realloc(void *p, size_t n, const char *what)
{
    p = realloc(p, n);
    if (p == NULL && n > 0) {
        fprintf(stderr, "[E::%s] out of memory (%s, %zu bytes)\n", __func__, what, n);
        exit(1);
    }
    return p;
}

char *Strdup(const char *s, const char *what)
{
    char *p;

    p = strdup(s);
    if (p == NULL) {
        fprintf(stderr, "[E::%s] out of memory (%s)\n", __func__, what);
        exit(1);
    }
    return p;
}

double cputime(void)
{
    struct rusage r;
    getrusage(RUSAGE_SELF, &r);
    return r.ru_utime.tv_sec + r.ru_stime.tv_sec + 1e-6 * (r.ru_utime.tv_usec + r.ru_stime.tv_usec);
}

#ifdef __linux__
void liftrlimit()
{
    struct rlimit r;
    getrlimit(RLIMIT_AS, &r);
    r.rlim_cur = r.rlim_max;
    setrlimit(RLIMIT_AS, &r);
}
#else
void liftrlimit() {}
#endif

long peakrss(void)
{
    struct rusage r;
    getrusage(RUSAGE_SELF, &r);
#ifdef __linux__
    return r.ru_maxrss * 1024;
#else
    return r.ru_maxrss;
#endif
}

double realtime(void)
{
    struct timeval tp;
    gettimeofday(&tp, NULL);
    return tp.tv_sec + tp.tv_usec * 1e-6;
}

double realtime0;

void sys_init(void)
{
    liftrlimit();
    realtime0 = realtime();
}
