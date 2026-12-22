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

#ifndef MISC_H_
#define MISC_H_

#include <stdint.h>
#include <stddef.h>

#define TEALN_VERSION "0.2"
#define TEANO_VERSION "0.2"
#define TEKIT_VERSION "0.2"

typedef int64_t  int64;
typedef uint64_t uint64;
typedef int32_t  int32;
typedef uint32_t uint32;
typedef uint8_t  uint8;

extern double realtime0;

#ifdef __cplusplus
extern "C" {
#endif

void *Malloc(size_t n, const char *what);
void *Calloc(size_t n, size_t s, const char *what);
void *Realloc(void *p, size_t n, const char *what);
char *Strdup(const char *s, const char *what);

double cputime(void);
double realtime(void);
long   peakrss(void);
void   liftrlimit(void);
void   sys_init(void);

#ifdef __cplusplus
}
#endif

#endif
