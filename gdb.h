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
 * 04/12/26 - Chenxi Zhou: Created                                               *
 *                                                                               *
 *********************************************************************************/

/*  gdb.h -- minimal reader of FastGA genome databases (.1gdb + .bps), and the same
 *    structure built from a FASTA file into an unlinked temporary file.
 */

#ifndef GDB_H_
#define GDB_H_

#include "misc.h"

#ifdef __cplusplus
extern "C" {
#endif

/*  A scaffold is a run of contigs separated by gaps of N.  Contig bases are stored 2 bits per
      base (4 per byte, first base in the low bits) in the .bps file, each contig starting on a
      byte boundary, exactly as FastGA's FAtoGDB writes them.                                   */

typedef struct {
    int64  clen;      //  contig length
    int64  sbeg;      //  start of the contig in its scaffold
    int64  boff;      //  byte offset of the contig in the .bps file
} GContig;

typedef struct {
    char  *name;      //  scaffold name (header up to the first white space)
    int64  slen;      //  scaffold length, gaps included
    int    fctg;      //  first contig
    int    ectg;      //  last contig + 1
} GScaff;

typedef struct {
    int      nscaff;
    GScaff  *scf;
    int      nctg;
    GContig *ctg;
    int64    total;   //  sum of scaffold lengths
    int      fd;      //  .bps file (read with pread, so threads can share it)
} Gdb;

//  Open a FastGA .1gdb (the path must end in .1gdb) and its .bps.  Returns 0 on success.

int  gdb_open(Gdb *g, char *path);

/*  Read a FASTA file (possibly gzipped; "-" = stdin) into a temporary .bps in directory
      tmpdir, which is unlinked at once, so it disappears when the program ends.  N runs
      become gaps, other non-ACGT characters become A, trailing N's of a sequence are dropped:
      the same skeleton and bases as FAtoGDB.  Returns 0 on success.                          */

int  gdb_from_fasta(Gdb *g, char *path, char *tmpdir);

/*  Bases [beg,end) of scaffold s into buf as codes 0..3 (A,C,G,T), gaps as 4.  tmp must have
      room for (end - beg) / 4 + 2 bytes.  Thread-safe.                                       */

void gdb_fetch(Gdb *g, int s, int64 beg, int64 end, uint8 *buf, uint8 *tmp);

void gdb_close(Gdb *g);

#ifdef __cplusplus
}
#endif

#endif
