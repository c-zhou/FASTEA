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

/*  gdb.c -- minimal reader of FastGA genome databases (.1gdb + .bps), and the same
 *    structure built from a FASTA file into an unlinked temporary file.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <unistd.h>
#include <fcntl.h>
#include <errno.h>
#include <zlib.h>

#include "gdb.h"
#include "ONElib.h"

//  FastGA's schema for .1gdb files (GDB.c)

static char *GdbSchemaText =
    "1 3 def 1 0                         schema for genome skeleton\n"
    ".\n"
    "P 3 gdb                             GDB\n"
    "D f 4 4 REAL 4 REAL 4 REAL 4 REAL   global: base frequency vector\n"
    "D u 0                               global: upper case when displayed (Deprecated)\n"
    "O S 1 6 STRING                      id for a scaffold\n"
    "D G 1 3 INT                         gap of given length\n"
    "D C 1 3 INT                         contig of given length\n"
    "D M 1 8 INT_LIST                    mask pair list for a contig\n";

#define PACKED_LEN(n)  (((n) + 3) >> 2)

//  Growing arrays of the skeleton

static void add_scaff(Gdb *g, int *cap, char *hdr, int64 hlen)
{
    GScaff *s;
    int64   k;

    if (g->nscaff >= *cap) {
        *cap   = 2 * *cap + 1024;
        g->scf = Realloc(g->scf, sizeof(GScaff) * *cap, "scaffolds");
    }
    for (k = 0; k < hlen; k++)                  //  name = header up to the first white space
        if (isspace((unsigned char) hdr[k]))
            break;
    s = g->scf + g->nscaff++;
    s->name = Malloc(k + 1, "scaffold name");
    memcpy(s->name, hdr, k);
    s->name[k] = 0;
    s->slen = 0;
    s->fctg = s->ectg = g->nctg;
}

static void add_contig(Gdb *g, int *cap, int64 clen, int64 *boff)
{
    GScaff  *s;
    GContig *c;

    if (g->nctg >= *cap) {
        *cap   = 2 * *cap + 1024;
        g->ctg = Realloc(g->ctg, sizeof(GContig) * *cap, "contigs");
    }
    s = g->scf + g->nscaff - 1;
    c = g->ctg + g->nctg++;
    c->clen = clen;
    c->sbeg = s->slen;
    c->boff = *boff;
    s->slen += clen;
    s->ectg  = g->nctg;
    *boff   += PACKED_LEN(clen);
}

static void finish(Gdb *g)
{
    int s;

    g->total = 0;
    for (s = 0; s < g->nscaff; s++)
        g->total += g->scf[s].slen;
}

int gdb_open(Gdb *g, char *path)
{
    OneSchema *schema;
    OneFile   *of;
    char      *bps, *base;
    int64      n, boff, end;
    int        scap, ccap;

    memset(g, 0, sizeof(Gdb));
    g->fd = -1;
    n = (int64) strlen(path);
    if (n < 6 || strcmp(path + n - 5, ".1gdb") != 0) {
        fprintf(stderr, "[E::%s] %s: a GDB must be given with its .1gdb extension\n", __func__, path);
        return 1;
    }

    //  .bps file: <dir>/.<root>.bps

    bps  = Malloc(n + 8, "path");
    base = strrchr(path, '/');
    base = (base == NULL) ? path : base + 1;
    memcpy(bps, path, base - path);
    sprintf(bps + (base - path), ".%.*s.bps", (int) (strlen(base) - 5), base);
    g->fd = open(bps, O_RDONLY);
    if (g->fd < 0) {
        fprintf(stderr, "[E::%s] cannot open %s, the sequence file of %s\n", __func__, bps, path);
        free(bps);
        return 1;
    }

    schema = oneSchemaCreateFromText(GdbSchemaText);
    of = (schema == NULL) ? NULL : oneFileOpenRead(path, schema, "gdb", 1);
    if (of == NULL) {
        fprintf(stderr, "[E::%s] cannot read %s as a GDB\n", __func__, path);
        if (schema != NULL)
            oneSchemaDestroy(schema);
        close(g->fd);
        free(bps);
        return 1;
    }

    scap = ccap = 0;
    boff = 0;
    while (oneReadLine(of)) {
        if (of->lineType == 'S')
            add_scaff(g, &scap, oneString(of), (int64) oneLen(of));
        else if (of->lineType == 'G' && g->nscaff > 0)
            g->scf[g->nscaff - 1].slen += oneInt(of, 0);
        else if (of->lineType == 'C' && g->nscaff > 0)
            add_contig(g, &ccap, oneInt(of, 0), &boff);
    }
    oneFileClose(of);
    oneSchemaDestroy(schema);

    end = lseek(g->fd, 0, SEEK_END);
    if (end < boff) {
        fprintf(stderr, "[E::%s] %s holds %lld bytes, but %s needs %lld\n",
                __func__, bps, (long long) end, path, (long long) boff);
        free(bps);
        return 1;
    }
    free(bps);
    finish(g);
    return 0;
}

/*  FASTA -> skeleton + packed bases.  As FAtoGDB: a sequence is split into contigs at every run
      of N/n, every other character in a sequence line is read as A (white space is skipped),
      leading N's give an empty first contig and a gap, and trailing N's are dropped.          */

#define FA_BLOCK 0x100000

typedef struct {
    int    fd;
    uint8 *buf;
    int64  nbuf, nout;
} PackOut;

static void pack_write(PackOut *p)
{
    int64 k;
    ssize_t w;

    k = 0;
    while (k < p->nbuf) {
        w = write(p->fd, p->buf + k, p->nbuf - k);
        if (w < 0) {
            if (errno == EINTR)
                continue;
            fprintf(stderr, "[E::%s] cannot write the temporary genome file: %s\n", __func__, strerror(errno));
            exit(1);
        }
        k += w;
    }
    p->nout += p->nbuf;
    p->nbuf  = 0;
}

int gdb_from_fasta(Gdb *g, char *path, char *tmpdir)
{
    gzFile   f;
    char    *tmp, *hdr;
    uint8   *blk;
    uint8    code[256], c, x, byte;
    PackOut  P;
    int      n, k, inhdr, bol, scap, ccap, m, inseq;
    int64    hlen, hcap, clen, nrun, boff;

    memset(g, 0, sizeof(Gdb));
    g->fd = -1;
    memset(code, 0, 256);
    code['C'] = code['c'] = 1;
    code['G'] = code['g'] = 2;
    code['T'] = code['t'] = 3;
    code['N'] = code['n'] = 4;

    if (strcmp(path, "-") == 0)
        f = gzdopen(fileno(stdin), "r");
    else
        f = gzopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s\n", __func__, path);
        return 1;
    }
    gzbuffer(f, FA_BLOCK);

    tmp = Malloc(strlen(tmpdir) + 32, "path");
    sprintf(tmp, "%s/.TEaln.%d.bps.XXXXXX", tmpdir, (int) getpid());
    P.fd = mkstemp(tmp);
    if (P.fd < 0) {
        fprintf(stderr, "[E::%s] cannot create a temporary file in %s: %s\n", __func__, tmpdir, strerror(errno));
        gzclose(f);
        free(tmp);
        return 1;
    }
    unlink(tmp);                        //  gone from the directory; freed when the file is closed
    free(tmp);
    P.buf  = Malloc(FA_BLOCK, "pack buffer");
    P.nbuf = P.nout = 0;

    blk   = Malloc(FA_BLOCK, "read buffer");
    hcap  = 1024;
    hdr   = Malloc(hcap, "header");
    hlen  = 0;
    scap  = ccap = 0;
    boff  = 0;
    clen  = nrun = 0;
    inseq = 0;                          //  a sequence (scaffold) is open
    byte  = 0;
    m     = 0;
    inhdr = 0;
    bol   = 1;

#define FLUSH_BYTE                                         \
    do {                                                   \
        if (P.nbuf >= FA_BLOCK)                            \
            pack_write(&P);                                \
        P.buf[P.nbuf++] = byte;                            \
        byte = 0;                                          \
        m    = 0;                                          \
    } while (0)

#define END_CONTIG                                         \
    do {                                                   \
        if (m > 0)                                         \
            FLUSH_BYTE;                                    \
        add_contig(g, &ccap, clen, &boff);                 \
        clen = 0;                                          \
    } while (0)

    while ((n = gzread(f, blk, FA_BLOCK)) > 0) {
        for (k = 0; k < n; k++) {
            c = blk[k];
            if (inhdr) {
                if (c == '\n') {
                    for (hlen = 0; hdr[hlen] != 0 && isspace((unsigned char) hdr[hlen]); hlen++)
                        ;
                    add_scaff(g, &scap, hdr + hlen, (int64) strlen(hdr + hlen));
                    hlen  = 0;
                    inhdr = 0;
                    bol   = 1;
                    inseq = 1;
                } else {
                    if (hlen + 2 >= hcap) {
                        hcap *= 2;
                        hdr   = Realloc(hdr, hcap, "header");
                    }
                    hdr[hlen++] = (char) c;
                    hdr[hlen]   = 0;
                }
                continue;
            }
            if (c == '\n') {
                bol = 1;
                continue;
            }
            if (bol && c == '>') {
                if (inseq)
                    END_CONTIG;         //  trailing N's (nrun) are dropped
                inhdr = 1;
                hdr[0] = 0;
                hlen = 0;
                nrun = 0;
                bol  = 0;
                continue;
            }
            bol = 0;
            if (isspace(c))
                continue;
            if (!inseq) {
                if (c == 0x1f && k + 1 < n && blk[k + 1] == 0x8b)
                    fprintf(stderr, "[E::%s] %s: compressed twice? (gzip data inside the gzip file)\n",
                            __func__, path);
                else
                    fprintf(stderr, "[E::%s] %s: sequence before the first '>' header\n", __func__, path);
                exit(1);
            }
            x = code[c];
            if (x == 4) {
                nrun += 1;
                continue;
            }
            if (nrun > 0) {             //  a gap ends: close the contig before it (maybe empty)
                END_CONTIG;
                g->scf[g->nscaff - 1].slen += nrun;
                nrun = 0;
            }
            byte |= (uint8) (x << m);
            clen += 1;
            if (m == 6)
                FLUSH_BYTE;
            else
                m += 2;
        }
    }
    if (n < 0) {
        fprintf(stderr, "[E::%s] error reading %s\n", __func__, path);
        exit(1);
    }
    if (inhdr) {                        //  last header without a newline
        for (hlen = 0; hdr[hlen] != 0 && isspace((unsigned char) hdr[hlen]); hlen++)
            ;
        add_scaff(g, &scap, hdr + hlen, (int64) strlen(hdr + hlen));
        inseq = 1;
    }
    if (inseq)
        END_CONTIG;
    pack_write(&P);

#undef FLUSH_BYTE
#undef END_CONTIG

    gzclose(f);
    free(blk);
    free(hdr);
    free(P.buf);
    g->fd = P.fd;
    finish(g);
    return 0;
}

void gdb_fetch(Gdb *g, int s, int64 beg, int64 end, uint8 *buf, uint8 *tmp)
{
    GScaff  *S;
    GContig *C;
    int      lo, hi, mid, c;
    int64    b, e, p, q, nb, off;
    ssize_t  r;
    uint8    v;

    S = g->scf + s;
    memset(buf, 4, end - beg);          //  gaps

    //  first contig ending after beg

    lo = S->fctg;
    hi = S->ectg;
    while (lo < hi) {
        mid = (lo + hi) / 2;
        if (g->ctg[mid].sbeg + g->ctg[mid].clen <= beg)
            lo = mid + 1;
        else
            hi = mid;
    }
    for (c = lo; c < S->ectg && g->ctg[c].sbeg < end; c++) {
        C = g->ctg + c;
        b = (beg > C->sbeg) ? beg - C->sbeg : 0;                        //  contig coords
        e = (end < C->sbeg + C->clen) ? end - C->sbeg : C->clen;
        if (b >= e)
            continue;
        p  = b >> 2;                    //  bytes [p, q)
        q  = PACKED_LEN(e);
        nb = q - p;
        off = 0;
        while (off < nb) {
            r = pread(g->fd, tmp + off, nb - off, C->boff + p + off);
            if (r < 0 && errno == EINTR)
                continue;
            if (r <= 0) {
                fprintf(stderr, "[E::%s] cannot read the genome sequence file: %s\n",
                        __func__, r < 0 ? strerror(errno) : "unexpected end of file");
                exit(1);
            }
            off += r;
        }
        for (q = b; q < e; q++) {
            v = tmp[(q >> 2) - p];
            buf[C->sbeg + q - beg] = (v >> (2 * (q & 3))) & 3;
        }
    }
}

void gdb_close(Gdb *g)
{
    int s;

    for (s = 0; s < g->nscaff; s++)
        free(g->scf[s].name);
    free(g->scf);
    free(g->ctg);
    if (g->fd >= 0)
        close(g->fd);
    memset(g, 0, sizeof(Gdb));
    g->fd = -1;
}
