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
 * 13/12/26 - Chenxi Zhou: Created                                               *
 *                                                                               *
 *********************************************************************************/

/*  TEkit.c -- auxiliary tools for TEaln and TEano
 *    paf   convert a .1tea to PAF, exactly as TEaln writes it (the decoy windows of
 *          TEaln -R are left out); with -c the =/X CIGAR is rebuilt from the sequences
 *    bed   convert a RepeatMasker .out or a GFF3 to BED, per fragment or per element (-r coloured)
 *    mask  soft- or hard-mask a FASTA at the intervals of a BED file
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>

#include "misc.h"
#include "gdb.h"
#include "ONElib.h"
#include "ketopt.h"

#define TEKIT_VERSION "0.1"

typedef struct {
    char  *name;
    int64  len;
} Name;

static Name  *Gn, *Ln;          //  genome sequences, library consensi
static int    NG, NL, GCap, LCap;
static uint8 *Lseq;             //  library bases (codes 0..4), when -c
static int64 *Loff;             //  offset of each consensus in Lseq

static uint8 Code[256];
static const uint8 Comp[5] = { 3, 2, 1, 0, 4 };

static void add_name(Name **a, int *n, int *cap, char *s, int64 len)
{
    if (*n >= *cap) {
        *cap = 2 * *cap + 1024;
        *a   = Realloc(*a, sizeof(Name) * *cap, "names");
    }
    (*a)[*n].name = Malloc(len + 1, "name");
    memcpy((*a)[*n].name, s, len);
    (*a)[*n].name[len] = 0;
    (*a)[*n].len = 0;
    *n += 1;
}

//  Library FASTA -> bases in the order of the .1tea's consensi (matched by name)

static int read_library(char *path)
{
    gzFile  f;
    char   *line, *name;
    int     cap, n, k, cur, lo, hi, *idx;
    int64   tot, m, i;
    int64  *len;

    f = (strcmp(path, "-") == 0) ? gzdopen(fileno(stdin), "r") : gzopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s\n", __func__, path);
        return 1;
    }
    tot = 0;
    for (k = 0; k < NL; k++)
        tot += Ln[k].len;
    Lseq = Malloc(tot + 1, "library");
    Loff = Malloc(sizeof(int64) * (NL + 1), "library");
    len  = Calloc(NL, sizeof(int64), "library");
    m = 0;
    for (k = 0; k < NL; k++) {
        Loff[k] = m;
        m += Ln[k].len;
    }
    idx = Malloc(sizeof(int) * NL, "library");          //  consensi sorted by name
    for (k = 0; k < NL; k++)
        idx[k] = k;
    for (k = 1; k < NL; k++) {                           //  insertion sort is fine for libraries
        cur = idx[k];
        for (n = k - 1; n >= 0 && strcmp(Ln[idx[n]].name, Ln[cur].name) > 0; n--)
            idx[n + 1] = idx[n];
        idx[n + 1] = cur;
    }
    cap  = 1 << 20;
    line = Malloc(cap, "line");
    cur  = -1;
    while (gzgets(f, line, cap) != NULL) {
        n = (int) strlen(line);
        while (n == cap - 1 && line[n - 1] != '\n') {   //  long line: grow
            cap *= 2;
            line = Realloc(line, cap, "line");
            if (gzgets(f, line + n, cap - n) == NULL)
                break;
            n += (int) strlen(line + n);
        }
        if (line[0] == '>') {
            name = line + 1;
            for (i = 0; name[i] && name[i] != ' ' && name[i] != '\t' && name[i] != '\n' && name[i] != '\r'; i++)
                ;
            name[i] = 0;
            lo = 0;
            hi = NL;
            while (lo < hi) {
                k = (lo + hi) / 2;
                if (strcmp(Ln[idx[k]].name, name) < 0)
                    lo = k + 1;
                else
                    hi = k;
            }
            cur = (lo < NL && strcmp(Ln[idx[lo]].name, name) == 0) ? idx[lo] : -1;
            continue;
        }
        if (cur < 0)
            continue;
        for (i = 0; i < n; i++) {
            if (line[i] == '\n' || line[i] == '\r' || line[i] == ' ')
                continue;
            if (len[cur] < Ln[cur].len)
                Lseq[Loff[cur] + len[cur]] = Code[(uint8) line[i]];
            len[cur] += 1;
        }
    }
    gzclose(f);
    for (k = 0; k < NL; k++)
        if (len[k] != Ln[k].len) {
            fprintf(stderr, "[E::%s] %s: consensus %s has length %lld, not %lld as in the .1tea\n",
                    __func__, path, Ln[k].name, (long long) len[k], (long long) Ln[k].len);
            return 1;
        }
    free(len);
    free(idx);
    free(line);
    return 0;
}

static void paf_usage(FILE *fp, int status)
{
    fprintf(fp, "Usage: TEkit paf [options] <hits.1tea>\n");
    fprintf(fp, "Options:\n");
    fprintf(fp, "    -c           output =/X CIGAR in the cg tag\n");
    fprintf(fp, "    -g FILE      use FILE instead of genome referenced in the input\n");
    fprintf(fp, "    -l FILE      use FILE instead of library referenced in the input\n");
    fprintf(fp, "    -P DIR       directory for the temporary genome file of a FASTA genome [.]\n");
    fprintf(fp, "    -o FILE      output file [stdout]\n");
    exit(status);
}

static int tk_paf(int argc, char *argv[])
{
    ketopt_t   o = KETOPT_INIT;
    OneFile   *of;
    OneSchema *schema;
    FILE      *out;
    Gdb        G;
    char      *gpath, *lpath, *opath, *tmp, *cg;
    int        c, cigar, last, have, strand, op, k, ngen;
    int64      a[6], score, mat, mis, ins, del, cover, nops, gapo, cols, j, gp, lp, len;
    int64     *ops, opcap, gcap, cgcap, cgn, run, t;
    uint8     *gbuf, *pbuf, gb, lb;
    char       rop, cop;

    cigar = 0;
    gpath = lpath = opath = NULL;
    tmp = ".";
    while ((c = ketopt(&o, argc, argv, 1, "hcg:l:o:P:", NULL)) >= 0) {
        if (c == 'h') paf_usage(stdout, 0);
        else if (c == 'c') cigar = 1;
        else if (c == 'g') gpath = o.arg;
        else if (c == 'l') lpath = o.arg;
        else if (c == 'o') opath = o.arg;
        else if (c == 'P') tmp   = o.arg;
        else {
            fprintf(stderr, "[E::%s] unknown option or missing argument\n", __func__);
            return 1;
        }
    }
    if (argc - o.ind != 1)
        paf_usage(stderr, 1);

    schema = oneSchemaCreateFromText(
        "1 3 def 1 0\n.\nP 3 tea\nO K 4 3 INT 3 INT 3 INT 3 INT\nO S 1 6 STRING\nD L 1 3 INT\n"
        "O Q 1 6 STRING\nO A 6 3 INT 3 INT 3 INT 3 INT 3 INT 3 INT\nD R 0\nD X 1 3 INT\n"
        "D N 4 3 INT 3 INT 3 INT 3 INT\nD G 1 8 INT_LIST\nD W 1 3 INT\n");
    of = (schema == NULL) ? NULL : oneFileOpenRead(argv[o.ind], schema, "tea", 1);
    if (of == NULL) {
        fprintf(stderr, "[E::%s] cannot read %s as a .1tea file\n", __func__, argv[o.ind]);
        return 1;
    }
    if (cigar) {                        //  the inputs: given, else the file's references
        if (of->reference != NULL) {
            if (gpath == NULL && oneReferenceCount(of) > 0)
                gpath = of->reference[0].filename;
            if (lpath == NULL && oneReferenceCount(of) > 1)
                lpath = of->reference[1].filename;
        }
        if (gpath == NULL || lpath == NULL) {
            fprintf(stderr, "[E::%s] -c needs the genome and the library (-g, -l)\n", __func__);
            return 1;
        }
    }

    out = stdout;
    if (opath != NULL && (out = fopen(opath, "w")) == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, opath);
        return 1;
    }
    memset(Code, 4, 256);
    Code['A'] = Code['a'] = 0;
    Code['C'] = Code['c'] = 1;
    Code['G'] = Code['g'] = 2;
    Code['T'] = Code['t'] = 3;

    NG = NL = GCap = LCap = 0;
    Gn = Ln = NULL;
    last  = 0;                          //  object type the next L line belongs to
    have  = 0;                          //  an A object is pending
    ops   = NULL;
    opcap = nops = 0;
    gbuf  = pbuf = NULL;
    gcap  = 0;
    cg    = NULL;
    cgcap = 0;
    strand = 0;
    score = mat = mis = ins = del = cover = 0;
    memset(a, 0, sizeof(a));
    memset(&G, 0, sizeof(G));

#define FLUSH_HIT                                                                                       \
    if (have) {                                                                                         \
        gapo = 0;                                                                                       \
        for (j = 0; j < nops; j++)                                                                      \
            if ((ops[j] & 3) != 0)                                                                      \
                gapo += 1;                                                                              \
        cols = mat + mis + ins + del;                                                                   \
        fprintf(out, "%s\t%lld\t%lld\t%lld\t%c\t%s\t%lld\t%lld\t%lld\t%lld\t%lld\t255"                  \
                     "\tAS:i:%lld\tid:f:%.4f\tde:f:%.4f\tcv:i:%lld\tmm:i:%lld\tni:i:%lld\tnd:i:%lld",   \
                Gn[a[0]].name, (long long) Gn[a[0]].len, (long long) a[1], (long long) a[2],            \
                strand ? '-' : '+', Ln[a[3]].name, (long long) Ln[a[3]].len, (long long) a[4],          \
                (long long) a[5], (long long) mat, (long long) cols, (long long) score,                 \
                (double) mat / cols, (double) (mis + gapo) / (mat + mis + gapo), (long long) cover,     \
                (long long) mis, (long long) ins, (long long) del);                                     \
        if (cigar)                                                                                      \
            write_cigar();                                                                              \
        fputc('\n', out);                                                                               \
        have = 0;                                                                                       \
    }

    //  =/X CIGAR: walk the M/I/D ops along the consensus (forward) and the genome (reverse
    //  complement for '-' hits)

#define write_cigar()                                                                                   \
    do {                                                                                                \
        len = a[2] - a[1];                                                                              \
        if (len + 1 > gcap) {                                                                           \
            gcap = 2 * len + 1024;                                                                      \
            gbuf = Realloc(gbuf, gcap, "genome");                                                       \
            pbuf = Realloc(pbuf, gcap / 4 + 8, "genome");                                               \
        }                                                                                               \
        gdb_fetch(&G, (int) a[0], a[1], a[2], gbuf, pbuf);                                              \
        gp  = strand ? len - 1 : 0;                                                                     \
        lp  = Loff[a[3]] + a[4];                                                                        \
        cgn = 0;                                                                                        \
        rop = 0;                                                                                        \
        run = 0;                                                                                        \
        for (j = 0; j < nops; j++) {                                                                    \
            op = (int) (ops[j] & 3);                                                                    \
            t  = ops[j] >> 2;                                                                           \
            for (k = 0; k < t; k++) {                                                                   \
                if (op == 0) {                                                                          \
                    gb  = strand ? Comp[gbuf[gp]] : gbuf[gp];                                           \
                    lb  = Lseq[lp];                                                                     \
                    cop = (gb == lb && gb < 4) ? '=' : 'X';                                             \
                    gp += strand ? -1 : 1;                                                              \
                    lp += 1;                                                                            \
                } else if (op == 1) {                                                                   \
                    cop = 'I';                                                                          \
                    gp += strand ? -1 : 1;                                                              \
                } else {                                                                                \
                    cop = 'D';                                                                          \
                    lp += 1;                                                                            \
                }                                                                                       \
                if (cop != rop && run > 0) {                                                            \
                    if (cgcap - cgn < 32) {                                                             \
                        cgcap = 2 * cgcap + 4096;                                                       \
                        cg    = Realloc(cg, cgcap, "cigar");                                            \
                    }                                                                                   \
                    cgn += sprintf(cg + cgn, "%lld%c", (long long) run, rop);                           \
                    run  = 0;                                                                           \
                }                                                                                       \
                rop  = cop;                                                                             \
                run += 1;                                                                               \
            }                                                                                           \
        }                                                                                               \
        if (cgcap - cgn < 32) {                                                                         \
            cgcap = 2 * cgcap + 4096;                                                                   \
            cg    = Realloc(cg, cgcap, "cigar");                                                        \
        }                                                                                               \
        if (run > 0)                                                                                    \
            cgn += sprintf(cg + cgn, "%lld%c", (long long) run, rop);                                   \
        cg[cgn] = 0;                                                                                    \
        fprintf(out, "\tcg:Z:%s", cg);                                                                  \
    } while (0)

    ngen = -1;
    while (oneReadLine(of)) {
        switch (of->lineType) {
        case 'S':
            FLUSH_HIT
            add_name(&Gn, &NG, &GCap, oneString(of), oneLen(of));
            last = 'S';
            break;
        case 'Q':
            FLUSH_HIT
            add_name(&Ln, &NL, &LCap, oneString(of), oneLen(of));
            last = 'Q';
            break;
        case 'L':
            if (last == 'S')
                Gn[NG - 1].len = oneInt(of, 0);
            else if (last == 'Q')
                Ln[NL - 1].len = oneInt(of, 0);
            break;
        case 'A':
            FLUSH_HIT
            if (ngen < 0)                       //  genome sequences: those before the decoy windows
                for (ngen = 0; ngen < NG && strncmp(Gn[ngen].name, "decoy:", 6) != 0; ngen++)
                    ;
            if (oneInt(of, 0) >= ngen)          //  decoy windows come last: done
                goto done;
            if (cigar && G.scf == NULL) {          //  first hit: load the sequences
                k = (int) strlen(gpath);
                if (k > 5 && strcmp(gpath + k - 5, ".1gdb") == 0)
                    c = gdb_open(&G, gpath);
                else {
                    c = gdb_from_fasta(&G, gpath, tmp);
                }
                if (c != 0 || read_library(lpath) != 0)
                    return 1;
                if (G.nscaff != ngen) {
                    fprintf(stderr, "[E::%s] %s has %d sequences, the .1tea %d\n", __func__, gpath, G.nscaff, ngen);
                    return 1;
                }
            }
            for (k = 0; k < 6; k++)
                a[k] = oneInt(of, k);
            strand = 0;
            nops   = 0;
            have   = 1;
            last   = 'A';
            break;
        case 'R':
            strand = 1;
            break;
        case 'X':
            score = oneInt(of, 0);
            break;
        case 'N':
            mat = oneInt(of, 0);
            mis = oneInt(of, 1);
            ins = oneInt(of, 2);
            del = oneInt(of, 3);
            break;
        case 'G':
            nops = oneLen(of);
            if (nops > opcap) {
                opcap = 2 * nops + 256;
                ops   = Realloc(ops, sizeof(int64) * opcap, "ops");
            }
            memcpy(ops, oneIntList(of), sizeof(int64) * nops);
            break;
        case 'W':
            cover = oneInt(of, 0);
            break;
        default:
            break;
        }
    }
done:
    FLUSH_HIT
    oneFileClose(of);
    oneSchemaDestroy(schema);
    if (G.scf != NULL)
        gdb_close(&G);
    if (out != stdout)
        fclose(out);
    else
        fflush(out);
    return 0;
}

typedef struct {
    char  *name;
    int64  b, e;
} Iv;

static int iv_cmp(const void *x, const void *y)
{
    const Iv *a = (const Iv *) x, *b = (const Iv *) y;
    int       c;

    if (a->name != b->name && (c = strcmp(a->name, b->name)) != 0)
        return c;
    return (a->b > b->b) - (a->b < b->b);
}

//  intervals of a BED file (0-based, half-open), sorted by sequence and start

//  a plain or gzipped file, "-" for stdin

static gzFile open_in(char *path)
{
    gzFile fp;

    if ((fp = (strcmp(path, "-") == 0) ? gzdopen(fileno(stdin), "r") : gzopen(path, "r")) == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s\n", __func__, path);
        exit(1);
    }
    return fp;
}

//  the next line, whatever its length, without the line end; -1 at the end of the file

static int get_line(gzFile fp, char **line, int *lcap)
{
    int len;

    if (*lcap == 0) {
        *lcap = 1 << 16;
        *line = Malloc(*lcap, "line");
    }
    if (gzgets(fp, *line, *lcap) == NULL)
        return -1;
    len = (int) strlen(*line);
    while (len > 0 && (*line)[len - 1] != '\n' && !gzeof(fp)) {
        *lcap *= 2;
        *line  = Realloc(*line, *lcap, "line");
        if (gzgets(fp, *line + len, *lcap - len) == NULL)
            break;
        len += (int) strlen(*line + len);
    }
    while (len > 0 && ((*line)[len - 1] == '\n' || (*line)[len - 1] == '\r'))
        (*line)[--len] = 0;
    return len;
}

static Iv *read_bed(char *path, int64 *niv)
{
    gzFile fp;
    Iv    *iv;
    char  *line, *f[3], *p, *last, *end;
    int64  n, cap, b, e, ln;
    int    lcap, k;

    fp   = open_in(path);
    line = NULL;
    lcap = 0;
    iv   = NULL;
    n = cap = ln = 0;
    last = NULL;
    while (get_line(fp, &line, &lcap) >= 0) {
        ln += 1;
        if (line[0] == '#' || line[0] == 0 || strncmp(line, "track", 5) == 0 || strncmp(line, "browser", 7) == 0)
            continue;
        p = line;
        for (k = 0; k < 3; k++) {
            f[k] = p;
            while (*p != '\t' && *p != '\n' && *p != '\r' && *p != 0)
                p += 1;
            if (k < 2 && *p != '\t')
                break;
            if (k < 2)
                *p++ = 0;
            else
                *p = 0;
        }
        if (k < 3) {
            fprintf(stderr, "[E::%s] %s line %lld: fewer than 3 tab-separated columns\n", __func__, path, (long long) ln);
            exit(1);
        }
        b = strtoll(f[1], &end, 10);
        if (end == f[1] || *end != 0 || b < 0) goto bad;
        e = strtoll(f[2], &end, 10);
        if (end == f[2] || *end != 0 || e < b) goto bad;
        if (e == b)
            continue;
        if (n == cap) {
            cap = cap ? 2 * cap : 1 << 16;
            iv  = Realloc(iv, sizeof(Iv) * cap, "intervals");
        }
        if (last == NULL || strcmp(last, f[0]) != 0)
            last = Strdup(f[0], "sequence name");
        iv[n].name = last;
        iv[n].b    = b;
        iv[n].e    = e;
        n += 1;
    }
    gzclose(fp);
    free(line);
    qsort(iv, n, sizeof(Iv), iv_cmp);
    *niv = n;
    return iv;

bad:
    fprintf(stderr, "[E::%s] %s line %lld: bad start or end\n", __func__, path, (long long) ln);
    exit(1);
}

static void mask_usage(FILE *fp, int status)
{
    fprintf(fp, "Usage: TEkit mask [options] <genome.fa[.gz]> <regions.bed[.gz]>\n");
    fprintf(fp, "Options:\n");
    fprintf(fp, "    -X           hard-mask; replace masked bases with 'N'\n");
    fprintf(fp, "    -k           keep the FASTA's own lower case outside the regions\n");
    fprintf(fp, "    -l INT       line width, 0 for one line per sequence [60]\n");
    fprintf(fp, "    -o FILE      output file [stdout]\n");
    exit(status);
}

static int tk_mask(int argc, char *argv[])
{
    ketopt_t o = KETOPT_INIT;
    gzFile   fp;
    FILE    *out;
    Iv      *iv;
    uint8   *seen, *buf;
    char    *obuf, *opath, *nm;
    int      c, hard, keep, width, inhead, inname, bol, nlen, ncap;
    int64    niv, k, hi, cur, i, col, nseq, nbase, nmask, nmiss, nout, x, len, olen, ocap, lo, mid;

    hard  = keep = 0;
    width = 60;
    opath = NULL;
    while ((c = ketopt(&o, argc, argv, 1, "hXkl:o:", NULL)) >= 0) {
        if (c == 'h') mask_usage(stdout, 0);
        else if (c == 'X') hard  = 1;
        else if (c == 'k') keep  = 1;
        else if (c == 'l') width = atoi(o.arg);
        else if (c == 'o') opath = o.arg;
        else {
            fprintf(stderr, "[E::%s] unknown option or missing argument\n", __func__);
            return 1;
        }
    }
    if (argc - o.ind != 2)
        mask_usage(stderr, 1);
    if (width < 0) {
        fprintf(stderr, "[E::%s] -l must be >= 0\n", __func__);
        return 1;
    }

    iv   = read_bed(argv[o.ind + 1], &niv);
    seen = Calloc(niv + 1, 1, "seen");
    fp  = open_in(argv[o.ind]);
    out = stdout;
    if (opath != NULL && (out = fopen(opath, "w")) == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, opath);
        return 1;
    }

    buf  = Malloc(1 << 20, "buffer");
    ocap = 1 << 20;
    obuf = Malloc(ocap + 2, "buffer");
    ncap = 256;
    nm   = Malloc(ncap, "name");
    olen = 0;
    k = hi = cur = i = col = 0;
    nseq = nbase = nmask = nout = 0;
    inhead = inname = nlen = 0;
    bol = 1;
#define PUT(ch) do { obuf[olen++] = (ch); if (olen >= ocap) { fwrite(obuf, 1, olen, out); olen = 0; } } while (0)
    while ((len = gzread(fp, buf, 1 << 20)) > 0) {
        for (x = 0; x < len; x++) {
            c = buf[x];
            if (inhead) {
                PUT(c);
                if (inname) {
                    if (isspace(c)) {
                        inname = 0;
                        nm[nlen] = 0;
                    } else {
                        if (nlen + 1 >= ncap) {
                            ncap *= 2;
                            nm    = Realloc(nm, ncap, "name");
                        }
                        nm[nlen++] = (char) c;
                    }
                }
                if (c == '\n') {            //  find this sequence's intervals
                    inhead = 0;
                    bol    = 1;
                    nm[nlen] = 0;
                    lo = 0;
                    hi = niv;
                    while (lo < hi) {
                        mid = (lo + hi) / 2;
                        if (strcmp(iv[mid].name, nm) < 0) lo = mid + 1;
                        else hi = mid;
                    }
                    k = lo;
                    for (hi = k; hi < niv && strcmp(iv[hi].name, nm) == 0; hi++)
                        ;
                    if (hi > k)
                        seen[k] = 1;
                    cur = i = col = 0;
                }
                continue;
            }
            if (c == '>' && bol) {
                if (col > 0)
                    PUT('\n');
                nseq  += 1;
                inhead = inname = 1;
                nlen   = 0;
                PUT(c);
                continue;
            }
            bol = (c == '\n');
            if (isspace(c))
                continue;
            while (k < hi && iv[k].b <= i) {
                if (iv[k].e > cur)
                    cur = iv[k].e;
                k += 1;
            }
            if (i < cur) {
                c = hard ? 'N' : tolower(c);
                nmask += 1;
            } else if (!keep)
                c = toupper(c);
            PUT(c);
            i     += 1;
            nbase += 1;
            if (++col == width) {
                PUT('\n');
                col = 0;
            }
        }
    }
    if (inhead && !inname)
        PUT('\n');
    else if (col > 0)
        PUT('\n');
#undef PUT
    fwrite(obuf, 1, olen, out);
    gzclose(fp);

    for (x = 0, nmiss = 0; x < niv; x = hi) {
        for (hi = x + 1; hi < niv && (iv[hi].name == iv[x].name || strcmp(iv[hi].name, iv[x].name) == 0); hi++)
            ;
        if (!seen[x]) {
            nmiss += 1;
            nout  += hi - x;
        }
    }
    if (nmiss > 0)
        fprintf(stderr, "[W::%s] %lld intervals on %lld sequences not in the FASTA were ignored\n",
                __func__, (long long) nout, (long long) nmiss);
    fprintf(stderr, "[M::%s] %lld sequences, %lld bp, %lld bp masked (%.2f%%)\n", __func__, (long long) nseq,
            (long long) nbase, (long long) nmask, 100. * nmask / (nbase > 0 ? nbase : 1));
    if (out != stdout)
        fclose(out);
    else
        fflush(out);
    free(buf);
    free(obuf);
    free(nm);
    free(seen);
    free(iv);
    return 0;
}

//  strings kept once each, by index

typedef struct {
    char  **s;
    int64   n, cap;
    int64  *h;                          //  open addressing: index + 1, 0 empty
    int64   hcap;
} Dict;

static uint64 str_hash(const char *s)
{
    uint64 h = 14695981039346656037ULL;

    while (*s)
        h = (h ^ (uint8) *s++) * 1099511628211ULL;
    return h;
}

static int64 dict_put(Dict *d, const char *s)
{
    int64 j, k, *old, ocap;

    if (2 * (d->n + 1) > d->hcap) {
        old    = d->h;
        ocap   = d->hcap;
        d->hcap = d->hcap ? 2 * d->hcap : 1024;
        d->h    = Calloc(d->hcap, sizeof(int64), "dictionary");
        for (k = 0; k < ocap; k++)
            if (old[k]) {
                for (j = str_hash(d->s[old[k] - 1]) & (d->hcap - 1); d->h[j]; j = (j + 1) & (d->hcap - 1))
                    ;
                d->h[j] = old[k];
            }
        free(old);
    }
    for (j = str_hash(s) & (d->hcap - 1); d->h[j]; j = (j + 1) & (d->hcap - 1))
        if (strcmp(d->s[d->h[j] - 1], s) == 0)
            return d->h[j] - 1;
    if (d->n == d->cap) {
        d->cap = d->cap ? 2 * d->cap : 1024;
        d->s   = Realloc(d->s, sizeof(char *) * d->cap, "dictionary");
    }
    d->s[d->n] = Strdup(s, "dictionary");
    d->h[j]    = d->n + 1;
    return d->n++;
}

typedef struct {
    int64  seq, b, e, fam, cls;
    int64  id, par;                     //  .out: element ID; GFF3: ID= and Parent= (-1 none)
    double score;
    char   strand;
    int    kid;                         //  GFF3: a parent of other features
} Rec;

static Dict   Seqs, Words;
static Rec   *R;
static int64  NR, RCap;

static Rec *new_rec(void)
{
    if (NR == RCap) {
        RCap = RCap ? 2 * RCap : 1 << 16;
        R    = Realloc(R, sizeof(Rec) * RCap, "records");
    }
    return R + NR++;
}

//  a RepeatMasker .out line: score div del ins seq begin end (left) strand family class ...  ID

static int out_line(char *line)
{
    char *t[16], *p, *end;
    int   n;
    Rec  *r;

    for (n = 0, p = strtok(line, " \t"); p != NULL && n < 16; p = strtok(NULL, " \t"))
        t[n++] = p;
    if (n < 15)
        return n == 0 || strtod(t[0], &end) == 0 || *end != 0 ? 0 : -1;
    strtod(t[0], &end);
    if (*end != 0)                      //  a header line
        return 0;
    r = new_rec();
    r->seq    = dict_put(&Seqs, t[4]);
    r->b      = strtoll(t[5], NULL, 10) - 1;
    r->e      = strtoll(t[6], NULL, 10);
    r->strand = (t[8][0] == 'C' || t[8][0] == '-') ? '-' : '+';
    r->fam    = dict_put(&Words, t[9]);
    r->cls    = dict_put(&Words, t[10]);
    r->score  = atof(t[0]);
    r->id     = strtoll(t[14], NULL, 10);
    r->par    = -1;
    r->kid    = 0;
    return (r->b < 0 || r->e <= r->b) ? -1 : 1;
}

//  value of key k in GFF3 attributes a (%XX decoded, up to ';', ',' for Parent), into v

static int gff_attr(char *a, const char *k, char *v, int lim)
{
    int   n, kl, c;
    char *p;

    kl = (int) strlen(k);
    for (p = a; p != NULL && *p; p = strchr(p, ';'), p = p ? p + 1 : NULL) {
        while (*p == ' ')
            p += 1;
        if (strncmp(p, k, kl) != 0 || p[kl] != '=')
            continue;
        for (p += kl + 1, n = 0; *p && *p != ';' && n < lim - 1; p++) {
            c = (unsigned char) *p;
            if (c == ',' && k[0] == 'P')
                break;
            if (c == '%' && isxdigit((unsigned char) p[1]) && isxdigit((unsigned char) p[2])) {
                sscanf(p + 1, "%2x", &c);
                p += 2;
            }
            v[n++] = (char) c;
        }
        v[n] = 0;
        return 1;
    }
    return 0;
}

static int gff_line(char *line, char *v, int lim)
{
    char *t[9], *p;
    int   n;
    Rec  *r;

    for (n = 0, p = line; n < 9; n++) {
        t[n] = p;
        if ((p = strchr(p, '\t')) == NULL)
            break;
        *p++ = 0;
    }
    if (n < 8)
        return -1;
    r = new_rec();
    r->seq    = dict_put(&Seqs, t[0]);
    r->b      = strtoll(t[3], NULL, 10) - 1;
    r->e      = strtoll(t[4], NULL, 10);
    r->score  = (t[5][0] == '.') ? 0 : atof(t[5]);
    r->strand = (t[6][0] == '+' || t[6][0] == '-') ? t[6][0] : '.';
    r->kid    = 0;
    r->id  = gff_attr(t[8], "ID", v, lim) ? dict_put(&Words, v) : -1;
    r->par = gff_attr(t[8], "Parent", v, lim) ? dict_put(&Words, v) : -1;
    if (gff_attr(t[8], "Name", v, lim) || gff_attr(t[8], "Target", v, lim) || gff_attr(t[8], "ID", v, lim)) {
        v[strcspn(v, " ")] = 0;
        r->fam = dict_put(&Words, v);
    } else
        r->fam = dict_put(&Words, t[2]);
    r->cls = dict_put(&Words, gff_attr(t[8], "class", v, lim) ? v : "");
    return (r->b < 0 || r->e <= r->b) ? -1 : 1;
}

static int rec_elem_cmp(const void *x, const void *y)
{
    const Rec *a = (const Rec *) x, *b = (const Rec *) y;

    if (a->seq != b->seq) return (a->seq > b->seq) - (a->seq < b->seq);
    if (a->id != b->id)   return (a->id > b->id) - (a->id < b->id);
    return (a->b > b->b) - (a->b < b->b);
}

static int rec_pos_cmp(const void *x, const void *y)
{
    const Rec *a = (const Rec *) x, *b = (const Rec *) y;

    if (a->seq != b->seq) return (a->seq > b->seq) - (a->seq < b->seq);
    if (a->b != b->b)     return (a->b > b->b) - (a->b < b->b);
    return (a->e > b->e) - (a->e < b->e);
}

//  class c is in the comma-separated list l, itself or by its top level (before '/')

static int in_list(const char *c, char *l)
{
    char *p, *q;
    int   n;

    for (p = l; *p; p = q + (*q == ',')) {
        q = strchr(p, ',');
        if (q == NULL)
            q = p + strlen(p);
        n = (int) (q - p);
        if (n > 0 && strncmp(c, p, n) == 0 && (c[n] == 0 || c[n] == '/'))
            return 1;
    }
    return 0;
}

//  RepeatMasker's class colours, as tenote (-r)

static const char *TeCol[][2] = {
    {"Unknown", "999999"}, {"Other", "4D4D4D"}, {"DNA/Academ", "FF0000"}, {"DNA/CMC", "FF200B"},
    {"DNA/Crypton", "FF3115"}, {"DNA/Ginger", "FF3D1E"}, {"DNA/Harbinger", "FF4825"},
    {"DNA/hAT", "FF512D"}, {"DNA/Kolobok", "FF5A34"}, {"DNA/Maverick", "FF623B"}, {"DNA", "FF6A42"},
    {"DNA/Merlin", "FF7149"}, {"DNA/MULE", "FF7850"}, {"DNA/P", "FF7F57"}, {"DNA/PiggyBac", "FF865E"},
    {"DNA/Sola", "FF8D65"}, {"DNA/TcMar", "FF936C"}, {"DNA/Transib", "FF9972"}, {"DNA/Zator", "FF9F79"},
    {"DNA/Dada", "FFCFBC"}, {"RC/Helitron", "FF00FF"}, {"LTR/DIRS", "006400"}, {"LTR/Ngaro", "197214"},
    {"LTR/Pao", "2A8024"}, {"LTR/Copia", "3A8F33"}, {"LTR/Gypsy", "489E42"}, {"LTR/ERVL", "57AE51"},
    {"LTR", "65BD61"}, {"LTR/ERV1", "73CD70"}, {"LTR/ERV", "81DD80"}, {"LTR/ERVK", "90ED90"},
    {"LINE/L1", "00008B"}, {"LINE", "251792"}, {"LINE/RTE", "38299A"}, {"LINE/CR1", "483AA2"},
    {"LINE/Rex-Babar", "554BAA"}, {"LINE/L2", "625CB1"}, {"LINE/Proto2", "6E6DB9"},
    {"LINE/LOA", "797EC0"}, {"LINE/R1", "848FC8"}, {"LINE/Jockey-I", "8FA1CF"},
    {"LINE/Dong-R4", "99B3D7"}, {"LINE/R2", "A3C5DE"}, {"LINE/CRE", "C1D9FF"}, {"PLE", "ACD8E5"},
    {"Retroposon/SVA", "FF4D4D"}, {"SINE", "9F1FF0"}, {"SINE/5S", "A637F1"}, {"SINE/7SL", "AD49F2"},
    {"SINE/Alu", "B358F3"}, {"SINE/tRNA", "B966F4"}, {"SINE/tRNA-Alu", "BF74F4"},
    {"SINE/tRNA-RTE", "C481F5"}, {"SINE/RTE", "C98EF6"}, {"SINE/Deu", "CE9BF7"},
    {"SINE/tRNA-V", "D3A7F7"}, {"SINE/MIR", "D7B4F8"}, {"SINE/U", "DFCDF9"},
    {"SINE/tRNA-7SL", "E2D9F9"}, {"SINE/tRNA-CR1", "E5E5F9"}, {"LTR/Ty3", "489E42"},
    {"LTR/Bel-Pao", "2A8024"}, {"RC", "FF00FF"}, {"Retroposon", "FF4D4D"}, {"Satellite", "CCCC52"},
    {"Simple_repeat", "FFFF66"}, {"Low_complexity", "666629"}, {"rRNA", "99993D"},
    {"tRNA", "99993D"}, {"snRNA", "99993D"}, {"scRNA", "99993D"} };
#define NTECOL ((int) (sizeof(TeCol) / sizeof(TeCol[0])))

//  class colour: the class, else its top level (before '/'), else Other

static void te_rgb(const char *cls, int *rgb)
{
    const char *hex;
    int         k, l;

    hex = NULL;
    for (k = 0; k < NTECOL && hex == NULL; k++)
        if (strcmp(TeCol[k][0], cls) == 0)
            hex = TeCol[k][1];
    l = (int) strcspn(cls, "/");
    for (k = 0; k < NTECOL && hex == NULL; k++)
        if ((int) strlen(TeCol[k][0]) == l && strncmp(TeCol[k][0], cls, l) == 0)
            hex = TeCol[k][1];
    if (hex == NULL)
        hex = TeCol[1][1];
    for (k = 0; k < 3; k++)
        sscanf(hex + 2 * k, "%2x", (unsigned *) rgb + k);
}

static void bed_usage(FILE *fp, int status)
{
    fprintf(fp, "Usage: TEkit bed [options] <annotation>\n");
    fprintf(fp, "Options:\n");
    fprintf(fp, "    -F STR       specify input format instead of automatic detection, 'out' or 'gff'\n");
    fprintf(fp, "    -E           output one interval per element, .out ID or gff3 top-level feature\n");
    fprintf(fp, "    -n STR       name format: 'both' (family#class), 'family' or 'class' [both]\n");
    fprintf(fp, "    -r           BED9 format coloured by class with a track line\n");
    fprintf(fp, "    -c LIST      keep only these classes, comma-separated; top level class names allowed\n");
    fprintf(fp, "    -C LIST      drop these classes, comma-separated; top level class names allowed\n");
    fprintf(fp, "    -o FILE      output file [stdout]\n");
    exit(status);
}

static int tk_bed(int argc, char *argv[])
{
    ketopt_t o = KETOPT_INIT;
    gzFile   fp;
    FILE    *out;
    Rec     *r, *q;
    char    *line, *opath, *keep, *drop, *fmt, *nm, *v, *fam, *cls;
    int      c, lcap, isgff, elem, rgb, col[3], ret, *par;
    int64    ln, i, j, n, nout;

    fmt   = NULL;
    elem  = rgb = 0;
    nm    = "both";
    keep  = drop = opath = NULL;
    while ((c = ketopt(&o, argc, argv, 1, "hF:Ern:c:C:o:", NULL)) >= 0) {
        if (c == 'h') bed_usage(stdout, 0);
        else if (c == 'F') fmt   = o.arg;
        else if (c == 'E') elem  = 1;
        else if (c == 'r') rgb   = 1;
        else if (c == 'n') nm    = o.arg;
        else if (c == 'c') keep  = o.arg;
        else if (c == 'C') drop  = o.arg;
        else if (c == 'o') opath = o.arg;
        else {
            fprintf(stderr, "[E::%s] unknown option or missing argument\n", __func__);
            return 1;
        }
    }
    if (argc - o.ind != 1)
        bed_usage(stderr, 1);
    if (fmt != NULL && strcmp(fmt, "out") != 0 && strcmp(fmt, "gff") != 0) {
        fprintf(stderr, "[E::%s] -F must be out or gff\n", __func__);
        return 1;
    }
    if (strcmp(nm, "both") != 0 && strcmp(nm, "family") != 0 && strcmp(nm, "class") != 0) {
        fprintf(stderr, "[E::%s] -n must be both, family or class\n", __func__);
        return 1;
    }

    fp    = open_in(argv[o.ind]);
    line  = NULL;
    lcap  = 0;
    isgff = (fmt == NULL) ? -1 : (fmt[0] == 'g');
    v     = Malloc(65536, "attribute");
    ln    = 0;
    while (get_line(fp, &line, &lcap) >= 0) {
        ln += 1;
        if (line[0] == 0)
            continue;
        if (isgff < 0) {
            if (strncmp(line, "##gff-version", 13) == 0)
                isgff = 1;
            else if (line[0] == '#')
                continue;
            else {
                for (n = 0, i = 0; line[i]; i++)
                    n += (line[i] == '\t');
                isgff = (n >= 8);
            }
        }
        if (isgff) {
            if (strncmp(line, "##FASTA", 7) == 0)
                break;
            if (line[0] == '#')
                continue;
            ret = gff_line(line, v, 65536);
        } else
            ret = out_line(line);
        if (ret < 0) {
            fprintf(stderr, "[E::%s] %s line %lld: not a %s line\n", __func__, argv[o.ind], (long long) ln,
                    isgff ? "GFF3" : "RepeatMasker .out");
            return 1;
        }
    }
    gzclose(fp);
    free(line);
    free(v);

    if (isgff == 1) {                   //  mark parents; -E keeps the top level, else the leaves
        par = Calloc(Words.n + 1, sizeof(int), "parents");
        for (i = 0; i < NR; i++)
            if (R[i].par >= 0)
                par[R[i].par] = 1;
        for (i = 0; i < NR; i++)        //  record of each parent ID, + 1
            if (R[i].id >= 0 && par[R[i].id])
                par[R[i].id] = (int) (i + 1) + 1;
        for (i = 0; i < NR; i++)        //  a child without a class takes its parent's
            if (R[i].par >= 0 && Words.s[R[i].cls][0] == 0 && par[R[i].par] > 1)
                R[i].cls = R[par[R[i].par] - 2].cls;
        for (i = 0, n = 0; i < NR; i++) {
            R[i].kid = (R[i].id >= 0 && par[R[i].id]);
            if (elem ? (R[i].par < 0) : !R[i].kid)
                R[n++] = R[i];
        }
        NR = n;
        free(par);
    } else if (elem && NR > 0) {        //  fragments of an ID to one span
        qsort(R, NR, sizeof(Rec), rec_elem_cmp);
        for (i = 0, n = 0; i < NR; i = j) {
            q = R + n++;
            *q = R[i];
            for (j = i + 1; j < NR && R[j].seq == R[i].seq && R[j].id == R[i].id; j++) {
                if (R[j].e > q->e)
                    q->e = R[j].e;
                if (R[j].strand != q->strand)
                    q->strand = '.';
                q->score += R[j].score;
            }
        }
        NR = n;
        qsort(R, NR, sizeof(Rec), rec_pos_cmp);
    }

    out = stdout;
    if (opath != NULL && (out = fopen(opath, "w")) == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, opath);
        return 1;
    }
    if (rgb)
        fprintf(out, "track name=\"TE\" description=\"TEs coloured by class\" itemRgb=\"On\"\n");
    for (i = 0, nout = 0; i < NR; i++) {
        r   = R + i;
        fam = Words.s[r->fam];
        cls = Words.s[r->cls];
        if ((keep != NULL && !in_list(cls, keep)) || (drop != NULL && in_list(cls, drop)))
            continue;
        fprintf(out, "%s\t%lld\t%lld\t", Seqs.s[r->seq], (long long) r->b, (long long) r->e);
        if (nm[0] == 'f' || (nm[0] == 'b' && cls[0] == 0))
            fputs(fam, out);
        else if (nm[0] == 'c')
            fputs(cls[0] ? cls : "Unknown", out);
        else
            fprintf(out, "%s#%s", fam, cls);
        fprintf(out, "\t%.0f\t%c", r->score, r->strand);
        if (rgb) {
            te_rgb(cls[0] ? cls : "Unknown", col);
            fprintf(out, "\t%lld\t%lld\t%d,%d,%d", (long long) r->b, (long long) r->e, col[0], col[1], col[2]);
        }
        fputc('\n', out);
        nout += 1;
    }
    fprintf(stderr, "[M::%s] %lld %s written\n", __func__, (long long) nout, elem ? "elements" : "fragments");
    if (out != stdout)
        fclose(out);
    else
        fflush(out);
    for (i = 0; i < Seqs.n; i++)
        free(Seqs.s[i]);
    for (i = 0; i < Words.n; i++)
        free(Words.s[i]);
    free(Seqs.s); free(Seqs.h); free(Words.s); free(Words.h); free(R);
    return 0;
}

static int usage(FILE *fp, int status)
{
    fprintf(fp, "\n");
    fprintf(fp, "Usage:   TEkit <command> <arguments>\n");
    fprintf(fp, "Version: %s\n\n", TEKIT_VERSION);
    fprintf(fp, "Command: paf     convert a .1tea to PAF\n");
    fprintf(fp, "         bed     convert a RepeatMasker .out or GFF3 to BED\n");
    fprintf(fp, "         mask    mask a FASTA at the intervals of a BED file\n");
    fprintf(fp, "\n");
    return status;
}

int main(int argc, char *argv[])
{
    int i, ret;

    if (argc == 1)
        return usage(stderr, 1);
    sys_init();
    if (strcmp(argv[1], "paf") == 0) ret = tk_paf(argc - 1, argv + 1);
    else if (strcmp(argv[1], "bed") == 0) ret = tk_bed(argc - 1, argv + 1);
    else if (strcmp(argv[1], "mask") == 0) ret = tk_mask(argc - 1, argv + 1);
    else if (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) return usage(stdout, 0);
    else if (strcmp(argv[1], "-V") == 0 || strcmp(argv[1], "--version") == 0) {
        printf("%s\n", TEKIT_VERSION);
        return 0;
    } else {
        fprintf(stderr, "[E::%s] unrecognized command '%s'\n", __func__, argv[1]);
        return 1;
    }
    if (ret == 0) {
        fprintf(stderr, "[M::%s] Version: %s\n", __func__, TEKIT_VERSION);
        fprintf(stderr, "[M::%s] CMD:", __func__);
        for (i = 0; i < argc; i++)
            fprintf(stderr, " %s", argv[i]);
        fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__,
                realtime() - realtime0, cputime(), peakrss() / 1073741824.0);
    }
    return ret;
}
