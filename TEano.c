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
 * 07/12/26 - Chenxi Zhou: Created                                               *
 *********************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>
#include <math.h>

#include <pthread.h>

#include "misc.h"
#include "gdb.h"
#include "ONElib.h"
#include "ketopt.h"

#define TEANO_VERSION "0.2"

static int    MIN_SCORE = 40;       //  -s: min score of a TE fragment
static double MASKLEVEL = 0.80;     //  -m: drop a hit with this fraction already claimed
static int    MIN_FRAG  = 10;       //  a TE fragment is at least this long
static int    MATCH, MISMATCH, GAP_OPEN, GAP_EXT;    //  TEaln's scoring (the .1tea's K line)
static FILE  *GffF;                 //  -G
static int    NTHREADS  = 4;        //  -T

#define TLS _Thread_local           //  per-thread work state (see Windows and threads)
#define WIN (1 << 21)               //  window length (see Windows and threads)
static int    VERBOSE   = 0;

static uint8 Code[256];
static const uint8 Comp[5] = { 3, 2, 1, 0, 4 };

typedef struct {
    char  *name;
    int64  len;
} Name;

static Name  *Gn, *Ln;
static int    NG, NL, GCap, LCap;
static uint8 *Lseq;                 //  library bases, consensus k at Loff[k]
static int64 *Loff;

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

static int name_cmp_idx(const void *x, const void *y, Name *a)
{
    return strcmp(a[*(const int *) x].name, a[*(const int *) y].name);
}

static Name *SortBase;

static int sort_cmp(const void *x, const void *y)
{
    return name_cmp_idx(x, y, SortBase);
}

//  index of name s (cut at white space) among a[0..n), through idx sorted by name; -1 if none

static int find_name(Name *a, int *idx, int n, char *s)
{
    int lo, hi, k, c;

    lo = 0;
    hi = n - 1;
    while (lo <= hi) {
        k = (lo + hi) / 2;
        c = strcmp(s, a[idx[k]].name);
        if (c == 0)
            return idx[k];
        if (c < 0)
            hi = k - 1;
        else
            lo = k + 1;
    }
    return -1;
}

//  Library FASTA -> bases in the order of the .1tea's consensus (matched by name)

static int read_library(char *path)
{
    gzFile  f;
    char   *line;
    int     cap, n, cur, *idx;
    int64   tot, m, i, k;

    f = (strcmp(path, "-") == 0) ? gzdopen(fileno(stdin), "r") : gzopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s\n", __func__, path);
        return 1;
    }
    tot = 0;
    for (k = 0; k < NL; k++)
        tot += Ln[k].len;
    Lseq = Calloc(tot + 1, 1, "library");
    Loff = Malloc(sizeof(int64) * (NL + 1), "library");
    m = 0;
    for (k = 0; k < NL; k++) {
        Loff[k] = m;
        m += Ln[k].len;
    }
    Loff[NL] = m;
    idx = Malloc(sizeof(int) * NL, "library");
    for (k = 0; k < NL; k++)
        idx[k] = (int) k;
    SortBase = Ln;
    qsort(idx, NL, sizeof(int), sort_cmp);
    cap  = 1 << 20;
    line = Malloc(cap, "line");
    cur  = -1;
    m    = 0;
    while (gzgets(f, line, cap) != NULL) {
        n = (int) strlen(line);
        while (n == cap - 1 && line[n - 1] != '\n') {
            cap *= 2;
            line = Realloc(line, cap, "line");
            if (gzgets(f, line + n, cap - n) == NULL)
                break;
            n += (int) strlen(line + n);
        }
        if (line[0] == '>') {
            for (i = 1; line[i] && !isspace((unsigned char) line[i]); i++)
                ;
            line[i] = 0;
            cur = find_name(Ln, idx, NL, line + 1);
            m   = 0;
            continue;
        }
        if (cur < 0)
            continue;
        for (i = 0; i < n; i++) {
            if (isspace((unsigned char) line[i]))
                continue;
            if (m < Ln[cur].len)
                Lseq[Loff[cur] + m] = Code[(uint8) line[i]];
            m += 1;
        }
    }
    gzclose(f);
    free(line);
    free(idx);
    return 0;
}

typedef struct {
    int64  gb, ge, lb, le;
    int    lib, strand, score;
    int64  op0;                           //  its ops at Ops[op0 .. op0 + nops)
    int    nops;
} Hit;

static TLS Hit   *H;    static TLS int64 NH, HCap;
static TLS int64 *Ops;  static TLS int64 NOps, OCap;

typedef struct {
    int64  gb, ge;                  //  genome [gb, ge)
    int64  lb, le, llen;            //  consensus [lb, le) of length llen
    int    strand, score, star;
    double div, del, ins;
    int    lib;                     //  consensus
    int64  id;                      //  element ID (RepeatMasker's last column)
} Piece;

static TLS Piece *P;    static TLS int64 NP, PCap;
static TLS uint8 *Seq, *Own, *Pbuf;  static TLS int64 SeqCap;

static Piece *new_piece(void)
{
    if (NP >= PCap) {
        PCap = 2 * PCap + 4096;
        P    = Realloc(P, sizeof(Piece) * PCap, "pieces");
    }
    memset(P + NP, 0, sizeof(Piece));
    return P + NP++;
}

static int hit_cmp(const void *x, const void *y)
{
    const Hit *a = H + *(const int64 *) x, *b = H + *(const int64 *) y;

    if (a->score != b->score)
        return b->score - a->score;
    if (a->ge - a->gb != b->ge - b->gb)
        return (b->ge - b->gb) > (a->ge - a->gb) ? 1 : -1;
    return a->gb < b->gb ? -1 : (a->gb > b->gb);
}

static int piece_cmp(const void *x, const void *y)
{
    const Piece *a = x, *b = y;

    if (a->gb != b->gb)
        return a->gb < b->gb ? -1 : 1;
    return a->ge < b->ge ? -1 : (a->ge > b->ge);
}

// Trim hit h to genome [rb, re) by walking its ops; sets the piece's repeat span, counts and score

static int trim_hit(Hit *h, uint8 *seq, int64 rb, int64 re, Piece *p)
{
    int64  j, t, k, g, l, gp, lb, le, mat, mis, ins, del, opens, ing;
    int    op, inside, prev;
    uint8  gbase, lbase;
    uint8 *L;

    L   = Lseq + Loff[h->lib];
    g   = 0;                        //  bases of the hit's genome span consumed (in alignment order)
    l   = h->lb;
    lb  = le = -1;
    mat = mis = ins = del = opens = 0;
    prev = 0;
    ing  = h->ge - h->gb;
    for (j = 0; j < h->nops; j++) {
        op = (int) (Ops[h->op0 + j] & 3);
        t  = Ops[h->op0 + j] >> 2;
        for (k = 0; k < t; k++) {
            //  genome position of the next genome base: forward from gb, or backward from ge
            gp = h->strand ? h->ge - 1 - g : h->gb + g;
            if (op == 2)                //  deletion: inside if the flanking genome base is
                inside = (gp >= rb && gp < re) && g > 0 && g < ing;
            else
                inside = (gp >= rb && gp < re);
            if (inside) {
                if (lb < 0)
                    lb = l;
                if (op == 0) {
                    gbase = seq[gp];
                    if (h->strand)
                        gbase = Comp[gbase];
                    lbase = L[l];
                    if (gbase == lbase && gbase < 4)
                        mat += 1;
                    else
                        mis += 1;
                    le = l + 1;
                } else if (op == 1) {
                    ins += 1;
                    if (prev != 1)
                        opens += 1;
                } else {
                    del += 1;
                    if (prev != 2)
                        opens += 1;
                    le = l + 1;
                }
                prev = op;
            } else
                prev = 0;
            if (op != 2)
                g += 1;
            if (op != 1)
                l += 1;
        }
    }
    if (lb < 0 || mat + mis == 0)
        return 0;
    if (le < lb)
        le = lb;
    p->lb    = lb;
    p->le    = le;
    p->score = (int) (mat * MATCH - mis * MISMATCH - opens * GAP_OPEN - (ins + del) * GAP_EXT);
    p->div   = 100. * mis / (mat + mis);
    p->del   = 100. * del / (re - rb);
    p->ins   = 100. * ins / (re - rb);
    return 1;
}

typedef struct {
    char  *cls;
    int64  n, bp;
} Tbl;

static Tbl *Tb;  static int NTb, TbCap;

static void tbl_add(const char *cls, int64 bp)
{
    int k;

    for (k = 0; k < NTb; k++)
        if (strcmp(Tb[k].cls, cls) == 0)
            break;
    if (k == NTb) {
        if (NTb >= TbCap) {
            TbCap = 2 * TbCap + 64;
            Tb    = Realloc(Tb, sizeof(Tbl) * TbCap, "summary");
        }
        Tb[k].cls = Strdup(cls, "summary");
        Tb[k].n   = Tb[k].bp = 0;
        NTb += 1;
    }
    Tb[k].n  += 1;
    Tb[k].bp += bp;
}

static int tbl_cmp(const void *x, const void *y)
{
    return strcmp(((const Tbl *) x)->cls, ((const Tbl *) y)->cls);
}

static Gdb   *Gen;
static FILE  *OutF;
static int64  NextId = 1;
static int64  TotLen, TotMasked, TotN;

static void split_name(const char *full, char *name, int nmax, char *cls, int cmax, const char *dcls)
{
    const char *c;
    int         n;

    c = strchr(full, '#');
    n = c ? (int) (c - full) : (int) strlen(full);
    if (n >= nmax)
        n = nmax - 1;
    memcpy(name, full, n);
    name[n] = 0;
    if (c != NULL)
        snprintf(cls, cmax, "%s", c + 1);
    else
        snprintf(cls, cmax, "%s", dcls);
}

static void write_out(int s)
{
    int64   k, slen;
    Piece  *p;
    char    name[512], cls[256];

    slen = Gn[s].len;
    for (k = 0; k < NP; k++) {
        p = P + k;
        split_name(Ln[p->lib].name, name, sizeof(name), cls, sizeof(cls), "Unknown");
        if (p->strand == 0)
            fprintf(OutF, "%6d %5.1f %4.1f %4.1f  %-20s %10lld %10lld (%lld) + %-25s %-20s %7lld %7lld (%lld) %6lld%s\n",
                    p->score, p->div, p->del, p->ins, Gn[s].name, (long long) p->gb + 1, (long long) p->ge,
                    (long long) (slen - p->ge), name, cls, (long long) p->lb + 1, (long long) p->le,
                    (long long) (p->llen - p->le), (long long) p->id, p->star ? " *" : "");
        else
            fprintf(OutF, "%6d %5.1f %4.1f %4.1f  %-20s %10lld %10lld (%lld) C %-25s %-20s (%lld) %7lld %7lld %6lld%s\n",
                    p->score, p->div, p->del, p->ins, Gn[s].name, (long long) p->gb + 1, (long long) p->ge,
                    (long long) (slen - p->ge), name, cls, (long long) (p->llen - p->le), (long long) p->le,
                    (long long) p->lb + 1, (long long) p->id, p->star ? " *" : "");
        tbl_add(cls, p->ge - p->gb);
    }
}

static int64 *GOrd;  static int64 GCap2;

static int gff_cmp(const void *x, const void *y)
{
    const Piece *a = P + *(const int64 *) x, *b = P + *(const int64 *) y;

    if (a->id != b->id)
        return a->id < b->id ? -1 : 1;
    return a->gb < b->gb ? -1 : (a->gb > b->gb);
}

static void gff_attr(Piece *p, int parent)
{
    char        name[512], cls[256];

    split_name(Ln[p->lib].name, name, sizeof(name), cls, sizeof(cls), "Unknown");
    if (parent)
        fprintf(GffF, "Parent=te%lld;", (long long) p->id);
    else
        fprintf(GffF, "ID=te%lld;Name=%s;class=%s;", (long long) p->id, name, cls);
    fprintf(GffF, "Target=%s %lld %lld %c;perc_div=%.1f;perc_del=%.1f;perc_ins=%.1f\n", name,
            (long long) p->lb + 1, (long long) p->le, "+-"[p->strand], p->div, p->del, p->ins);
}

static void write_gff(int s)
{
    int64       k, j, i, sc, gb, ge;
    Piece      *p;
    int         st;
    char        name[512], cls[256];

    if (NP > GCap2) {
        GCap2 = 2 * NP;
        GOrd  = Realloc(GOrd, sizeof(int64) * GCap2, "gff");
    }
    for (k = 0; k < NP; k++)
        GOrd[k] = k;
    qsort(GOrd, NP, sizeof(int64), gff_cmp);
    for (k = 0; k < NP; k = j) {
        p = P + GOrd[k];
        for (j = k + 1; j < NP && P[GOrd[j]].id == p->id; j++)
            ;
        if (j == k + 1) {
            fprintf(GffF, "%s\tTEano\trepeat_region\t%lld\t%lld\t%d\t%c\t.\t", Gn[s].name,
                    (long long) p->gb + 1, (long long) p->ge, p->score, "+-"[p->strand]);
            gff_attr(p, 0);
            continue;
        }
        sc = 0;                         //  the element: span, summed score, strand, name
        gb = p->gb;
        ge = p->ge;
        st = p->strand;
        for (i = k; i < j; i++) {
            sc += P[GOrd[i]].score;
            if (P[GOrd[i]].ge > ge)
                ge = P[GOrd[i]].ge;
            if (P[GOrd[i]].strand != st)
                st = 2;
        }
        split_name(Ln[p->lib].name, name, sizeof(name), cls, sizeof(cls), "Unknown");
        fprintf(GffF, "%s\tTEano\trepeat_region\t%lld\t%lld\t%lld\t%c\t.\tID=te%lld;Name=%s;class=%s\n", Gn[s].name,
                (long long) gb + 1, (long long) ge, (long long) sc, "+-."[st], (long long) p->id, name, cls);
        for (i = k; i < j; i++) {
            p = P + GOrd[i];
            fprintf(GffF, "%s\tTEano\trepeat_fragment\t%lld\t%lld\t%d\t%c\t.\t", Gn[s].name,
                    (long long) p->gb + 1, (long long) p->ge, p->score, "+-"[p->strand]);
            gff_attr(p, 1);
        }
    }
}

static TLS int64 *Ord;  static TLS int64 OrdCap;

/***
  Joining fragments into elements.  A TE fragment may follow an earlier one (within
  JOIN_SPAN, JOIN_BACK fragments back) of the same consensus in the same orientation that
  comes before it there (overlap <= JOIN_OVL).  With u the unannotated bases between them on
  the genome and t the consensus bases between them, the link costs
           2 log2(1 + |t - u|) + JOIN_DIV |d1 - d2| + max(0, u - t) / JOIN_LIN 
  (d1, d2 the fragments' % divergence: a copy nested in an older copy of its own family is
  younger).  Unannotated bases matching a gap on the consensus are a stretch of the copy the
  hits missed; the others are an insertion the hits missed (often a TE of a family not in
  the library).  Links are taken cheapest first, each fragment getting at most one
  predecessor and one successor; links costing more than JOIN_MAX are not taken (so at
  most JOIN_MAX x JOIN_LIN unexplained bases).
**/

#define JOIN_SPAN  20000
#define JOIN_OVL   50
#define JOIN_BACK  64
#define JOIN_DIV   2.0
#define JOIN_MAX   40.0
#define JOIN_LIN   50.0

typedef struct {
    int64  a, b; //  pieces, a before b
    double cost;
} Link;

static TLS Link  *Lk;  static TLS int64 NLk, LkCap;
static TLS int64 *Par, *RootId, *Cum;  static TLS int64 ParCap;
static TLS uint8 *HasPred, *HasSucc;

static int64 uf_find(int64 x)
{
    while (Par[x] != x) {
        Par[x] = Par[Par[x]];
        x = Par[x];
    }
    return x;
}

static int link_cmp(const void *x, const void *y)
{
    const Link *a = x, *b = y;

    if (a->cost != b->cost)
        return a->cost < b->cost ? -1 : 1;
    if (a->b != b->b)
        return a->b < b->b ? -1 : 1;
    return a->a < b->a ? -1 : (a->a > b->a);
}

static void join_pieces(void)
{
    int64   k, j, i, u, t, x, ra, rb;
    Piece  *p, *q;
    double  c;

    if (NP + 1 > ParCap) {
        ParCap  = 2 * NP + 1;
        Par     = Realloc(Par, sizeof(int64) * ParCap, "elements");
        RootId  = Realloc(RootId, sizeof(int64) * ParCap, "elements");
        Cum     = Realloc(Cum, sizeof(int64) * ParCap, "elements");
        HasPred = Realloc(HasPred, ParCap, "elements");
        HasSucc = Realloc(HasSucc, ParCap, "elements");
    }
    Cum[0] = 0;                         //  pieces are disjoint and sorted: annotated bases
    for (k = 0; k < NP; k++) {          //  between pieces j < k are Cum[k] - Cum[j + 1]
        Par[k]     = k;
        RootId[k]  = -1;
        HasPred[k] = HasSucc[k] = 0;
        Cum[k + 1] = Cum[k] + P[k].ge - P[k].gb;
    }

    //  candidate links: fragments of the same consensus and strand, colinear on it

    NLk = 0;
    for (k = 0; k < NP; k++) {
        p = P + k;
        for (j = k - 1, i = 0; j >= 0 && i < JOIN_BACK; j--, i++) {
            q = P + j;
            if (p->gb - q->ge > JOIN_SPAN)
                break;
            if (q->lib != p->lib || q->strand != p->strand
                                || (p->strand == 0 ? q->lb >= p->lb : q->le <= p->le))
                continue;
            t = (p->strand == 0) ? p->lb - q->le : q->lb - p->le;
            if (t < -JOIN_OVL)
                continue;
            if (t < 0)
                t = 0;
            u = (p->gb - q->ge) - (Cum[k] - Cum[j + 1]);
            x = t > u ? t - u : u - t;
            c = 2. * log2(1. + (double) x) + JOIN_DIV * fabs(p->div - q->div)
              + (u > t ? (double) (u - t) / JOIN_LIN : 0.);
            if (c > JOIN_MAX)
                continue;
            if (NLk >= LkCap) {
                LkCap = 2 * LkCap + 4096;
                Lk    = Realloc(Lk, sizeof(Link) * LkCap, "links");
            }
            Lk[NLk].a    = j;
            Lk[NLk].b    = k;
            Lk[NLk].cost = c;
            NLk += 1;
        }
    }

    //  cheapest first; one predecessor and one successor each

    qsort(Lk, NLk, sizeof(Link), link_cmp);
    for (k = 0; k < NLk; k++) {
        if (HasSucc[Lk[k].a] || HasPred[Lk[k].b])
            continue;
        ra = uf_find(Lk[k].a);
        rb = uf_find(Lk[k].b);
        if (ra == rb)
            continue;
        HasSucc[Lk[k].a] = 1;
        HasPred[Lk[k].b] = 1;
        Par[ra > rb ? ra : rb] = ra < rb ? ra : rb;
    }
}

//  annotate window [wb, we) of sequence s (hits in window coordinates)

static void annotate(Gdb *g, int s, int64 wb, int64 we, int rev)
{
    int64  n, i, j, k, b, e, cl, nfr;
    Hit   *h;
    Piece *p, tmp;
    int64  x;

    n = we - wb;
    if (n + 1 > SeqCap) {
        SeqCap = n + 1;
        Seq  = Realloc(Seq, SeqCap, "sequence");
        Own  = Realloc(Own, SeqCap, "sequence");
        Pbuf = Realloc(Pbuf, SeqCap / 4 + 16, "sequence");
    }
    gdb_fetch(g, s, wb, we, Seq, Pbuf);
    if (rev)                            //  a decoy window: reversed (TEaln -R)
        for (i = 0; i < n / 2; i++) {
            x = Seq[i];
            Seq[i] = Seq[n - 1 - i];
            Seq[n - 1 - i] = (uint8) x;
        }
    memset(Own, 0, n);
    NP = 0;

    //  TE hits, best first

    if (NH > OrdCap) {
        OrdCap = 2 * NH;
        Ord    = Realloc(Ord, sizeof(int64) * OrdCap, "order");
    }
    for (i = 0; i < NH; i++)
        Ord[i] = i;
    qsort(Ord, NH, sizeof(int64), hit_cmp);
    for (k = 0; k < NH; k++) {
        h  = H + Ord[k];
        cl = 0;
        for (i = h->gb; i < h->ge; i++)
            cl += Own[i];
        if (cl >= MASKLEVEL * (h->ge - h->gb))
            continue;
        nfr = 0;
        for (b = h->gb; b < h->ge; b = e) {         //  free stretches
            while (b < h->ge && Own[b])
                b += 1;
            for (e = b; e < h->ge && !Own[e]; e++)
                ;
            if (e - b < MIN_FRAG)
                continue;
            memset(&tmp, 0, sizeof(tmp));
            if (!trim_hit(h, Seq, b, e, &tmp) || tmp.score < MIN_SCORE)
                continue;
            p = new_piece();
            *p = tmp;
            p->gb     = b;
            p->ge     = e;
            p->strand = h->strand;
            p->llen   = Ln[h->lib].len;
            p->lib    = h->lib;
            p->star   = (cl > 0);
            nfr += 1;
        }
        for (j = NP - nfr; j < NP; j++)
            for (i = P[j].gb; i < P[j].ge; i++)
                Own[i] = 1;
    }

    qsort(P, NP, sizeof(Piece), piece_cmp);
    for (k = 0; k < NP; k++) {
        P[k].gb += wb;
        P[k].ge += wb;
    }
}

/***
  Windows and threads (-T).  A sequence is annotated in windows of about WIN bases, cut where
  no hit spans, so its TE fragments are those of the whole sequence and memory follows the
  window, not the sequence.  The main thread reads hits into windows (jobs) and runs them in
  batches: the threads annotate the windows (each with its own work state, TLS), then the
  main thread joins each sequence's fragments into elements and writes it, numbering the
  elements, so the output does not depend on -T.
**/

#define BATCH_JOBS  64              //  windows per thread in a batch
#define BATCH_HITS  (1 << 22)       //  ... and at most about this many hits

typedef struct {
    int    s, last;                 //  sequence; last window of it
    int    rev;                     //  calibration: a decoy window (reversed)
    int64  wb, we;                  //  window
    Hit   *h;
    int64  nh;
    int64 *ops;
    Piece *p;                       //  its fragments, after annotation
    int64  np, nn;                  //  ... their number, N bases
} Job;

static Job   *Jb;  static int NJb, JbCap, JbNext;
static int64  JbHits;
static pthread_mutex_t JbLock = PTHREAD_MUTEX_INITIALIZER;

static void *worker(void *arg)
{
    Job   *j;
    int64  i;
    int    k;

    (void) arg;
    while (1) {
        pthread_mutex_lock(&JbLock);
        k = JbNext++;
        pthread_mutex_unlock(&JbLock);
        if (k >= NJb)
            break;
        j   = Jb + k;
        H   = j->h;
        NH  = j->nh;
        Ops = j->ops;
        annotate(Gen, j->s, j->wb, j->we, j->rev);
        for (i = j->nn = 0; i < j->we - j->wb; i++)
            j->nn += (Seq[i] > 3);
        j->p  = P;                      //  the fragments go with the job
        j->np = NP;
        P  = NULL;
        NP = PCap = 0;
        free(H);
        free(Ops);
        H   = NULL;
        Ops = NULL;
    }
    free(Seq);                          //  the thread's work state ends with it
    free(Own);
    free(Pbuf);
    free(Ord);
    free(Lk);
    free(Par);
    free(RootId);
    free(Cum);
    free(HasPred);
    free(HasSucc);
    return NULL;
}

//  join and write sequence s, whose fragments are in the main thread's P

static void write_seq(int s)
{
    int64 k, r, nid;

    join_pieces();
    nid = NextId;
    for (k = 0; k < NP; k++) {
        r = uf_find(k);
        if (RootId[r] < 0)
            RootId[r] = nid++;
        P[k].id = RootId[r];
    }
    NextId = nid;
    write_out(s);
    if (GffF != NULL)
        write_gff(s);
    for (k = 0; k < NP; k++)
        TotMasked += P[k].ge - P[k].gb;
    TotLen += Gn[s].len;
    NP = 0;
}

//  annotate the batch's windows, and write the sequences they complete

static void run_jobs(void)
{
    pthread_t *thr;
    int        t, nt;

    nt  = NJb < NTHREADS ? NJb : NTHREADS;
    thr = Malloc(sizeof(pthread_t) * nt, "threads");
    JbNext = 0;
    for (t = 0; t < nt; t++)
        pthread_create(thr + t, NULL, worker, NULL);
    for (t = 0; t < nt; t++)
        pthread_join(thr[t], NULL);
    free(thr);
}

static void run_batch(void)
{
    Job *j;

    run_jobs();

    for (j = Jb; j < Jb + NJb; j++) {   //  the sequence's fragments gather in P
        if (NP + j->np > PCap) {
            PCap = 2 * (NP + j->np) + 4096;
            P    = Realloc(P, sizeof(Piece) * PCap, "pieces");
        }
        memcpy(P + NP, j->p, sizeof(Piece) * j->np);
        NP += j->np;
        free(j->p);
        TotN += j->nn;
        if (j->last)
            write_seq(j->s);
    }
    NJb = 0;
    JbHits = 0;
}

//  the main thread's hits (H, Ops) of window [wb, we) of sequence s become a job (in window
//  coordinates); run the batch when full

static void add_job(int s, int64 wb, int64 we, int last)
{
    Job   *j;
    int64  k;

    if (NJb >= JbCap) {
        JbCap = 2 * JbCap + 64;
        Jb    = Realloc(Jb, sizeof(Job) * JbCap, "jobs");
    }
    j = Jb + NJb++;
    memset(j, 0, sizeof(Job));
    j->s    = s;
    j->wb   = wb;
    j->we   = we;
    j->last = last;
    for (k = 0; k < NH; k++) {
        H[k].gb -= wb;
        H[k].ge -= wb;
    }
    j->h   = H;
    j->nh  = NH;
    j->ops = Ops;
    JbHits += NH;
    H   = NULL;
    Ops = NULL;
    NH  = HCap = NOps = OCap = 0;
    if (NJb >= BATCH_JOBS * NTHREADS || JbHits >= BATCH_HITS)
        run_batch();
}

/***
  Calibration.  TEaln -R also searched reversed windows of the genome (sequences named
  decoy:<sequence>:<beg>-<end> after the genome's).  Before annotating, TEano resolves the
  decoy windows and the same windows of the genome (every fragment kept) and bins
  the fragment bases by score.  Lowering the threshold gains genome bases and decoy bases;
  the decoy's are false calls, so their ratio is the false rate of the bases gained.  The
  threshold is lowered from CAL_TOP in steps of CAL_STEP while that rate, over the last
  CAL_SPAN points (a decoy sample has few false fragments per point), stays at most -F,
  but not below the lowest hit score (TEaln's -e): fragments under it are only trimmed
  pieces of stronger hits, which the decoy cannot show.  Decoy and genome samples are the
  same windows, so nothing is scaled.  Without decoy windows, or with -s, the threshold is -s.
**/

#define CAL_TOP   60
#define CAL_STEP  2
#define CAL_SPAN  6
#define CAL_NS    1001              //  scores binned up to 1000

static double CAL_FDR = 0.05;       //  -F
static int    NDw;                  //  decoy windows: Gn[NG + k]
static int   *DwSeq;  static int64 *DwB, *DwE;

//  decoy windows from the names of the sequences after the genome's

static int parse_decoys(int nall)
{
    int   k, s;
    char *p, *q, *nm;

    NDw   = nall - NG;
    DwSeq = Malloc(sizeof(int) * (NDw + 1), "decoys");
    DwB   = Malloc(sizeof(int64) * (NDw + 1), "decoys");
    DwE   = Malloc(sizeof(int64) * (NDw + 1), "decoys");
    for (k = 0; k < NDw; k++) {
        nm = Strdup(Gn[NG + k].name + 6, "decoys");     //  after "decoy:"
        p  = strrchr(nm, ':');
        q  = (p != NULL) ? strchr(p, '-') : NULL;
        if (p == NULL || q == NULL) {
            fprintf(stderr, "[E::%s] cannot parse decoy window %s\n", __func__, Gn[NG + k].name);
            return 1;
        }
        *p = 0;
        DwB[k] = atoll(p + 1);
        DwE[k] = atoll(q + 1);
        for (s = 0; s < NG && strcmp(Gn[s].name, nm) != 0; s++)
            ;
        if (s >= NG || DwE[k] > Gn[s].len || DwE[k] - DwB[k] != Gn[NG + k].len) {
            fprintf(stderr, "[E::%s] decoy window %s does not match the genome\n", __func__, Gn[NG + k].name);
            return 1;
        }
        DwSeq[k] = s;
        free(nm);
    }
    return 0;
}

//  first pass over the .1tea: jobs for the decoy windows and the same genome windows (genome
//  hits lying wholly in a window); annotate them and set MIN_SCORE

static int calibrate(char *path, OneSchema *schema)
{
    OneFile *of;
    Job     *j;
    Hit     *h;
    int64   *G, *D, cg, cd, len, k;
    int      s, w, sc, best, x, *wof, floor;

    if (NJb + 2 * NDw > JbCap) {
        JbCap = NJb + 2 * NDw + 64;
        Jb    = Realloc(Jb, sizeof(Job) * JbCap, "jobs");
    }
    memset(Jb, 0, sizeof(Job) * 2 * NDw);           //  2k: genome window k, 2k + 1: decoy k
    NJb = 2 * NDw;
    for (k = 0; k < NDw; k++) {
        Jb[2 * k].s  = Jb[2 * k + 1].s  = DwSeq[k];
        Jb[2 * k].wb = Jb[2 * k + 1].wb = DwB[k];
        Jb[2 * k].we = Jb[2 * k + 1].we = DwE[k];
        Jb[2 * k + 1].rev = 1;
    }
    wof = Malloc(sizeof(int) * (NG + 1), "decoys");  //  first window of each sequence (in genome order)
    for (s = 0; s < NG; s++)
        wof[s] = -1;
    for (k = NDw - 1; k >= 0; k--)
        wof[DwSeq[k]] = (int) k;

    if ((of = oneFileOpenRead(path, schema, "tea", 1)) == NULL)
        return 1;
    j = NULL;
    h = NULL;
    floor = CAL_TOP;
    while (oneReadLine(of)) {
        if (of->lineType == 'A') {
            s = (int) oneInt(of, 0);
            j = NULL;
            if (s >= NG)
                j = Jb + 2 * (s - NG) + 1;
            else if (wof[s] >= 0)
                for (w = wof[s]; w < NDw && DwSeq[w] == s; w++)
                    if (oneInt(of, 1) >= DwB[w] && oneInt(of, 2) <= DwE[w]) {
                        j = Jb + 2 * w;
                        break;
                    }
            h = NULL;
            if (j == NULL)
                continue;
            if (j->nh % 1024 == 0)
                j->h = Realloc(j->h, sizeof(Hit) * (j->nh + 1024), "calibration");
            h = j->h + j->nh++;
            memset(h, 0, sizeof(Hit));
            h->gb    = oneInt(of, 1) - (j->rev ? 0 : j->wb);     //  window coordinates
            h->ge    = oneInt(of, 2) - (j->rev ? 0 : j->wb);
            h->lib   = (int) oneInt(of, 3);
            h->lb    = oneInt(of, 4);
            h->le    = oneInt(of, 5);
            h->op0   = j->np;           //  np counts the job's ops until it is annotated
        } else if (h != NULL) {
            if (of->lineType == 'R')
                h->strand = 1;
            else if (of->lineType == 'X') {
                h->score = (int) oneInt(of, 0);
                if (h->score < floor)
                    floor = h->score;
            } else if (of->lineType == 'G') {
                len = oneLen(of);
                j->ops = Realloc(j->ops, sizeof(int64) * (j->np + len + 1), "calibration");
                memcpy(j->ops + j->np, oneIntList(of), sizeof(int64) * len);
                h->nops = (int) len;
                j->np += len;
            }
        }
    }
    oneFileClose(of);
    free(wof);

    x = MIN_SCORE;                      //  every fragment, binned by score
    MIN_SCORE = 1;
    run_jobs();
    MIN_SCORE = x;
    G = Calloc(2 * CAL_NS, sizeof(int64), "calibration");
    D = G + CAL_NS;
    for (k = 0; k < NJb; k++) {
        for (x = 0; x < (int) Jb[k].np; x++) {
            sc = Jb[k].p[x].score < CAL_NS - 1 ? Jb[k].p[x].score : CAL_NS - 1;
            (Jb[k].rev ? D : G)[sc] += Jb[k].p[x].ge - Jb[k].p[x].gb;
        }
        free(Jb[k].p);
    }
    NJb = 0;

    for (s = CAL_NS - 2; s >= 0; s--) { //  bases at >= s
        G[s] += G[s + 1];
        D[s] += D[s + 1];
    }
    best = CAL_TOP;
    for (s = CAL_TOP - CAL_STEP; s >= floor; s -= CAL_STEP) {
        x  = (s + CAL_SPAN < CAL_NS) ? s + CAL_SPAN : CAL_NS - 1;
        cg = G[s] - G[x];
        cd = D[s] - D[x];
        if (cd > CAL_FDR * cg)
            break;
        best = s;
    }
    MIN_SCORE = best;
    free(G);
    return 0;
}

//  cut windows of sequence s before position g (the next hit's start, or the sequence end)

static int64 WinB, WinMax;

static void cut_windows(int s, int64 g)
{
    int64 x;

    while (1) {
        if (NH > 0 ? WinMax - WinB < WIN : g - WinB < 2 * WIN)
            return;
        x = NH > 0 ? WinMax : WinB + WIN;
        if (x >= g || x <= WinB)
            return;
        add_job(s, WinB, x, 0);
        WinB = WinMax = x;
    }
}

static void start_seq(void)
{
    WinB = WinMax = 0;
}

//  close an output file, reporting a write error (e.g. a full disk)

static int close_out(FILE *f, const char *what)
{
    if ((ferror(f) | fclose(f)) != 0) {
        fprintf(stderr, "[E::%s] error writing the %s file\n", __func__, what);
        return 1;
    }
    return 0;
}

static void usage(FILE *fp, int status)
{
    fprintf(fp, "Usage: TEano [options] <hits.1tea>\n");
    fprintf(fp, "Options:\n");
    fprintf(fp, "  Input:\n");
    fprintf(fp, "    -g FILE      use FILE instead of genome referenced in the input\n");
    fprintf(fp, "    -l FILE      use FILE instead of library referenced in the input\n");
    fprintf(fp, "    -P DIR       directory for the temporary genome file of a FASTA genome [.]\n");
    fprintf(fp, "  Annotation:\n");
    fprintf(fp, "    -s INT       min score of a TE fragment; calibrated with decoy windows [%d]\n", MIN_SCORE);
    fprintf(fp, "    -F FLOAT     max false rate (decoy vs genome bases) in calibration [%.2f]\n", CAL_FDR);
    fprintf(fp, "    -m FLOAT     max fraction of a hit overlapped by better hits [%.2f]\n", MASKLEVEL);
    fprintf(fp, "    -T INT       number of threads [%d]\n", NTHREADS);
    fprintf(fp, "  Output:\n");
    fprintf(fp, "    -o STR       output prefix\n");
    fprintf(fp, "    -G           also write <prefix>.gff3\n");
    fprintf(fp, "    -v           verbose output to stderr\n");
    fprintf(fp, "    --version    show version number\n");
    exit(status);
}

int main(int argc, char *argv[])
{
    static ko_longopt_t long_options[] = {
        { "help",    ko_no_argument, 'h' },
        { "version", ko_no_argument, 'V' },
        { NULL, 0, 0 }
    };
    ketopt_t   o = KETOPT_INIT;
    OneFile   *of;
    OneSchema *schema;
    Gdb        G;
    char      *gpath, *lpath, *prefix, *tmp, *path;
    int        c, k, last, s, cur, done, isfa, gff, sset, kset, nall;
    int64      len;
    Hit       *h;

    sys_init();
    gpath = lpath = prefix = NULL;
    tmp = ".";
    gff = sset = 0;
    while ((c = ketopt(&o, argc, argv, 1, "hVvGg:l:P:s:m:o:T:F:", long_options)) >= 0) {
        if (c == 'h') usage(stdout, 0);
        else if (c == 'V') {
            printf("%s\n", TEANO_VERSION);
            return 0;
        }
        else if (c == 'v') VERBOSE   += 1;
        else if (c == 'G') gff       = 1;
        else if (c == 'g') gpath     = o.arg;
        else if (c == 'l') lpath     = o.arg;
        else if (c == 'P') tmp       = o.arg;
        else if (c == 's') {
            MIN_SCORE = atoi(o.arg);
            sset      = 1;
        }
        else if (c == 'F') CAL_FDR   = atof(o.arg);
        else if (c == 'm') MASKLEVEL = atof(o.arg);
        else if (c == 'o') prefix    = o.arg;
        else if (c == 'T') NTHREADS  = atoi(o.arg);
        else if (c == '?') {
            fprintf(stderr, "[E::%s] unknown option in \"%s\"\n", __func__, argv[o.i - 1]);
            return 1;
        } else if (c == ':') {
            fprintf(stderr, "[E::%s] missing option argument in \"%s\"\n", __func__, argv[o.i - 1]);
            return 1;
        }
    }
    if (argc == 1)
        usage(stdout, 0);
    if (argc - o.ind != 1) {
        fprintf(stderr, "[E::%s] need exactly one .1tea file\n", __func__);
        return 1;
    }
    memset(Code, 4, 256);
    Code['A'] = Code['a'] = 0;
    Code['C'] = Code['c'] = 1;
    Code['G'] = Code['g'] = 2;
    Code['T'] = Code['t'] = 3;

    schema = oneSchemaCreateFromText(
        "1 3 def 1 0\n.\nP 3 tea\nO K 4 3 INT 3 INT 3 INT 3 INT\nO S 1 6 STRING\nD L 1 3 INT\n"
        "O Q 1 6 STRING\nO A 6 3 INT 3 INT 3 INT 3 INT 3 INT 3 INT\nD R 0\nD X 1 3 INT\n"
        "D N 4 3 INT 3 INT 3 INT 3 INT\nD G 1 8 INT_LIST\nD W 1 3 INT\n");
    of = (schema == NULL) ? NULL : oneFileOpenRead(argv[o.ind], schema, "tea", 1);
    if (of == NULL) {
        fprintf(stderr, "[E::%s] cannot read %s as a .1tea file\n", __func__, argv[o.ind]);
        return 1;
    }
    if (of->reference != NULL) {
        if (gpath == NULL && oneReferenceCount(of) > 0)
            gpath = of->reference[0].filename;
        if (lpath == NULL && oneReferenceCount(of) > 1)
            lpath = of->reference[1].filename;
    }
    if (gpath == NULL || lpath == NULL) {
        fprintf(stderr, "[E::%s] the genome and the library are needed (-g, -l)\n", __func__);
        return 1;
    }

    //  scoring, names and lengths (K, S and Q objects come before the hits)

    NG = NL = GCap = LCap = 0;
    last = 0;
    kset = 0;
    while (oneReadLine(of)) {
        if (of->lineType == 'K') {
            MATCH    = (int) oneInt(of, 0);
            MISMATCH = (int) oneInt(of, 1);
            GAP_OPEN = (int) oneInt(of, 2);
            GAP_EXT  = (int) oneInt(of, 3);
            kset     = 1;
        } else if (of->lineType == 'S') {
            add_name(&Gn, &NG, &GCap, oneString(of), oneLen(of));
            last = 'S';
        } else if (of->lineType == 'Q') {
            add_name(&Ln, &NL, &LCap, oneString(of), oneLen(of));
            last = 'Q';
        } else if (of->lineType == 'L') {
            if (last == 'S')
                Gn[NG - 1].len = oneInt(of, 0);
            else
                Ln[NL - 1].len = oneInt(of, 0);
        } else if (of->lineType == 'A')
            break;
    }
    if (!kset) {
        fprintf(stderr, "[E::%s] %s has no scoring line (made by an older TEaln)\n", __func__, argv[o.ind]);
        return 1;
    }
    nall = NG; //  decoy windows (TEaln -R) follow the genome's sequences
    for (NG = 0; NG < nall && strncmp(Gn[NG].name, "decoy:", 6) != 0; NG++)
        ;
    if (nall > NG && parse_decoys(nall) != 0)
        return 1;
    fprintf(stderr, "[M::%s] input file with %d genome and %d library sequences, and %d decoy windows\n", __func__, NG, NL, NDw);

    k = (int) strlen(gpath);
    isfa = !(k > 5 && strcmp(gpath + k - 5, ".1gdb") == 0);
    memset(&G, 0, sizeof(G));
    if (!isfa)
        c = gdb_open(&G, gpath);
    else {
        c = gdb_from_fasta(&G, gpath, tmp);
    }
    if (c != 0 || read_library(lpath) != 0)
        return 1;
    if (G.nscaff != NG) {
        fprintf(stderr, "[E::%s] %s has %d sequences, the .1tea %d\n", __func__, gpath, G.nscaff, NG);
        return 1;
    }
    if (NTHREADS < 1) {
        fprintf(stderr, "[E::%s] -T must be at least 1\n", __func__);
        return 1;
    }
    Gen = &G;
    if (NDw > 0) {
        if (!sset && calibrate(argv[o.ind], schema) != 0)
            return 1;
        fprintf(stderr, "[M::%s] recalibrated score threshold: %d\n", __func__, MIN_SCORE);
    }

    //  outputs

    if (prefix == NULL) {
        prefix = Strdup(argv[o.ind], "prefix");
        k = (int) strlen(prefix);
        if (k > 5 && strcmp(prefix + k - 5, ".1tea") == 0)
            prefix[k - 5] = 0;
    }
    path = Malloc(strlen(prefix) + 32, "path");
    sprintf(path, "%s.out", prefix);
    if ((OutF = fopen(path, "w")) == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, path);
        return 1;
    }
    fprintf(OutF, "   SW   perc perc perc  query                position in query               matching                  repeat               position in repeat\n");
    fprintf(OutF, "score   div. del. ins.  sequence             begin      end        (left)   repeat                    class/family         begin    end  (left)     ID\n\n");
    GffF = NULL;
    if (gff) {
        sprintf(path, "%s.gff3", prefix);
        if ((GffF = fopen(path, "w")) == NULL) {
            fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, path);
            return 1;
        }
        fprintf(GffF, "##gff-version 3\n");
        for (k = 0; k < NG; k++)
            fprintf(GffF, "##sequence-region %s 1 %lld\n", Gn[k].name, (long long) Gn[k].len);
    }
    //  hits, sequence by sequence (the .1tea is in genome order)

    NH = NOps = 0;
    cur  = 0;
    start_seq();
    done = 0;
    h    = NULL;
    do {
        if (of->lineType == 'A' && !done) {
            s = (int) oneInt(of, 0);
            if (s >= NG) {              //  decoy windows come last: done
                done = 1;
                h    = NULL;
                continue;
            }
            while (cur < s) {           //  sequences before this hit are complete
                cut_windows(cur, Gn[cur].len);
                add_job(cur, WinB, Gn[cur].len, 1);
                cur += 1;
                start_seq();
            }
            cut_windows(s, oneInt(of, 1));
            if (NH >= HCap) {
                HCap = 2 * HCap + 4096;
                H    = Realloc(H, sizeof(Hit) * HCap, "hits");
            }
            h = H + NH++;
            memset(h, 0, sizeof(Hit));
            h->gb    = oneInt(of, 1);
            h->ge    = oneInt(of, 2);
            h->lib   = (int) oneInt(of, 3);
            h->lb    = oneInt(of, 4);
            h->le    = oneInt(of, 5);
            if (h->ge > WinMax)
                WinMax = h->ge;
            h->op0   = NOps;
        } else if (h != NULL) {
            switch (of->lineType) {
            case 'R':
                h->strand = 1;
                break;
            case 'X':
                h->score = (int) oneInt(of, 0);
                break;
            case 'G':
                len = oneLen(of);
                if (NOps + len > OCap) {
                    OCap = 2 * (NOps + len) + 65536;
                    Ops  = Realloc(Ops, sizeof(int64) * OCap, "ops");
                }
                memcpy(Ops + NOps, oneIntList(of), sizeof(int64) * len);
                h->nops = (int) len;
                NOps += len;
                break;
            default:
                break;
            }
        }
    } while (oneReadLine(of));
    while (cur < NG) {
        cut_windows(cur, Gn[cur].len);
        add_job(cur, WinB, Gn[cur].len, 1);
        cur += 1;
        start_seq();
    }
    if (NJb > 0)
        run_batch();
    oneFileClose(of);
    oneSchemaDestroy(schema);
    if (close_out(OutF, ".out") | (GffF != NULL && close_out(GffF, "GFF3")))
        return 1;

    //  summary

    sprintf(path, "%s.tbl", prefix);
    if ((OutF = fopen(path, "w")) == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, path);
        return 1;
    }
    qsort(Tb, NTb, sizeof(Tbl), tbl_cmp);
    fprintf(OutF, "==================================================\n");
    fprintf(OutF, "file name: %s\n", argv[o.ind]);
    fprintf(OutF, "sequences: %d\n", NG);
    fprintf(OutF, "total length: %lld bp (%lld bp excl N/X-runs)\n", (long long) TotLen, (long long) (TotLen - TotN));
    fprintf(OutF, "bases masked: %lld bp (%.2f %%)\n", (long long) TotMasked, 100. * TotMasked / (TotLen > 0 ? TotLen : 1));
    fprintf(OutF, "==================================================\n");
    fprintf(OutF, "%-32s %12s %14s %10s\n", "class/family", "fragments", "length (bp)", "% of seq");
    for (k = 0; k < NTb; k++)
        fprintf(OutF, "%-32s %12lld %14lld %9.2f %%\n", Tb[k].cls, (long long) Tb[k].n, (long long) Tb[k].bp,
                100. * Tb[k].bp / (TotLen > 0 ? TotLen : 1));
    fprintf(OutF, "==================================================\n");
    if (close_out(OutF, ".tbl"))
        return 1;
    gdb_close(&G);
    free(path);

    fprintf(stderr, "[M::%s] annotated %lld elements of %lld bases (%.2f%%)\n", __func__, (long long) (NextId - 1),
            (long long) TotMasked, 100. * TotMasked / (TotLen > 0 ? TotLen : 1));
    fprintf(stderr, "[M::%s] Version: %s\n", __func__, TEANO_VERSION);
    fprintf(stderr, "[M::%s] CMD:", __func__);
    for (c = 0; c < argc; c++)
        fprintf(stderr, " %s", argv[c]);
    fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__,
            realtime() - realtime0, cputime(), peakrss() / 1073741824.0);
    return 0;
}
