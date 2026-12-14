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
 * 02/12/26 - Chenxi Zhou: Created                                               *
 *********************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <pthread.h>
#include <zlib.h>

#include "misc.h"
#include "ksw2.h"
#include "kalloc.h"
#include "ketopt.h"
#include "gdb.h"
#include "ONElib.h"

#define TEALN_VERSION "0.2"

/*  Built-in spaced seeds (weight 13, span 19), nested: -n N uses the first N.  Each was chosen
      as the best of 500 random patterns given the ones before it, for the chance that seed runs
      cover >= 24 bp of 80-150 bp alignments at 75-80% identity.                               */

#define MAX_PAT    4
static const char *SEED_SET[] = { "1110110110100110111", 
                                  "1111001110111101001",
                                  "1011000101110111111" };
#define NSEED_SET  ((int) (sizeof(SEED_SET) / sizeof(SEED_SET[0])))

static char  *PATTERN   = NULL;     //  -p: spaced seed(s), comma-separated; '1' = sampled position
static int    NSEED     = 2;        //  -n: number of built-in seeds
static char  *Pat[MAX_PAT];         //  the seeds in use (same span and weight)
static uint64 PMask[MAX_PAT];       //  their sampled positions as bits (bit i = position i)
static int    NPAT      = 0;
static int    MIN_SAMP  = 0;        //  min guaranteed matching bases of a run (set in seed_init)
static int    KMER      = 19;       //  seed span (pattern length)
static int    WEIGHT    = 13;       //  sampled positions per seed; the index has NPAT*4^WEIGHT keys
static int    CONTIG    = 0;        //  1 if the seed is contiguous (all '1')
static int    FREQ      = 1000;     //  -f: set from the library unless given (see auto_freq)
static int    FREQ_SET  = 0;        //  -f given on the command line
#define FREQ_MIN    1000            //  automatic -f is never below this
#define FREQ_QUANT  0.001           //  automatic -f: copy count exceeded by this fraction of positions
#define BIN_BITS    3               //  diagonal bin = 2^BIN_BITS diagonals, windows of 2 bins
static int    SEED_GAP  = 200;
static int    MIN_COVER = 24;
static int    MIN_SCORE = 30;
static int    XDROP     = 30;
static int    MATCH     = 1;
static int    MISMATCH  = 1;
static int    GAP_OPEN  = 3;
static int    GAP_EXT   = 1;
static int    NTHREADS  = 8;
static int    CHUNK     = 1000000;
static int    OVERLAP   = 20000;
static double DOMINATE  = 0.8;      //  -D: skip candidate if this fraction of it is dominated
static int    VERBOSE   = 0;
static int    BAND      = 100;      //  -w: band half-width for ksw2 extension
#define KSW_WIN0    1024            //  initial extension window
static int    DUST_WIN  = 64;
static double DUST_T    = 2.0;      //  -d: dust threshold (0 = off)
static char  *OUT_PATH  = NULL;     //  -o: .1tea output (NULL or -: PAF to stdout)
static char  *TMP_DIR   = ".";      //  -P: directory of the temporary .bps of a FASTA genome
static OneFile *TEA     = NULL;     //  .1tea output (unless PAF)
static int    CIGAR_OUT = 0;        //  -c: output the CIGAR (=/X) in a cg:Z: tag
static int    KEEP_OPS  = 0;        //  record alignment ops (-c or .1tea output)

static int8_t KMAT[25];             //  ksw2 scoring matrix (A,C,G,T,N)

/*  Sequences  */

typedef struct {
    char  *name;
    int64  off;
    int    len;
} Seq;

static uint8 *Lib;  static int64 LibLen;  static Seq *LSeq; static int NLib;
static Gdb    Genome;                //  genome: skeleton in memory, bases streamed from its .bps
static int64  FLANK;                 //  sequence fetched on each side of a chunk (see main)

static uint32 *Kidx;   //  Kidx[x] .. Kidx[x+1]: positions of seed key x in Lib
static uint32 *Kpos;

/*  Spaced seeds.  The span-KMER k-mer code (2 bits per base, first base highest) is reduced to
      the 2*WEIGHT-bit key of seed p by gathering the bits of its sampled positions, and offset by
      p*4^WEIGHT, so all seeds share one index.  The gather is done one byte at a time through
      tables, which is portable (no BMI2 pext needed).                                         */

static uint32 Gather[MAX_PAT][8][256];
static int    GBytes;

/*  Expected chance two-seed runs per diagonal position: seeds a and b (of the first n) at
      offset d <= SEED_GAP whose union covers >= MIN_COVER bases and samples u >= k positions,
      each with probability 4^-u.                                                             */

static double chance_runs(int n, int k)
{
    double r;
    int    a, b, d, u;

    r = 0.;
    for (a = 0; a < n; a++)
        for (b = 0; b < n; b++)
            for (d = 1; d <= SEED_GAP; d++) {
                if (KMER + (d < KMER ? d : KMER) < MIN_COVER)
                    continue;
                u = (d < KMER) ? __builtin_popcountll(PMask[a] | (PMask[b] << d)) : 2 * WEIGHT;
                if (u >= k)
                    r += pow(4., -u);
            }
    return r;
}

static void seed_init(void)
{
    uint64 pmask;
    int    i, b, v, r, gb, p;
    double base;

    GBytes = (2 * KMER + 7) / 8;
    for (p = 0; p < NPAT; p++) {
        pmask = 0;
        for (i = 0; i < KMER; i++)
            if (Pat[p][i] == '1')
                pmask |= ((uint64) 3) << (2 * (KMER - 1 - i));
        for (b = 0; b < GBytes; b++)
            for (v = 0; v < 256; v++) {
                Gather[p][b][v] = 0;
                for (i = 0; i < 8; i++) {
                    gb = 8 * b + i;
                    if (!((pmask >> gb) & 1) || !((v >> i) & 1))
                        continue;
                    r = __builtin_popcountll(pmask & ((((uint64) 1) << gb) - 1));
                    Gather[p][b][v] |= ((uint32) 1) << r;
                }
            }
    }
    CONTIG = (NPAT == 1 && WEIGHT == KMER);

    //  A run of seeds guarantees the bases sampled by any of its seeds.  Overlapping seeds of
    //  different patterns share fewer sampled positions than two of one pattern, so with several
    //  seeds a run of -m bases is weaker evidence and chance runs (and failed extensions) grow
    //  with the square of the number of seeds.  MIN_SAMP is the least number of guaranteed bases
    //  at which the rate of chance two-seed runs is at most NPAT times that of the first seed
    //  alone, i.e. chance runs grow linearly with the seeds, as the seeds themselves do.  With
    //  one seed it is 0 (no change).

    for (p = 0; p < NPAT; p++) {
        PMask[p] = 0;
        for (i = 0; i < KMER; i++)
            if (Pat[p][i] == '1')
                PMask[p] |= ((uint64) 1) << i;
    }
    base = chance_runs(1, 0);
    for (MIN_SAMP = 0; MIN_SAMP <= 2 * WEIGHT; MIN_SAMP++)
        if (chance_runs(NPAT, MIN_SAMP) <= NPAT * base * (1. + 1e-9))
            break;
    if (NPAT == 1)
        MIN_SAMP = 0;
}

static inline uint32 seed_key(uint64 f, int p)
{
    uint32 x;
    int    b;

    if (CONTIG)
        return (uint32) f;
    x = 0;
    for (b = 0; b < GBytes; b++)
        x |= Gather[p][b][(f >> (8 * b)) & 0xff];
    return x + ((uint32) p << (2 * WEIGHT));
}

static uint8 code[256];
static uint8 comp[5] = { 3, 2, 1, 0, 4 };

/*  Each base is one byte: bits 0-2 hold the code (A,C,G,T = 0..3, N or separator = 4) and
      bit 3 marks a low-complexity (dust) base.                                               */

#define MASKED   0x08
#define BASE(x)  ((x) & 0x07)

/*  Read a (possibly gzipped) FASTA file into one coded buffer, each sequence followed by a 4
      (separator).  Sequence names are cut at the first white space.  "-" reads stdin.        */

#define READ_BLOCK 0x100000

static void cut_name(char *name, int nlen)
{
    int k;

    name[nlen] = 0;
    for (k = 0; name[k] != 0; k++)
        if (isspace((unsigned char) name[k]))
            break;
    name[k] = 0;
}

static void read_fasta(char *path, uint8 **pbuf, int64 *plen, Seq **pseq, int *pnseq)
{
    gzFile  f;
    uint8  *blk, *buf;
    int64   cap, len;
    Seq    *seq;
    int     nseq, scap;
    char   *name;
    int     nlen, ncap;
    int     n, k, inhdr, bol;
    uint8   c;

    if (strcmp(path, "-") == 0)
        f = gzdopen(fileno(stdin), "r");
    else
        f = gzopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "[E::%s] cannot open %s\n", __func__, path);
        exit(1);
    }
    gzbuffer(f, READ_BLOCK);

    blk  = Malloc(READ_BLOCK, "read buffer");
    cap  = 1 << 24;
    len  = 0;
    buf  = Malloc(cap, "seq");
    scap = 1024;
    nseq = 0;
    seq  = Malloc(sizeof(Seq) * scap, "seq index");
    ncap = 1024;
    nlen = 0;
    name = Malloc(ncap, "name");

    inhdr = 0;
    bol   = 1;
    while ((n = gzread(f, blk, READ_BLOCK)) > 0) {
        for (k = 0; k < n; k++) {
            c = blk[k];
            if (inhdr) {
                if (c == '\n') {
                    cut_name(name, nlen);
                    seq[nseq - 1].name = Strdup(name, "name");
                    inhdr = 0;
                    bol   = 1;
                } else {
                    if (nlen + 1 >= ncap) {
                        ncap *= 2;
                        name  = Realloc(name, ncap, "name");
                    }
                    name[nlen++] = (char) c;
                }
                continue;
            }
            if (c == '\n') {
                bol = 1;
                continue;
            }
            if (bol && c == '>') {
                if (nseq > 0) {
                    seq[nseq - 1].len = (int) (len - seq[nseq - 1].off);
                    if (len + 1 > cap) {
                        cap *= 2;
                        buf  = Realloc(buf, cap, "seq");
                    }
                    buf[len++] = 4;
                }
                if (nseq >= scap) {
                    scap *= 2;
                    seq   = Realloc(seq, sizeof(Seq) * scap, "seq index");
                }
                seq[nseq].name = NULL;
                seq[nseq].off  = len;
                nseq += 1;
                inhdr = 1;
                nlen  = 0;
                bol   = 0;
                continue;
            }
            bol = 0;
            if (isspace(c))
                continue;
            if (len + 1 > cap) {
                cap *= 2;
                buf  = Realloc(buf, cap, "seq");
            }
            buf[len++] = code[c];
        }
    }
    if (n < 0) {
        fprintf(stderr, "[E::%s] error reading %s\n", __func__, path);
        exit(1);
    }
    if (inhdr) {                     //  header line without a final newline
        cut_name(name, nlen);
        seq[nseq - 1].name = Strdup(name, "name");
    }
    if (nseq > 0) {
        seq[nseq - 1].len = (int) (len - seq[nseq - 1].off);
        if (len + 1 > cap) {
            cap += 1;
            buf  = Realloc(buf, cap, "seq");
        }
        buf[len++] = 4;
    }
    if (nseq == 0 && len > 0)
        fprintf(stderr, "[W::%s] %s has sequence but no '>' header; ignored\n", __func__, path);

    gzclose(f);
    free(name);
    free(blk);
    *pbuf  = buf;
    *plen  = len;
    *pseq  = seq;
    *pnseq = nseq;
}

static int lib_of(int64 p)      //  index of library sequence containing global position p
{
    int l, h, m;

    l = 0;
    h = NLib - 1;
    while (l < h) {
        m = (l + h + 1) / 2;
        if (LSeq[m].off <= p)
            l = m;
        else
            h = m - 1;
    }
    return l;
}

/*  DUST-like low complexity mask: for each window of DUST_WIN bases with triplet score
      sum c_t(c_t-1)/2 / (#triplets-1) > DUST_T, the centre base is flagged MASKED in place.  */

static int64 dust_mask(uint8 *seq, int64 len)
{
    int    cnt[64];
    int    W, nt, t;
    int64  i, b, e, p, s, q, nmask;
    int64  sum;
    double thr;

    if (DUST_T <= 0)
        return 0;

    W     = DUST_WIN;
    nt    = W - 2;
    thr   = DUST_T * (nt - 1);
    nmask = 0;
    i     = 0;
    while (i < len) {
        while (i < len && BASE(seq[i]) > 3)  //  next segment of ACGT
            i++;
        b = i;
        while (i < len && BASE(seq[i]) <= 3)
            i++;
        e = i;
        if (e - b < W)
            continue;

        memset(cnt, 0, sizeof(cnt));
        sum = 0;
        for (p = b; p < b + nt; p++) {
            t = ((seq[p] & 3) << 4) | ((seq[p + 1] & 3) << 2) | (seq[p + 2] & 3);
            sum += cnt[t]++;
        }
        for (s = b; ; s++) {
            if (sum > thr && !(seq[s + W / 2] & MASKED)) {
                seq[s + W / 2] |= MASKED;
                nmask += 1;
            }
            if (s + W >= e)
                break;
            t = ((seq[s] & 3) << 4) | ((seq[s + 1] & 3) << 2) | (seq[s + 2] & 3);
            sum -= --cnt[t];
            q = s + nt;
            t = ((seq[q] & 3) << 4) | ((seq[q + 1] & 3) << 2) | (seq[q + 2] & 3);
            sum += cnt[t]++;
        }
    }
    return nmask;
}

/*  Copy count q of library k-mers such that at most FREQ_QUANT of all indexed library positions
      lie in k-mers occurring more than q times.  cnt[x] is the count of k-mer x, x in [0,nk).   */

#define HMAX (1 << 20)

static int64 auto_freq(uint32 *cnt, int64 nk)
{
    int64  *hist, *over;
    int64   nover, cover, x, tot, acc, lim, v, k, t;

    hist  = Calloc(HMAX, sizeof(int64), "frequency histogram");
    cover = 1024;
    over  = Malloc(sizeof(int64) * cover, "frequency overflow");
    nover = 0;
    tot   = 0;
    for (x = 0; x < nk; x++) {
        v = cnt[x];
        if (v == 0)
            continue;
        tot += v;
        if (v < HMAX) {
            hist[v] += 1;
        } else {
            if (nover >= cover) {
                cover *= 2;
                over   = Realloc(over, sizeof(int64) * cover, "frequency overflow");
            }
            over[nover++] = v;
        }
    }

    //  walk the copy counts from the top, accumulating positions, until more than lim are seen

    lim = (int64) (FREQ_QUANT * tot);
    acc = 0;
    v   = 0;
    if (nover > 0) {
        for (k = 1; k < nover; k++) {                //  sort the few overflow counts, descending
            t = over[k];
            for (x = k; x > 0 && over[x - 1] < t; x--)
                over[x] = over[x - 1];
            over[x] = t;
        }
        for (k = 0; k < nover; k++) {
            if (acc + over[k] > lim) {
                v = over[k];
                goto done;
            }
            acc += over[k];
        }
    }
    for (v = HMAX - 1; v > 0; v--) {
        if (acc + v * hist[v] > lim)
            break;
        acc += v * hist[v];
    }
done:
    free(over);
    free(hist);
    return v;
}

static void build_index(void)
{
    int64  nk, i, j, lastm, over, tot, q;
    uint64 mask, x;
    int    pass, v, p;
    uint8  c;

    nk   = ((int64) NPAT) << (2 * WEIGHT);
    mask = (((uint64) 1) << (2 * KMER)) - 1;
    Kidx = Calloc(nk + 1, sizeof(uint32), "k-mer index");

    for (pass = 0; pass < 2; pass++) {
        x = 0;
        v = 0;
        lastm = -1;
        for (i = 0; i < LibLen; i++) {
            c = BASE(Lib[i]);
            if (c > 3) {
                v = 0;
                x = 0;
                continue;
            }
            if (Lib[i] & MASKED)
                lastm = i;
            x = ((x << 2) | c) & mask;
            if (++v >= KMER && lastm <= i - KMER) {
                for (p = 0; p < NPAT; p++) {
                    if (pass == 0)
                        Kidx[seed_key(x, p) + 1] += 1;
                    else
                        Kpos[Kidx[seed_key(x, p)]++] = (uint32) (i - KMER + 1);
                }
            }
        }
        if (pass == 0) {
            q = auto_freq(Kidx + 1, nk);
            if (!FREQ_SET)
                FREQ = (int) (q > FREQ_MIN ? q : FREQ_MIN);
            if (VERBOSE)
                fprintf(stderr, "[M::%s] %.1f%% of library seed positions are in seeds with > %lld copies\n", 
                    __func__, 100. * FREQ_QUANT, (long long) q);
            for (j = 1; j <= nk; j++)
                Kidx[j] += Kidx[j - 1];
            Kpos = Malloc(sizeof(uint32) * (Kidx[nk] + 1), "k-mer positions");
        } else {
            for (j = nk; j > 0; j--)
                Kidx[j] = Kidx[j - 1];
            Kidx[0] = 0;
        }
    }

    if (VERBOSE) {
        over = 0;
        tot  = Kidx[nk];
        for (j = 0; j < nk; j++)
            if (Kidx[j + 1] - Kidx[j] > (uint32) FREQ)
                over += Kidx[j + 1] - Kidx[j];
        fprintf(stderr, "[M::%s] indexed %lld library seeds, %.2f%% in seeds above %d\n",
                __func__, (long long) tot, 100. * over / tot, FREQ);
    }
}

typedef struct {
    int score, alen, blen, mat, mis, gapo, cols;
} Ext;

//  CIGAR operation codes (as in BAM)

#define OP_INS  1
#define OP_DEL  2
#define OP_EQ   7
#define OP_X    8

static const char OP_CHAR[9] = "MIDNSHP=X";

/*  A seed is one 64-bit key:  [seed : 2 bits][diagonal bin][genome pos in chunk : 21 bits][diagonal
      low bits : BIN_BITS] so that a radix sort (of the bits below the seed's) orders seeds by
      (bin, genome pos).  The library position is recovered from the diagonal and the genome
      position.                                                                                   */

typedef uint64 Seed;

#define GBITS 21
#define S_GPOS(k)  (((k) >> BIN_BITS) & ((1ull << GBITS) - 1))
#define S_BIN(k)   (((k) & ((1ull << 62) - 1)) >> (GBITS + BIN_BITS))
#define S_PAT(k)   ((int) ((k) >> 62))
#define S_DIAG(k)  ((S_BIN(k) << BIN_BITS) | ((k) & ((1ull << BIN_BITS) - 1)))

static int64 DOFF;     //  diagonal offset for the + strand: CHUNK + OVERLAP + 1

static inline uint32 s_lpos(Seed k, int strand)
{
    int64 d, g;

    d = (int64) S_DIAG(k);
    g = (int64) S_GPOS(k);
    return (uint32) (strand ? d - g : d + g - DOFF);
}

typedef struct {
    int    strand;
    int    cover;
    int64  gbeg, gend;     //  span of seeds
    int64  ganc;           //  anchor seed genome pos
    uint32 lanc;           //  anchor seed library pos
} Cand;

typedef struct {
    int    lib, strand, score, mat, mis, gapo, cols, cover;
    int64  gb, ge;
    int64  lb, le;         //  library coords (forward)
    int    next;           //  next alignment to same lib in this chunk
} Hit;

/*  A reported hit: its sort key and its PAF line.  Output is sorted by sequence (input order),
      then start, end, strand, consensus (library order), consensus start and end, score
      (higher first), seed cover (higher first), and the line itself.                           */

typedef struct {
    int64  gb, ge, lb, le;
    int    strand, lib, score, cover;
    char  *line;           //  PAF line (with '\n'), not 0-terminated
    int    len;
    int    slot;           //  job whose buffer holds the line
} Rec;

typedef struct {
    int     tid;
    Seed   *seeds, *tmp;   int64 scap;
    uint32 *xbuf;          int64 xcap;     //  k-mer codes of the chunk (or ~0)
    Cand   *cand;          int64 ccap;
    Hit    *hits;          int   hcap, nhit;
    int    *lhead;         //  per library sequence, head of hit list (-1)
    int    *touched;       int   ntouch;
    float  *best;          int64 bcap;
    uint8  *abuf, *bbuf;   int   abcap;
    void   *km;
    uint32 *cig[2];        int   ncig[2], cgcap[2];   //  =/X/I/D ops of the right (0) and left (1) extension
    char   *cstr;          int64 cscap;             //  CIGAR string of the hit being reported
    int64  *ops;           int64 nops, opcap;       //  M/I/D ops of the hit being reported (.1tea)
    char   *out;           int64 ocap, olen;
    uint8  *gbuf, *pbuf;   int64 gcap;      //  the chunk's sequence with flanks, and packed bases
    const uint8 *gen;      //  gbuf shifted so that gen[p] is scaffold position p
    Rec    *rec;           int   nrec, rcap;      //  hits reported for the current chunk
    int64   nseed, ncand, nalign, nhits, nhbp, ndec, nmask;
} Work;

static pthread_mutex_t Lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t  Cond = PTHREAD_COND_INITIALIZER;
static int  NJobs, NextJob;
static struct { int seq; int64 beg, end; } *Jobs;      //  seq >= Genome.nscaff: decoy window

/*  Decoy (-R): windows of CHUNK bases spread evenly over the genome are also searched reversed
      (not complemented), each as a sequence of its own named decoy:<sequence>:<beg>-<end>,
      after the genome.  TEano calibrates its score threshold on them.                      */

static double DECOY_MB = -1;        //  -R: Mb of decoy (-1: max(20 Mb, 2% of the genome))
static struct { int seq; int64 beg, end; char *name; } *Dec;
static int    NDec;

static void make_decoys(void)
{
    int64 tot, want, step, x, acc, b, w;
    int   s, k, nw;

    for (tot = 0, s = 0; s < Genome.nscaff; s++)
        tot += Genome.scf[s].slen;
    want = (DECOY_MB >= 0) ? (int64) (DECOY_MB * 1e6) : (tot / 50 > 20000000 ? tot / 50 : 20000000);
    if (want > tot)
        want = tot;
    nw = (int) ((want + CHUNK - 1) / CHUNK);
    if (nw <= 0)
        return;
    Dec  = Malloc(sizeof(*Dec) * nw, "decoys");
    step = tot / nw;
    for (k = 0, s = 0, acc = 0; k < nw; k++) {
        x = (int64) k * step;               //  window k starts at genome offset k * step
        while (s < Genome.nscaff && acc + Genome.scf[s].slen <= x)
            acc += Genome.scf[s++].slen;
        if (s >= Genome.nscaff)
            break;
        b = x - acc;
        w = Genome.scf[s].slen < CHUNK ? Genome.scf[s].slen : CHUNK;
        if (b + w > Genome.scf[s].slen)
            b = Genome.scf[s].slen - w;
        if (NDec > 0 && Dec[NDec - 1].seq == s && Dec[NDec - 1].end > b)
            continue;                       //  short sequence: already covered
        Dec[NDec].seq  = s;
        Dec[NDec].beg  = b;
        Dec[NDec].end  = b + w;
        Dec[NDec].name = Malloc(strlen(Genome.scf[s].name) + 64, "decoys");
        sprintf(Dec[NDec].name, "decoy:%s:%lld-%lld", Genome.scf[s].name, (long long) b, (long long) (b + w));
        NDec += 1;
    }
}
static FILE *OUT;

/*  Ordered output.  A finished chunk leaves its sorted hits in its slot; the writer (whichever
      thread holds Lock) takes slots in job order and merges them into Pend, the not yet written
      hits of the current sequence.  A hit is owned by the chunk containing its anchor but may
      start up to FLANK before that chunk, so a pending hit is written once it starts before
      the next chunk's start - FLANK.  Workers may run at most AHEAD jobs ahead of the writer.  */

#define AHEAD_PER_THREAD 32

typedef struct {
    int    ready;
    char  *buf;            //  the chunk's PAF lines, in sorted order
    Rec   *rec;
    int    nrec;
    int    left;           //  lines not yet written
} Slot;

static Slot *Slots;
static int   NextWrite, Ahead;
static Rec  *Pend, *PTmp;  static int NPend, PCap;


static void radix_sort(Seed *a, Seed *t, int64 n, int bits)
{
    int64 cnt[4096];
    int64 i, s, c;
    int   sh, d, np;
    Seed *x;

    np = 0;
    for (sh = 0; sh < bits; sh += 12) {
        memset(cnt, 0, sizeof(cnt));
        for (i = 0; i < n; i++)
            cnt[(a[i] >> sh) & 4095] += 1;
        s = 0;
        for (d = 0; d < 4096; d++) {
            c = cnt[d];
            cnt[d] = s;
            s += c;
        }
        for (i = 0; i < n; i++)
            t[cnt[(a[i] >> sh) & 4095]++] = a[i];
        x = a;
        a = t;
        t = x;
        np += 1;
    }
    if (np & 1)                    //  result is in the scratch array: copy back
        memcpy(t, a, sizeof(Seed) * n);
}

static void out_printf(Work *w, const char *fmt, ...)
#ifdef __GNUC__
    __attribute__((format(printf, 2, 3)))
#endif
;

static void out_printf(Work *w, const char *fmt, ...)
{
    va_list ap;

    if (w->ocap - w->olen < 4096) {
        w->ocap = 2 * w->ocap + 65536;
        w->out  = Realloc(w->out, w->ocap, "output");
    }
    va_start(ap, fmt);
    w->olen += vsnprintf(w->out + w->olen, w->ocap - w->olen, fmt, ap);
    va_end(ap);
}

static void out_reserve(Work *w, int64 n)
{
    if (w->ocap - w->olen < n + 4096) {
        w->ocap = 2 * w->ocap + n + 65536;
        w->out  = Realloc(w->out, w->ocap, "output");
    }
}

static int CAND_SORT(const void *x, const void *y)
{
    const Cand *a, *b;

    a = x;
    b = y;
    if (a->cover != b->cover)
        return b->cover - a->cover;
    if (a->gbeg < b->gbeg)
        return -1;
    return a->gbeg > b->gbeg;
}

//  Collect candidates from seeds sorted by (bin, gpos): windows of bins (b, b+1)

static void find_runs(Work *w, Seed *s, int64 n, int strand, int64 cbeg, int64 *pnc)
{
    int64  nc, i, j, k, m, p, q, r, t, u;
    uint64 bin;
    Seed  *win;
    int    cover, bstr, str, samp;
    int64  cend, banc, sbeg, g, x, lo, hi, mb;
    uint64 sm;
    Cand  *c;

    nc  = *pnc;
    win = w->tmp;     //  scratch for the merged window (tmp is free after sorting)
    i   = 0;
    while (i < n) {
        bin = S_BIN(s[i]);
        j = i;
        while (j < n && S_BIN(s[j]) == bin)
            j++;
        k = j;
        while (k < n && S_BIN(s[k]) == bin + 1)
            k++;

        //  Merge [i,j) and [j,k) by genome position  (if next bin empty, just [i,j))

        m = 0;
        p = i;
        q = j;
        while (p < j || q < k) {
            if (q >= k || (p < j && S_GPOS(s[p]) <= S_GPOS(s[q])))
                win[m++] = s[p++];
            else
                win[m++] = s[q++];
        }

        //  Cut into runs: a run ends at a seed gap or where its seeds leave the consensus
        //  (consecutive consensus in Lib, such as X_LTR and X_I, can share a diagonal)

        r = 0;
        while (r < m) {
            x  = s_lpos(win[r], strand);
            lo = LSeq[lib_of(x)].off;
            hi = lo + LSeq[lib_of(x)].len;
            t  = r + 1;
            while (t < m && (int64) S_GPOS(win[t]) - (int64) S_GPOS(win[t - 1]) <= SEED_GAP) {
                x = s_lpos(win[t], strand);
                if (x < lo || x >= hi)
                    break;
                t++;
            }

            //  coverage, guaranteed matching bases (sm: sampled positions from mb on) and best
            //  anchor (longest stretch of consecutive seeds on one diagonal)

            cover = 0;
            samp  = 0;
            sm    = 0;
            mb    = (int64) S_GPOS(win[r]);
            cend  = -1;
            bstr  = 0;
            str   = 0;
            banc  = r;
            sbeg  = r;
            for (u = r; u < t; u++) {
                g = (int64) S_GPOS(win[u]);
                if (g >= cend)
                    cover += KMER;
                else if (g + KMER > cend)
                    cover += (int) (g + KMER - cend);
                if (g + KMER > cend)
                    cend = g + KMER;
                if (MIN_SAMP > 0) {
                    if (g - mb >= 64) {
                        samp += __builtin_popcountll(sm);
                        sm    = 0;
                    } else if (g > mb) {
                        samp += __builtin_popcountll(sm & ((((uint64) 1) << (g - mb)) - 1));
                        sm  >>= g - mb;
                    }
                    mb  = g;
                    sm |= PMask[S_PAT(win[u])];
                }

                if (u > r && S_DIAG(win[u]) == S_DIAG(win[u - 1]) && g == (int64) S_GPOS(win[u - 1]) + 1) {
                    str += 1;
                } else {
                    str  = 1;
                    sbeg = u;
                }
                if (str > bstr) {
                    bstr = str;
                    banc = sbeg;
                }
            }

            samp += __builtin_popcountll(sm);
            if (cover >= MIN_COVER && samp >= MIN_SAMP) {
                if (nc >= w->ccap) {
                    w->ccap = 2 * w->ccap + 1024;
                    w->cand = Realloc(w->cand, sizeof(Cand) * w->ccap, "cand");
                }
                c = w->cand + nc++;
                c->strand = strand;
                c->cover  = cover;
                c->gbeg   = cbeg + (int64) S_GPOS(win[r]);
                c->gend   = cbeg + (int64) S_GPOS(win[t - 1]) + KMER;
                c->ganc   = cbeg + (int64) S_GPOS(win[banc]);
                c->lanc   = s_lpos(win[banc], strand);
            }
            r = t;
        }
        i = j;
    }
    *pnc = nc;
}

static void ab_reserve(Work *w, int n)
{
    if (n <= w->abcap)
        return;
    w->abcap = n + n / 2 + 1024;
    w->abuf  = Realloc(w->abuf, w->abcap, "ext buf");
    w->bbuf  = Realloc(w->bbuf, w->abcap, "ext buf");
}

/*  Copy bases [from,to) of a source walked from p in direction dir (+1/-1), optionally
      complemented, into buf, removing the MASKED flag.                                  */

static void fetch(uint8 *buf, int from, int to, const uint8 *p, int dir, int cmp)
{
    int i;

    if (cmp) {
        for (i = from; i < to; i++)
            buf[i] = comp[BASE(p[dir * i])];
    } else {
        for (i = from; i < to; i++)
            buf[i] = BASE(p[dir * i]);
    }
}

//  Append an operation to the CIGAR of extension side (0 right, 1 left), merging with the last one

static inline void cig_push(Work *w, int side, int op, int len)
{
    int n;

    n = w->ncig[side];
    if (n > 0 && (int) (w->cig[side][n - 1] & 0xf) == op) {
        w->cig[side][n - 1] += (uint32) len << 4;
        return;
    }
    if (n >= w->cgcap[side]) {
        w->cgcap[side] = 2 * w->cgcap[side] + 256;
        w->cig[side]  = Realloc(w->cig[side], sizeof(uint32) * w->cgcap[side], "cigar");
    }
    w->cig[side][n] = ((uint32) len << 4) | (uint32) op;
    w->ncig[side]   = n + 1;
}

/*  SIMD extension with ksw2 (extz2, extension-only mode with Z-drop = XDROP) of the genome
      walked from a (direction adir, alen bases) against the library walked from b (direction
      bdir, blen bases, complemented if bcmp).  Only the current window is copied; the window
      is grown (x4) only if the alignment is still alive at its edge.  Matches, mismatches and
      gap opens are counted from the CIGAR; with -c the =/X/I/D operations are kept in
      w->cig[side] (in the order of the extension).                                           */

static Ext extend_ksw(Work *w, int side, const uint8 *a, int adir, int alen,
                                         const uint8 *b, int bdir, int bcmp, int blen)
{
    Ext        best;
    ksw_extz_t ez;
    int        win, qa, tb, na, nb;
    int        i, j, k, x, op, len, mat, mis, gapo, cols, eq;
    uint8     *qs, *ts;

    memset(&best, 0, sizeof(best));
    w->ncig[side] = 0;
    if (alen <= 0 || blen <= 0)
        return best;

    memset(&ez, 0, sizeof(ez));
    win = KSW_WIN0;
    na  = nb = 0;
    while (1) {
        qa = (alen < win) ? alen : win;
        tb = (blen < win) ? blen : win;
        ab_reserve(w, (qa > tb ? qa : tb) + 1);
        fetch(w->abuf, na, qa, a, adir, 0);
        fetch(w->bbuf, nb, tb, b, bdir, bcmp);
        na = qa;
        nb = tb;
        ksw_extz2_sse(w->km, qa, w->abuf, tb, w->bbuf, 5, KMAT, GAP_OPEN, GAP_EXT, BAND, XDROP, 0,
                      KSW_EZ_EXTZ_ONLY, &ez);
        if (ez.zdropped || (qa == alen && tb == blen)
                        || (ez.max_q < qa - 1 - BAND && ez.max_t < tb - 1 - BAND))
            break;
        win *= 4;
    }

    if (ez.max_q >= 0 && ez.max_t >= 0 && (int) ez.max > 0) {
        qs = w->abuf;
        ts = w->bbuf;
        i = j = mat = mis = gapo = cols = 0;
        for (k = 0; k < ez.n_cigar; k++) {
            op  = ez.cigar[k] & 0xf;
            len = ez.cigar[k] >> 4;
            if (op == KSW_CIGAR_MATCH) {
                for (x = 0; x < len; x++) {
                    eq = (qs[i + x] == ts[j + x] && qs[i + x] < 4);
                    if (eq)
                        mat += 1;
                    else
                        mis += 1;
                    if (KEEP_OPS)
                        cig_push(w, side, eq ? OP_EQ : OP_X, 1);
                }
                i += len;
                j += len;
            } else if (op == KSW_CIGAR_INS) {      //  consumes the genome (query)
                i += len;
                gapo += 1;
                if (KEEP_OPS)
                    cig_push(w, side, OP_INS, len);
            } else {                               //  consumes the library (target)
                j += len;
                gapo += 1;
                if (KEEP_OPS)
                    cig_push(w, side, OP_DEL, len);
            }
            cols += len;
        }
        best.score = ez.max;
        best.alen  = ez.max_q + 1;
        best.blen  = ez.max_t + 1;
        best.mat   = mat;
        best.mis   = mis;
        best.gapo  = gapo;
        best.cols  = cols;
    }
    kfree(w->km, ez.cigar);
    return best;
}

/*  Assemble the CIGAR of a hit into w->cstr.  In genome order a hit is the reversed left
      extension, the seed (=/X per base) and the right extension.  For the - strand PAF writes the
      CIGAR along the target's forward strand, i.e. reversed: reversed right, seed, left.       */

static void cstr_emit(Work *w, int64 *pn, int *lop, int *llen, int op, int len)
{
    int64 n;

    if (op == *lop) {
        *llen += len;
        return;
    }
    if (*llen > 0) {
        n = *pn;
        if (w->cscap - n < 32) {
            w->cscap = 2 * w->cscap + 4096;
            w->cstr  = Realloc(w->cstr, w->cscap, "cigar string");
        }
        n += sprintf(w->cstr + n, "%d%c", *llen, OP_CHAR[*lop]);
        *pn = n;
    }
    *lop  = op;
    *llen = len;
}

static void build_cigar(Work *w, int strand, int64 ga, int64 la)
{
    int64 n;
    int   k, j, lop, llen, first, second;
    uint8 gb, lb;

    first  = strand ? 0 : 1;     //  side emitted reversed before the seed
    second = 1 - first;          //  side emitted forward after the seed
    n      = 0;
    lop    = -1;
    llen   = 0;
    for (k = w->ncig[first] - 1; k >= 0; k--)
        cstr_emit(w, &n, &lop, &llen, w->cig[first][k] & 0xf, w->cig[first][k] >> 4);
    for (k = 0; k < KMER; k++) {      //  the seed: spaced seeds may have mismatches
        j  = strand ? KMER - 1 - k : k;
        gb = BASE(w->gen[ga + j]);
        lb = strand ? comp[BASE(Lib[la + KMER - 1 - j])] : BASE(Lib[la + j]);
        cstr_emit(w, &n, &lop, &llen, gb == lb ? OP_EQ : OP_X, 1);
    }
    for (k = 0; k < w->ncig[second]; k++)
        cstr_emit(w, &n, &lop, &llen, w->cig[second][k] & 0xf, w->cig[second][k] >> 4);
    cstr_emit(w, &n, &lop, &llen, -2, 0);     //  flush
    if (w->cscap == 0) {
        w->cscap = 4096;
        w->cstr  = Malloc(w->cscap, "cigar string");
    }
    w->cstr[n] = 0;
}

/*  The hit's alignment as M/I/D ops, each len << 2 | op (M 0, I 1, D 2), in the same order as
      the CIGAR (along the consensus forward strand); mismatches are within M.                 */

static void ops_emit(Work *w, int *lop, int64 *llen, int op, int64 len)
{
    if (op == OP_EQ || op == OP_X)
        op = 0;
    if (op == *lop) {
        *llen += len;
        return;
    }
    if (*llen > 0) {
        if (w->nops >= w->opcap) {
            w->opcap = 2 * w->opcap + 256;
            w->ops   = Realloc(w->ops, sizeof(int64) * w->opcap, "ops");
        }
        w->ops[w->nops++] = (*llen << 2) | *lop;
    }
    *lop  = op;
    *llen = len;
}

static void build_ops(Work *w, int strand)
{
    int   k, lop, first, second;
    int64 llen;

    first  = strand ? 0 : 1;
    second = 1 - first;
    w->nops = 0;
    lop  = -1;
    llen = 0;
    for (k = w->ncig[first] - 1; k >= 0; k--)
        ops_emit(w, &lop, &llen, w->cig[first][k] & 0xf, w->cig[first][k] >> 4);
    ops_emit(w, &lop, &llen, 0, KMER);
    for (k = 0; k < w->ncig[second]; k++)
        ops_emit(w, &lop, &llen, w->cig[second][k] & 0xf, w->cig[second][k] >> 4);
    ops_emit(w, &lop, &llen, -2, 0);
}

//  .1tea record of a hit in the chunk's output buffer (int64 fields, then the ops)

enum { T_SEQ, T_GB, T_GE, T_LIB, T_LB, T_LE, T_STRAND, T_SCORE, T_MAT, T_MIS, T_INS, T_DEL, T_COVER,
       T_NOPS, T_NFIELD };

#define PF1 24     //  prefetch distance for Kidx
#define PF2  8     //  prefetch distance for Kpos

static void process_chunk(Work *w, int sq, int64 beg, int64 end)
{
    GScaff *S;
    Seq    *L;
    char   *sname;
    int     dk;
    const uint8 *Gen;
    int64   slen, cbeg, cown, cend, clen, fbeg, fend;
    uint64  mask, f, r, gk, lo, d;
    int     sh, v, pass, bits, lid, dup, h, score, q;
    int64   i, g, lastm, n, last, nc, ci, nalign;
    uint32 *xf, *xr, *xs;
    uint32  xk, ka, kb, p32;
    uint8   c;
    Seed   *sp;
    Cand   *cd;
    Hit    *hx;
    int64   ga, la, lexp, dd, pb, pe, dom, p;
    double  fr;
    float   thr, cv;
    int64   bbeg, blen;
    int64   lstart, lstop, gstart, gstop;
    int64   ra, rb, lal, lbl;
    Ext     R, Lf;
    int     amat, ascore, j;
    uint8   gb, lb;
    int64   o0, *tx;
    Rec    *rc;

    //  0. Fetch the chunk with flanks: positions are scaffold coordinates.  Seeds come from
    //     [cbeg, cend), hits are reported if their anchor is in [cbeg, cown), and extension
    //     runs into the flanks, which are long enough that it never runs out of sequence.

    w->olen = 0;
    w->nrec = 0;
    if (sq >= Genome.nscaff) {          //  a decoy window: the whole of it, reversed
        dk    = sq - Genome.nscaff;
        sname = Dec[dk].name;
        slen  = end - beg;
        cbeg  = fbeg = 0;
        cown  = cend = fend = slen;
    } else {
        dk    = -1;
        S     = Genome.scf + sq;
        sname = S->name;
        slen  = S->slen;
        cbeg  = beg;                    //  owned region [cbeg, cown)
        cown  = end;
        cend  = (end + OVERLAP < slen) ? end + OVERLAP : slen;
        fbeg  = (cbeg > FLANK) ? cbeg - FLANK : 0;
        fend  = (cend + FLANK < slen) ? cend + FLANK : slen;
    }
    if (fend - fbeg > w->gcap) {
        w->gcap = fend - fbeg;
        w->gbuf = Realloc(w->gbuf, w->gcap + 1, "chunk");
        w->pbuf = Realloc(w->pbuf, w->gcap / 4 + 8, "chunk");
    }
    if (dk >= 0) {
        gdb_fetch(&Genome, Dec[dk].seq, Dec[dk].beg, Dec[dk].end, w->gbuf, w->pbuf);
        for (i = 0; i < slen / 2; i++) {
            c = w->gbuf[i];
            w->gbuf[i] = w->gbuf[slen - 1 - i];
            w->gbuf[slen - 1 - i] = c;
        }
    } else
        gdb_fetch(&Genome, sq, fbeg, fend, w->gbuf, w->pbuf);
    w->nmask += dust_mask(w->gbuf, fend - fbeg);
    w->gen = w->gbuf - fbeg;
    Gen    = w->gen;
    mask = (((uint64) 1) << (2 * KMER)) - 1;
    sh   = 2 * (KMER - 1);

    //  1. Seeds.  First the key of each seed at each chunk position (~0 if none; seed q forward
    //     at xbuf[2q*clen], reverse at xbuf[(2q+1)*clen]), then lookups with software prefetch of
    //     the index (Kidx) and position lists (Kpos), which are random accesses.  The hits of all
    //     seeds of one strand are pooled, so seeds of different patterns join the same runs.

    clen = cend - cbeg;
    if (clen > w->xcap) {
        w->xcap = clen;
        w->xbuf = Realloc(w->xbuf, sizeof(uint32) * 2 * NPAT * clen, "kmer codes");
    }

    f = r = 0;
    v = 0;
    lastm = -1;
    for (i = cbeg; i < cend; i++) {
        c = BASE(Gen[i]);
        g = i - KMER + 1 - cbeg;
        if (c > 3) {
            v = 0;
            f = r = 0;
        } else {
            if (Gen[i] & MASKED)
                lastm = i;
            f = ((f << 2) | c) & mask;
            r = (r >> 2) | (((uint64) (3 - c)) << sh);
            v += 1;
        }
        if (g < 0)
            continue;
        for (q = 0; q < NPAT; q++) {
            xf = w->xbuf + 2 * q * clen;
            xr = xf + clen;
            if (c > 3 || v < KMER || lastm > i - KMER) {
                xf[g] = xr[g] = ~0u;
            } else {
                xf[g] = seed_key(f, q);
                xr[g] = seed_key(r, q);
            }
        }
    }
    for (q = 0; q < NPAT; q++) {
        xf = w->xbuf + 2 * q * clen;
        xr = xf + clen;
        for (g = (clen - KMER + 1 > 0 ? clen - KMER + 1 : 0); g < clen; g++)
            xf[g] = xr[g] = ~0u;
    }

    bits = GBITS + 64 - __builtin_clzll((uint64) LibLen + CHUNK + OVERLAP + 2);
    lo   = (1ull << BIN_BITS) - 1;
    last = clen - KMER + 1;
    w->ncand = 0;
    for (pass = 0; pass < 2; pass++) {
        n = 0;
        for (q = 0; q < NPAT; q++) {
            xs = w->xbuf + (2 * q + pass) * clen;
            for (g = 0; g < last; g++) {
                if (g + PF1 < last && xs[g + PF1] != ~0u)
                    __builtin_prefetch(Kidx + xs[g + PF1]);
                if (g + PF2 < last && xs[g + PF2] != ~0u)
                    __builtin_prefetch(Kpos + Kidx[xs[g + PF2]]);
                xk = xs[g];
                if (xk == ~0u)
                    continue;
                ka = Kidx[xk];
                kb = Kidx[xk + 1];
                if (kb == ka || kb - ka > (uint32) FREQ)
                    continue;
                if (n + (kb - ka) > w->scap) {
                    w->scap  = 2 * (n + (kb - ka)) + 1000000;
                    w->seeds = Realloc(w->seeds, sizeof(Seed) * w->scap, "seeds");
                    w->tmp   = Realloc(w->tmp,   sizeof(Seed) * w->scap, "seeds");
                }
                sp = w->seeds + n;
                gk = (((uint64) g) << BIN_BITS) | (((uint64) q) << 62);
                if (pass == 0) {
                    for (p32 = ka; p32 < kb; p32++) {
                        d = (uint64) ((int64) Kpos[p32] - g + DOFF);
                        *sp++ = ((d >> BIN_BITS) << (GBITS + BIN_BITS)) | gk | (d & lo);
                    }
                } else {
                    for (p32 = ka; p32 < kb; p32++) {
                        d = (uint64) ((int64) Kpos[p32] + g);
                        *sp++ = ((d >> BIN_BITS) << (GBITS + BIN_BITS)) | gk | (d & lo);
                    }
                }
                n += kb - ka;
            }
        }
        w->nseed += n;

        //  2. Sort and find candidate runs

        radix_sort(w->seeds, w->tmp, n, bits);
        nc = w->ncand;
        find_runs(w, w->seeds, n, pass, cbeg, &nc);
        w->ncand = nc;
    }

    nc = w->ncand;
    qsort(w->cand, nc, sizeof(Cand), CAND_SORT);

    //  3. Align candidates

    blen = cend - cbeg + 200000;
    if (blen > w->bcap) {
        w->bcap = blen;
        w->best = Realloc(w->best, sizeof(float) * blen, "best");
    }
    bbeg = cbeg - 100000;               //  best[] covers [bbeg, bbeg+blen)
    memset(w->best, 0, sizeof(float) * blen);

    w->nhit = 0;
    for (h = 0; h < w->ntouch; h++)
        w->lhead[w->touched[h]] = -1;
    w->ntouch = 0;

    nalign = 0;
    for (ci = 0; ci < nc; ci++) {
        cd  = w->cand + ci;
        lid = lib_of(cd->lanc);
        L   = LSeq + lid;
        ga  = cd->ganc;
        la  = cd->lanc;

        //  Anchor must lie entirely inside the consensus

        if (la + KMER > L->off + L->len)
            continue;

        //  (a) anchor already inside an alignment to the same consensus & strand on a close diagonal

        dup = 0;
        for (h = w->lhead[lid]; h >= 0; h = w->hits[h].next) {
            hx = w->hits + h;
            if (hx->strand != cd->strand || ga < hx->gb || ga >= hx->ge)
                continue;
            fr = (double) (ga - hx->gb) / (double) (hx->ge - hx->gb);
            if (cd->strand == 0)
                lexp = hx->lb + (int64) (fr * (hx->le - hx->lb));
            else
                lexp = hx->le - (int64) (fr * (hx->le - hx->lb));
            dd = (la - L->off) - lexp;
            if (dd < 0)
                dd = -dd;
            if (dd <= 50 + (hx->ge - hx->gb) / 10) {
                dup = 1;
                break;
            }
        }
        if (dup)
            continue;

        //  (b) dominated by stronger aligned candidates

        pb = cd->gbeg - bbeg;
        pe = cd->gend - bbeg;
        if (pb < 0)
            pb = 0;
        if (pe > blen)
            pe = blen;
        thr = 2.0f * cd->cover;
        dom = 0;
        for (p = pb; p < pe; p++)
            if (w->best[p] >= thr)
                dom += 1;
        if (pe > pb && dom >= DOMINATE * (pe - pb))
            continue;

        //  (c) extend both ways

        lstart = L->off;                //  consensus bounds (global)
        lstop  = L->off + L->len;
        gstart = fbeg;                  //  genome bounds: the fetched sequence
        gstop  = fend;
        if (cd->strand == 0) {
            //  right: genome ga+K.. up, lib la+K.. up
            rb = lstop - (la + KMER);
            ra = gstop - (ga + KMER);
            if (ra > rb + rb / 2 + 100)
                ra = rb + rb / 2 + 100;
            R = extend_ksw(w, 0, Gen + ga + KMER, 1, (int) ra, Lib + la + KMER, 1, 0, (int) rb);

            //  left: genome ga-1 down, lib la-1 down
            lbl = la - lstart;
            lal = ga - gstart;
            if (lal > lbl + lbl / 2 + 100)
                lal = lbl + lbl / 2 + 100;
            Lf = extend_ksw(w, 1, Gen + ga - 1, -1, (int) lal, Lib + la - 1, -1, 0, (int) lbl);
        } else {
            //  genome forward <-> library backward, complemented
            //  right: genome ga+K.. up, lib la-1 down (comp)
            rb = la - lstart;
            ra = gstop - (ga + KMER);
            if (ra > rb + rb / 2 + 100)
                ra = rb + rb / 2 + 100;
            R = extend_ksw(w, 0, Gen + ga + KMER, 1, (int) ra, Lib + la - 1, -1, 1, (int) rb);

            //  left: genome ga-1 down, lib la+K up (comp)
            lbl = lstop - (la + KMER);
            lal = ga - gstart;
            if (lal > lbl + lbl / 2 + 100)
                lal = lbl + lbl / 2 + 100;
            Lf = extend_ksw(w, 1, Gen + ga - 1, -1, (int) lal, Lib + la + KMER, 1, 1, (int) lbl);
        }
        nalign += 1;

        //  score the seed itself: a spaced seed may contain mismatches

        amat   = 0;
        ascore = 0;
        for (j = 0; j < KMER; j++) {
            gb = BASE(Gen[ga + j]);
            lb = cd->strand ? comp[BASE(Lib[la + KMER - 1 - j])] : BASE(Lib[la + j]);
            ascore += KMAT[gb * 5 + lb];
            amat   += (gb == lb);
        }
        score = ascore + R.score + Lf.score;
        if (score < MIN_SCORE)
            continue;

        if (w->nhit >= w->hcap) {
            w->hcap = 2 * w->hcap + 1024;
            w->hits = Realloc(w->hits, sizeof(Hit) * w->hcap, "hits");
        }
        hx = w->hits + w->nhit;
        hx->lib    = lid;
        hx->strand = cd->strand;
        hx->score  = score;
        hx->mat    = amat + R.mat + Lf.mat;
        hx->mis    = (KMER - amat) + R.mis + Lf.mis;
        hx->gapo   = R.gapo + Lf.gapo;
        hx->cols   = KMER + R.cols + Lf.cols;
        hx->cover  = cd->cover;
        hx->gb     = ga - Lf.alen;
        hx->ge     = ga + KMER + R.alen;
        if (cd->strand == 0) {
            hx->lb = (la - L->off) - Lf.blen;
            hx->le = (la - L->off) + KMER + R.blen;
        } else {
            hx->lb = (la - L->off) - R.blen;
            hx->le = (la - L->off) + KMER + Lf.blen;
        }
        if (w->lhead[lid] < 0)
            w->touched[w->ntouch++] = lid;
        hx->next = w->lhead[lid];
        w->lhead[lid] = w->nhit++;

        pb = hx->gb - bbeg;
        pe = hx->ge - bbeg;
        if (pb < 0)
            pb = 0;
        if (pe > blen)
            pe = blen;
        cv = (float) cd->cover;
        for (p = pb; p < pe; p++)
            if (w->best[p] < cv)
                w->best[p] = cv;

        //  Report only if the anchor is in the owned part of the chunk

        if (ga < cbeg || ga >= cown)
            continue;
        o0 = w->olen;
        if (TEA != NULL) {
            build_ops(w, cd->strand);
            out_reserve(w, sizeof(int64) * (T_NFIELD + w->nops) + 8);
            tx = (int64 *) (w->out + w->olen);
            tx[T_SEQ]    = sq;
            tx[T_GB]     = hx->gb;
            tx[T_GE]     = hx->ge;
            tx[T_LIB]    = hx->lib;
            tx[T_LB]     = hx->lb;
            tx[T_LE]     = hx->le;
            tx[T_STRAND] = cd->strand;
            tx[T_SCORE]  = hx->score;
            tx[T_MAT]    = hx->mat;
            tx[T_MIS]    = hx->mis;
            tx[T_INS]    = (hx->ge - hx->gb) - hx->mat - hx->mis;
            tx[T_DEL]    = (hx->le - hx->lb) - hx->mat - hx->mis;
            tx[T_COVER]  = hx->cover;
            tx[T_NOPS]   = w->nops;
            memcpy(tx + T_NFIELD, w->ops, sizeof(int64) * w->nops);
            w->olen += sizeof(int64) * (T_NFIELD + w->nops);
        } else {
        out_printf(w, "%s\t%lld\t%lld\t%lld\t%c\t%s\t%d\t%lld\t%lld\t%d\t%d\t255"
                      "\tAS:i:%d\tid:f:%.4f\tde:f:%.4f\tcv:i:%d\tmm:i:%d\tni:i:%lld\tnd:i:%lld",
                   sname, (long long) slen, (long long) hx->gb, (long long) hx->ge,
                   cd->strand ? '-' : '+', L->name, L->len, (long long) hx->lb, (long long) hx->le,
                   hx->mat, hx->cols,
                   hx->score, (double) hx->mat / hx->cols,
                   (double) (hx->mis + hx->gapo) / (hx->mat + hx->mis + hx->gapo), hx->cover,
                   hx->mis, (long long) ((hx->ge - hx->gb) - hx->mat - hx->mis),
                   (long long) ((hx->le - hx->lb) - hx->mat - hx->mis));
        if (CIGAR_OUT) {
            build_cigar(w, cd->strand, cd->ganc, cd->lanc);
            out_reserve(w, (int64) strlen(w->cstr) + 16);
            out_printf(w, "\tcg:Z:%s", w->cstr);
        }
        out_printf(w, "\n");
        }
        if (w->nrec >= w->rcap) {
            w->rcap = 2 * w->rcap + 1024;
            w->rec  = Realloc(w->rec, sizeof(Rec) * w->rcap, "hits");
        }
        rc = w->rec + w->nrec++;
        rc->gb     = hx->gb;
        rc->ge     = hx->ge;
        rc->lb     = hx->lb;
        rc->strand = hx->strand;
        rc->lib    = hx->lib;
        rc->le     = hx->le;
        rc->score  = hx->score;
        rc->cover  = hx->cover;
        rc->line   = (char *) o0;   //  offset for now: the buffer may move while it grows
        rc->len    = (int) (w->olen - o0);
        if (sq < Genome.nscaff) {
            w->nhits += 1;
            w->nhbp  += hx->ge - hx->gb;
        } else
            w->ndec += 1;
    }
    w->nalign += nalign;
}

static int rec_cmp(const void *x, const void *y)
{
    const Rec *a, *b;
    int        c;

    a = x;
    b = y;
    if (a->gb != b->gb)
        return a->gb < b->gb ? -1 : 1;
    if (a->ge != b->ge)
        return a->ge < b->ge ? -1 : 1;
    if (a->strand != b->strand)
        return a->strand - b->strand;
    if (a->lib != b->lib)
        return a->lib - b->lib;
    if (a->lb != b->lb)
        return a->lb < b->lb ? -1 : 1;
    if (a->le != b->le)
        return a->le < b->le ? -1 : 1;
    if (a->score != b->score)
        return b->score - a->score;
    if (a->cover != b->cover)
        return b->cover - a->cover;
    c = memcmp(a->line, b->line, a->len < b->len ? a->len : b->len);
    if (c != 0)
        return c;
    return a->len - b->len;
}

//  Sort the chunk's hits and move their lines, in order, into a buffer of the job's slot

static void make_slot(Work *w, int j)
{
    Slot  *sl;
    int64  n;
    int    i;

    for (i = 0; i < w->nrec; i++)
        w->rec[i].line = w->out + (int64) w->rec[i].line;
    qsort(w->rec, w->nrec, sizeof(Rec), rec_cmp);

    sl = Slots + j;
    sl->nrec = w->nrec;
    sl->left = w->nrec;
    sl->buf  = Malloc(w->olen + 1, "output");
    sl->rec  = Malloc(sizeof(Rec) * (w->nrec + 1), "output");
    n = 0;
    for (i = 0; i < w->nrec; i++) {
        sl->rec[i] = w->rec[i];
        memcpy(sl->buf + n, w->rec[i].line, w->rec[i].len);
        sl->rec[i].line = sl->buf + n;
        sl->rec[i].slot = j;
        n += w->rec[i].len;
    }
}

/*  .1tea: TEaln's ONEcode output.  Genome sequences (S) and library consensus (Q) with their
      lengths come first; then hits (A, in genome order).
      A hit's alignment is kept as M/I/D ops (G: len << 2 | op, M 0, I 1, D 2, along the
      consensus forward strand as in the PAF CIGAR); mismatches lie within M blocks and are
      recovered from the sequences (TEkit paf -c).                                             */

static char *TeaSchemaText =
    "1 3 def 1 0                 schema for TEaln hits\n"
    ".\n"
    "P 3 tea                     TEaln hits of a genome against a TE library\n"
    "O K 4 3 INT 3 INT 3 INT 3 INT   scoring: match, mismatch, gap open, gap extension\n"
    "O S 1 6 STRING              genome sequence: name\n"
    "D L 1 3 INT                 length (of a genome sequence or a library consensus)\n"
    "O Q 1 6 STRING              library consensus: name\n"
    "O A 6 3 INT 3 INT 3 INT 3 INT 3 INT 3 INT   hit: sequence, beg, end, consensus, beg, end (0-based)\n"
    "D R 0                       hit on the reverse strand\n"
    "D X 1 3 INT                 alignment score (AS)\n"
    "D N 4 3 INT 3 INT 3 INT 3 INT   matches, mismatches, inserted (genome) bases, deleted (consensus) bases\n"
    "D G 1 8 INT_LIST            alignment as M/I/D ops: len << 2 | op, M 0, I 1, D 2\n"
    "D W 1 3 INT                 seed cover (cv)\n"
    ;

static OneSchema *TeaSchema;

static void tea_header(int argc, char *argv[], char *gpath, char *lpath)
{
    char  *cmd, *ga, *la;
    int64  n;
    int    i;

    n = 1;
    for (i = 0; i < argc; i++)
        n += (int64) strlen(argv[i]) + 1;
    cmd = Malloc(n, "command line");
    cmd[0] = 0;
    for (i = 0; i < argc; i++) {
        strcat(cmd, argv[i]);
        if (i + 1 < argc)
            strcat(cmd, " ");
    }
    oneAddProvenance(TEA, "TEaln", TEALN_VERSION, "%s", cmd);
    ga = (strcmp(gpath, "-") == 0) ? NULL : realpath(gpath, NULL);  //  absolute, for TEano run elsewhere
    la = (strcmp(lpath, "-") == 0) ? NULL : realpath(lpath, NULL);
    oneAddReference(TEA, ga != NULL ? ga : gpath, Genome.nscaff);
    oneAddReference(TEA, la != NULL ? la : lpath, NLib);
    free(ga);
    free(la);
    free(cmd);
    oneInt(TEA, 0) = MATCH;             //  for TEano, which rescores trimmed fragments
    oneInt(TEA, 1) = MISMATCH;
    oneInt(TEA, 2) = GAP_OPEN;
    oneInt(TEA, 3) = GAP_EXT;
    oneWriteLine(TEA, 'K', 0, NULL);
    for (i = 0; i < Genome.nscaff; i++) {
        oneWriteLine(TEA, 'S', (int64) strlen(Genome.scf[i].name), Genome.scf[i].name);
        oneInt(TEA, 0) = Genome.scf[i].slen;
        oneWriteLine(TEA, 'L', 0, NULL);
    }
    for (i = 0; i < NDec; i++) {        //  decoy windows, as sequences after the genome's
        oneWriteLine(TEA, 'S', (int64) strlen(Dec[i].name), Dec[i].name);
        oneInt(TEA, 0) = Dec[i].end - Dec[i].beg;
        oneWriteLine(TEA, 'L', 0, NULL);
    }
    for (i = 0; i < NLib; i++) {
        oneWriteLine(TEA, 'Q', (int64) strlen(LSeq[i].name), LSeq[i].name);
        oneInt(TEA, 0) = LSeq[i].len;
        oneWriteLine(TEA, 'L', 0, NULL);
    }
}

//  Write one hit (a PAF line, or an A object and its lines), freeing its slot once all its
//  lines are out

static void out_rec(Rec *r)
{
    int64 *x;
    Slot  *sl;

    if (TEA != NULL) {
        x = (int64 *) r->line;
        oneInt(TEA, 0) = x[T_SEQ];
        oneInt(TEA, 1) = x[T_GB];
        oneInt(TEA, 2) = x[T_GE];
        oneInt(TEA, 3) = x[T_LIB];
        oneInt(TEA, 4) = x[T_LB];
        oneInt(TEA, 5) = x[T_LE];
        oneWriteLine(TEA, 'A', 0, NULL);
        if (x[T_STRAND])
            oneWriteLine(TEA, 'R', 0, NULL);
        oneInt(TEA, 0) = x[T_SCORE];
        oneWriteLine(TEA, 'X', 0, NULL);
        oneInt(TEA, 0) = x[T_MAT];
        oneInt(TEA, 1) = x[T_MIS];
        oneInt(TEA, 2) = x[T_INS];
        oneInt(TEA, 3) = x[T_DEL];
        oneWriteLine(TEA, 'N', 0, NULL);
        oneWriteLine(TEA, 'G', x[T_NOPS], x + T_NFIELD);
        oneInt(TEA, 0) = x[T_COVER];
        oneWriteLine(TEA, 'W', 0, NULL);
    } else
        fwrite(r->line, 1, r->len, OUT);
    sl = Slots + r->slot;
    if (--sl->left == 0) {
        free(sl->buf);
        free(sl->rec);
        sl->buf = NULL;
        sl->rec = NULL;
    }
}

//  Write pending hits starting before lim (all if lim < 0), freeing slots whose lines are all out

static void write_pending(int64 lim)
{
    int   i, k;

    for (i = 0; i < NPend; i++) {
        if (lim >= 0 && Pend[i].gb >= lim)
            break;
        out_rec(Pend + i);
    }
    for (k = 0; i + k < NPend; k++)
        Pend[k] = Pend[i + k];
    NPend = k;
}

//  Called with Lock held: write out every slot that is next in job order

static void drain(void)
{
    Slot *sl;
    Rec  *a, *b, *t;
    int   na, nb, n, p, q, j;

    while (NextWrite < NJobs && Slots[NextWrite].ready) {
        j  = NextWrite;
        sl = Slots + j;
        if (sl->nrec == 0) {
            free(sl->buf);
            free(sl->rec);
            sl->buf = NULL;
            sl->rec = NULL;
        }

        //  merge the slot's sorted hits into the pending ones

        na = NPend;
        nb = sl->nrec;
        if (na + nb > PCap) {
            PCap = 2 * (na + nb) + 1024;
            Pend = Realloc(Pend, sizeof(Rec) * PCap, "pending");
            PTmp = Realloc(PTmp, sizeof(Rec) * PCap, "pending");
        }
        a = Pend;
        b = sl->rec;
        n = p = q = 0;
        while (p < na || q < nb) {
            if (q >= nb || (p < na && rec_cmp(a + p, b + q) <= 0))
                PTmp[n++] = a[p++];
            else
                PTmp[n++] = b[q++];
        }
        t     = Pend;
        Pend  = PTmp;
        PTmp  = t;
        NPend = n;

        //  write what no later chunk can precede

        if (j + 1 < NJobs && Jobs[j + 1].seq == Jobs[j].seq)
            write_pending(Jobs[j + 1].beg > FLANK ? Jobs[j + 1].beg - FLANK : 0);
        else
            write_pending(-1);
        NextWrite += 1;
    }
}

static void *worker(void *arg)
{
    Work  *w;
    int    j;

    w = arg;
    while (1) {
        pthread_mutex_lock(&Lock);
        if (NextJob < NJobs && NextJob >= NextWrite + Ahead) {
            while (NextJob < NJobs && NextJob >= NextWrite + Ahead)
                pthread_cond_wait(&Cond, &Lock);
        }
        j = NextJob++;
        pthread_mutex_unlock(&Lock);
        if (j >= NJobs)
            break;

        process_chunk(w, Jobs[j].seq, Jobs[j].beg, Jobs[j].end);
        make_slot(w, j);

        pthread_mutex_lock(&Lock);
        Slots[j].ready = 1;
        drain();
        pthread_cond_broadcast(&Cond);
        if (j > 0 && (j % 100) == 0)
            fprintf(stderr, "[M::%s] processed %6d of %6d chunks\n", __func__, j, NJobs);
        pthread_mutex_unlock(&Lock);
    }
    return NULL;
}

static void usage(FILE *fp, int status)
{
    fprintf(fp, "Usage: TEaln [options] <genome.fa[.gz]|genome.1gdb> <library.fa[.gz]>\n");
    fprintf(fp, "Options:\n");
    fprintf(fp, "  Seeding:\n");
    fprintf(fp, "    -n INT       number of built-in spaced seeds, 1 (fastest) to %d (most sensitive) [%d]\n", NSEED_SET, NSEED);
    fprintf(fp, "    -p STR[,STR] spaced seed(s) instead of -n, all of one length and weight; 1 = sampled position\n");
    fprintf(fp, "    -f INT       max library seed occurrence (self-adjusted) [%d]\n", FREQ);
    fprintf(fp, "    -d FLOAT     low-complexity dust threshold; 0 to disable [%.1f]\n", DUST_T);
    fprintf(fp, "  Extension:\n");
    fprintf(fp, "    -g INT       max gap between consecutive seeds in a run [%d]\n", SEED_GAP);
    fprintf(fp, "    -m INT       min bases covered by the seeds of a run [%d]\n", MIN_COVER);
    fprintf(fp, "    -D FLOAT     skip a candidate if this fraction of it is dominated [%.1f]\n", DOMINATE);
    fprintf(fp, "  Alignment:\n");
    fprintf(fp, "    -A INT       matching score [%d]\n", MATCH);
    fprintf(fp, "    -B INT       mismatch penalty [%d]\n", MISMATCH);
    fprintf(fp, "    -O INT       gap open penalty; a k-long gap costs O+k*E [%d]\n", GAP_OPEN);
    fprintf(fp, "    -E INT       gap extension penalty [%d]\n", GAP_EXT);
    fprintf(fp, "    -x INT       X-drop score [%d]\n", XDROP);
    fprintf(fp, "    -w INT       band half-width [%d]\n", BAND);
    fprintf(fp, "    -e INT       minimal alignment score to report [%d]\n", MIN_SCORE);
    fprintf(fp, "    -R FLOAT     Mb of reversed genome windows searched as a decoy; 0 = none\n");
    fprintf(fp, "  Input/Output:\n");
    fprintf(fp, "    -o FILE      write ONEcode file; write PAF format to stdout if FILE is '-' or not specified\n");
    fprintf(fp, "    -c           output =/X CIGAR in the cg tag\n");
    fprintf(fp, "    -P DIR       directory for the temporary genome file of a FASTA genome [.]\n");
    fprintf(fp, "    -T INT       number of threads [%d]\n", NTHREADS);
    fprintf(fp, "    -v           verbose output to stderr\n");
    fprintf(fp, "    --version    show version number\n");
    exit(status);
}

int main(int argc, char *argv[])
{
    int        c, i, j, s, t, l;
    int64      b, na, ns, nh, hb, nd, am, bm, maxl;
    char      *gpath, *p;
    Work      *work;
    pthread_t *thr;
    ketopt_t   o = KETOPT_INIT;

    static ko_longopt_t long_options[] = {
        { "help",    ko_no_argument, 'h' },
        { "version", ko_no_argument, 'V' },
        { 0, 0, 0 }
    };

    sys_init();

    while ((c = ketopt(&o, argc, argv, 1, "VvhcT:o:P:p:n:f:g:m:e:x:A:B:O:E:D:d:w:R:", long_options)) >= 0) {
        if      (c == 'v') VERBOSE   = 1;
        else if (c == 'T') NTHREADS  = atoi(o.arg);
        else if (c == 'o') OUT_PATH  = o.arg;
        else if (c == 'P') TMP_DIR   = o.arg;
        else if (c == 'R') DECOY_MB  = atof(o.arg);
        else if (c == 'p') PATTERN   = o.arg;
        else if (c == 'n') NSEED     = atoi(o.arg);
        else if (c == 'f') {
            FREQ     = atoi(o.arg);
            FREQ_SET = 1;
        }
        else if (c == 'g') SEED_GAP  = atoi(o.arg);
        else if (c == 'm') MIN_COVER = atoi(o.arg);
        else if (c == 'c') CIGAR_OUT = 1;
        else if (c == 'e') MIN_SCORE = atoi(o.arg);
        else if (c == 'x') XDROP     = atoi(o.arg);
        else if (c == 'A') MATCH     = atoi(o.arg);
        else if (c == 'B') MISMATCH  = atoi(o.arg);
        else if (c == 'O') GAP_OPEN  = atoi(o.arg);
        else if (c == 'E') GAP_EXT   = atoi(o.arg);
        else if (c == 'D') DOMINATE  = atof(o.arg);
        else if (c == 'd') DUST_T    = atof(o.arg);
        else if (c == 'w') BAND      = atoi(o.arg);
        else if (c == 'h') usage(stdout, 0);
        else if (c == 'V') {
            printf("%s\n", TEALN_VERSION);
            return 0;
        } else if (c == '?') {
            fprintf(stderr, "[E::%s] unknown option in \"%s\"\n", __func__, argv[o.i - 1]);
            return 1;
        } else if (c == ':') {
            fprintf(stderr, "[E::%s] missing option argument in \"%s\"\n", __func__, argv[o.i - 1]);
            return 1;
        }
    }
    if (argc == 1)
        usage(stdout, 0);
    if (argc - o.ind != 2) {
        fprintf(stderr, "[E::%s] need exactly two arguments: <genome.fa[.gz]|genome.1gdb> <library.fa[.gz]>\n", __func__);
        return 1;
    }
    if (NTHREADS < 1) {
        fprintf(stderr, "[E::%s] -T must be at least 1\n", __func__);
        return 1;
    }
    if (PATTERN != NULL) {
        p = Strdup(PATTERN, "seed patterns");
        for (p = strtok(p, ","); p != NULL; p = strtok(NULL, ",")) {
            if (NPAT >= MAX_PAT) {
                fprintf(stderr, "[E::%s] -p takes at most %d seeds\n", __func__, MAX_PAT);
                return 1;
            }
            Pat[NPAT++] = p;
        }
        if (NPAT == 0) {
            fprintf(stderr, "[E::%s] -p needs a seed\n", __func__);
            return 1;
        }
    } else {
        if (NSEED < 1 || NSEED > NSEED_SET) {
            fprintf(stderr, "[E::%s] -n must be in 1..%d\n", __func__, NSEED_SET);
            return 1;
        }
        for (NPAT = 0; NPAT < NSEED; NPAT++)
            Pat[NPAT] = (char *) SEED_SET[NPAT];
    }
    KMER = (int) strlen(Pat[0]);
    WEIGHT = 0;
    for (i = 0; i < KMER; i++)
        WEIGHT += (Pat[0][i] == '1');
    for (j = 0; j < NPAT; j++) {
        l = 0;
        for (i = 0; Pat[j][i] == '0' || Pat[j][i] == '1'; i++)
            l += (Pat[j][i] == '1');
        if (Pat[j][i] != 0 || i != KMER || l != WEIGHT || KMER > 31 || WEIGHT < 8 || WEIGHT > 15
                           || Pat[j][0] != '1' || Pat[j][KMER - 1] != '1') {
            fprintf(stderr, "[E::%s] -p: each seed must be 0/1 of length <= 31, start and end with 1, "
                            "have 8..15 1s, and all seeds the same length and number of 1s\n", __func__);
            return 1;
        }
    }
    if ((((int64) NPAT) << (2 * WEIGHT)) > (((int64) 1) << 31)) {
        fprintf(stderr, "[E::%s] too many seeds of weight %d for the index\n", __func__, WEIGHT);
        return 1;
    }
    seed_init();
    fprintf(stderr, "[M::%s] using %d seed%s:", __func__, NPAT, NPAT > 1 ? "s" : "");
    for (i = 0; i < NPAT; i++)
        fprintf(stderr, " %s", Pat[i]);
    fprintf(stderr, "\n");
    fprintf(stderr, "[M::%s] a run needs >= %d bp seeded", __func__, MIN_COVER);
    if (MIN_SAMP > 0)
        fprintf(stderr, " and >= %d bases matching", MIN_SAMP);
    fprintf(stderr, "\n");
    if (MATCH < 1 || MATCH > 127 || MISMATCH < 0 || MISMATCH > 127
                  || GAP_OPEN < 0 || GAP_OPEN > 127 || GAP_EXT < 1 || GAP_EXT > 127) {
        fprintf(stderr, "[E::%s] -A and -E must be in 1..127, -B and -O in 0..127\n", __func__);
        return 1;
    }

    memset(code, 4, 256);
    code['A'] = code['a'] = 0;
    code['C'] = code['c'] = 1;
    code['G'] = code['g'] = 2;
    code['T'] = code['t'] = 3;

    for (i = 0; i < 5; i++)
        for (j = 0; j < 5; j++)
            KMAT[i * 5 + j] = (i == j && i < 4) ? MATCH : -MISMATCH;

    KEEP_OPS = CIGAR_OUT;
    if (OUT_PATH != NULL && strcmp(OUT_PATH, "-") != 0) {
        l = (int) strlen(OUT_PATH);
        if (!(l > 5 && strcmp(OUT_PATH + l - 5, ".1tea") == 0)) {
            p = Malloc(l + 6, "output path");
            sprintf(p, "%s.1tea", OUT_PATH);
            OUT_PATH = p;
        }
        TeaSchema = oneSchemaCreateFromText(TeaSchemaText);
        TEA = (TeaSchema == NULL) ? NULL : oneFileOpenWriteNew(OUT_PATH, TeaSchema, "tea", true, 1);
        if (TEA == NULL) {
            fprintf(stderr, "[E::%s] cannot open %s for writing\n", __func__, OUT_PATH);
            return 1;
        }
        OUT = NULL;
        KEEP_OPS = 1;
    } else
        OUT = stdout;

    //  The library is held in memory; the genome is a GDB (given, or made from the FASTA in a
    //  temporary file) whose bases are read chunk by chunk.

    read_fasta(argv[o.ind + 1], &Lib, &LibLen, &LSeq, &NLib);
    if (NLib == 0) {
        fprintf(stderr, "[E::%s] empty library\n", __func__);
        return 1;
    } else fprintf(stderr, "[M::%s] read a library with %d sequences, %lld bases\n", __func__, 
        NLib, (long long) LibLen);
    gpath = argv[o.ind];
    l = (int) strlen(gpath);
    if (l > 5 && strcmp(gpath + l - 5, ".1gdb") == 0) {
        if (gdb_open(&Genome, gpath) != 0)
            return 1;
    } else {
        if (gdb_from_fasta(&Genome, gpath, TMP_DIR) != 0)
            return 1;
    }
    if (Genome.total == 0) {
        fprintf(stderr, "[E::%s] empty genome\n", __func__);
        return 1;
    }
    fprintf(stderr, "[M::%s] read a genome with %d sequences, %lld bases, %d contigs\n", __func__,
        Genome.nscaff, (long long) Genome.total, Genome.nctg);

    //  Flanks: an extension is at most 1.5 x consensus length + 100 (process_chunk), and dust
    //  needs a window of context

    maxl = 0;
    for (l = 0; l < NLib; l++)
        if (LSeq[l].len > maxl)
            maxl = LSeq[l].len;
    FLANK = maxl + maxl / 2 + 100 + DUST_WIN + 64;

    am = dust_mask(Lib, LibLen);
    fprintf(stderr, "[M::%s] dust masked %.2f%% of library\n", __func__, 100. * am / LibLen);

    if (GBITS + 64 - __builtin_clzll((uint64) LibLen + CHUNK + OVERLAP + 2) > 62) {
        fprintf(stderr, "[E::%s] library too large for the seed keys\n", __func__);
        return 1;
    }
    build_index();
    DOFF = CHUNK + OVERLAP + 1;
    if (CHUNK + OVERLAP >= (1 << GBITS)) {
        fprintf(stderr, "[E::%s] chunk + overlap must be < %d\n", __func__, 1 << GBITS);
        return 1;
    }

    if (DECOY_MB < 0 && TEA == NULL)    //  only TEano uses the decoy: none in PAF by default
        DECOY_MB = 0;
    if (DECOY_MB != 0)
        make_decoys();
    NJobs = NDec;
    for (s = 0; s < Genome.nscaff; s++)
        NJobs += (int) ((Genome.scf[s].slen + CHUNK - 1) / CHUNK);
    Jobs  = Malloc(sizeof(*Jobs) * (NJobs + 1), "jobs");
    NJobs = 0;
    for (s = 0; s < Genome.nscaff; s++) {
        for (b = 0; b < Genome.scf[s].slen; b += CHUNK) {
            Jobs[NJobs].seq = s;
            Jobs[NJobs].beg = b;
            Jobs[NJobs].end = (b + CHUNK < Genome.scf[s].slen) ? b + CHUNK : Genome.scf[s].slen;
            NJobs += 1;
        }
    }
    for (i = 0; i < NDec; i++) {        //  decoy windows last
        Jobs[NJobs].seq = Genome.nscaff + i;
        Jobs[NJobs].beg = Dec[i].beg;
        Jobs[NJobs].end = Dec[i].end;
        NJobs += 1;
    }
    if (NDec > 0)
        fprintf(stderr, "[M::%s] sampled %d decoy windows of up to %d bases\n", __func__, NDec, CHUNK);

    Slots = Calloc(NJobs + 1, sizeof(Slot), "output slots");
    Ahead = AHEAD_PER_THREAD * NTHREADS;

    if (TEA != NULL)
        tea_header(argc, argv, gpath, argv[o.ind + 1]);

    work = Calloc(NTHREADS, sizeof(Work), "threads");
    thr  = Malloc(sizeof(pthread_t) * NTHREADS, "threads");
    for (t = 0; t < NTHREADS; t++) {
        work[t].tid     = t;
        work[t].km      = km_init();
        work[t].lhead   = Malloc(sizeof(int) * NLib, "lhead");
        work[t].touched = Malloc(sizeof(int) * NLib, "touched");
        for (l = 0; l < NLib; l++)
            work[t].lhead[l] = -1;
        pthread_create(thr + t, NULL, worker, work + t);
    }

    ns = na = nh = hb = nd = bm = 0;
    for (t = 0; t < NTHREADS; t++) {
        pthread_join(thr[t], NULL);
        ns += work[t].nseed;
        na += work[t].nalign;
        nh += work[t].nhits;
        hb += work[t].nhbp;
        nd += work[t].ndec;
        bm += work[t].nmask;
    }

    if (TEA != NULL) {
        oneFileClose(TEA);
        oneSchemaDestroy(TeaSchema);
    } else if (OUT != stdout)
        fclose(OUT);
    else
        fflush(OUT);
    gdb_close(&Genome);                 //  a temporary genome file disappears here
    fprintf(stderr, "[M::%s] dust masked %lld bases of the genome chunks\n",
        __func__, (long long) bm);

    fprintf(stderr, "[M::%s] %lld seeds, %lld alignments, %lld hits, %lld bases aligned",
            __func__, (long long) ns, (long long) na, (long long) nh, (long long) hb);
    if (nd > 0)
        fprintf(stderr, "; %lld decoy hits", (long long) nd);
    fprintf(stderr, "\n");
    fprintf(stderr, "[M::%s] Version: %s\n", __func__, TEALN_VERSION);
    fprintf(stderr, "[M::%s] CMD:", __func__);
    for (i = 0; i < argc; i++)
        fprintf(stderr, " %s", argv[i]);
    fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n",
            __func__, realtime() - realtime0, cputime(), peakrss() / 1024.0 / 1024.0 / 1024.0);
    return 0;
}
