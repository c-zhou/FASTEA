# FasTEA: fast TE annotation

Fast annotation of transposable elements against a library of TE consensus sequences. FasTEA
has three programs: TEaln aligns the genome to the library, TEano annotates the hits in
RepeatMasker style, and TEkit holds auxiliary tools. FasTEA annotates library TEs only: tandem
repeats, microsatellites and low-complexity regions are left to a separate tool.

## Installation

You need to have a C compiler, GNU make and zlib development files installed.

    git clone https://github.com/c-zhou/FASTEA.git
    cd FASTEA
    make            # builds TEaln, TEano, TEkit
    make install    # copies them to ~/bin


## Quick start

    TEaln -T8 -o hits.1tea genome.fa.gz library.fa                        # alignment
    TEano -o ann hits.1tea                                                # annotation
    TEkit bed ann.out | TEkit mask -o genome.masked.fa genome.fa.gz -     # masking

## TEaln for alignment

TEaln takes a genome and a library file as inputs. It scans the consensus sequences in the library 
for each chunk of genome for matches. The genome is a plain or gzipped FASTA (`-` reads stdin), 
or a FastGA genome database given by its full name, `genome.1gdb` (made by `FAtoGDB`; its `.genome.bps`
must be beside it). The library is a plain or gzipped FASTA. With `-o FILE` the hits go to the ONEcode 
file `FILE.1tea` (`.1tea` is added unless FILE ends with it); without `-o`, or with `-o -`, they are 
written to stdout as PAF. 

### Seeds

TEaln seeds with spaced seeds of span 19 and 13 sampled positions: a library position is a hit
when the 13 sampled bases match, whatever the other 6 are. `-n` chooses how many of three built-in
seeds to use, trading speed for sensitivity to old copies:

    -n 1 // 1110110110100110111                                           # fastest
    -n 2 // 1110110110100110111,1111001110111101001                       # default
    -n 3 // 1110110110100110111,1111001110111101001,1011000101110111111   # sensitive

`-p` sets your own seed or comma-separated seeds (up to 4; 0/1, at most 31 long,
8-15 ones, starting and ending with 1; all of the same length and number of ones); a contiguous
seed (kmer) is all ones (e.g. `-p 1111111111111` for 13-mer). 

### Extension

Each candidate run of seeds is extended both ways from its best seed by classic banded affine-gap
dynamic programming with an X-drop (`-w` band, `-x` X-drop). The extension code is ksw2's
`ksw_extz2_sse` with kalloc, by Heng Li, from minimap2 (*Bioinformatics*, 2018).
It uses the difference recurrence of Suzuki and Kasahara (*BMC Bioinformatics*, 2018).

### Output

TEaln outputs a ONEcode file (`.1tea`) with `-o` option. With `.1tea` output TEaln also searches 
and stores decoy windows: windows of 1 Mb spread evenly over the genome, reversed (not complemented), 
max(20 Mb, 2% of the genome) in all unless `-R` gives the Mb (`-R 0`: none). They are written 
after the genome's sequences, as `decoy:<sequence>:<beg>-<end>`, and TEano uses them to calibrate 
its score threshold.

TEaln outputs a PAF file if `-o` not specified or `-o -` into stdout, with the genome as query and 
the library consensus as target, sorted by genome sequence (in input order), then start, end, strand, 
consensus (library order) and consensus start. 

    contig  clen  gbeg  gend  strand  family  flen  fbeg  fend  matches  cols  255  AS:i:  id:f:  de:f:  cv:i:  mm:i:  ni:i:  nd:i:  [cg:Z:]

- column 10/11: matching bases / alignment columns; mapping quality is always 255
- `AS:i` alignment score (default scoring 1,1,3,1: match, mismatch, gap open, gap extension)
- `id:f` identity, matches / columns
- `de:f` gap-compressed divergence, (mismatches + gap opens) / (matches + mismatches + gap opens)
- `cv:i` genome bases spanned by the seeds of the candidate run that produced the hit
- `mm:i` mismatches
- `ni:i` inserted bases (genome bases not aligned to the consensus)
- `nd:i` deleted bases (consensus bases not aligned to the genome)
- `cg:Z` only with `-c` option

TEaln reports every local alignment it finds, overlapping ones included; deciding which hit owns a
base and which pieces form one copy is TEano's job (see Annotation).

`TEkit paf` converts a `.1tea` file to PAF, with `-c` for CIGAR (rebuilt from the sequences, on `-T`
threads), but leaves the decoy alignments out.

    TEkit paf -c hits.1tea > hits.paf

## TEano for annotation

TEano turns TEaln's hits into a RepeatMasker-style TE annotation: one label per base, fragments
grouped into elements. The genome and the library come from the `.1tea` header (`-g`, `-l` to
override). Sequence by sequence:

1. **TE hits**, best score first, claim the bases still free. A hit with >= `-m` (80%) of its
   bases already taken is dropped; otherwise each free stretch (>= 10 bp) becomes a fragment, its
   alignment trimmed to the stretch and rescored with TEaln's scoring (from the .1tea), kept if it
   scores at least the threshold (calibrated, below; `-s` sets it, 40 without decoy windows). The
   label is the consensus; the class comes from `name#class`. `*` marks fragments of hits that lost 
   bases to better ones.

2. **Elements:** a TE fragment can follow an earlier one (within 20 kb, 64 fragments back) of the
   same consensus in the same orientation that also comes before it on the consensus
   (overlap <= 50 bp). Such a link costs

       2 log2(1 + |u - t|) + max(0, u - t) / 50 + 2 |d1 - d2|

   (u unannotated genome bases between them, t consensus library bases between them, d1, d2 
   the % divergences). Links are taken cheapest first, at most one predecessor and one successor 
   per fragment, none costing more than 40 (so at most 2,000 unexplained bases); linked fragments 
   share an ID, numbered in genome order.

3. **Output:** `.out` in RepeatMasker's columns (SW score = TEaln score; % div/del/ins of the
   trimmed alignment; repeat begin/end/(left), `C` strand as RepeatMasker); a `.tbl` summary
   by class; with `-G`, GFF3: an element of several TE fragments is a `repeat_region`
   (`ID`, `Name` = element, `class`, score = summed fragment scores) with its fragments as
   `repeat_fragment` children (`Target` = consensus interval, `perc_div/del/ins`); a
   lone fragment is a `repeat_region` of its own.

**Score threshold, calibrated on the decoy.** If the `.1tea` has TEaln's decoy windows and `-s`
is not given, TEano first resolves the decoy windows and the same windows of the genome and bins 
the fragments by score. From 60 down, in steps of 2, the threshold t is lowered while the false 
rate of the bases scoring in [t, t+6) (decoy bases over genome bases) stays at most -F (5%), but 
not below the lowest hit score (TEaln's `-e`, 30).

## TEkit for auxiliary tools

Auxiliary tools, as subcommands (`TEkit <command> -h` for the options of each):

    TEkit paf [-c] [-T 8] hits.1tea > hits.paf                          # .1tea to PAF
    TEkit bed [-E] [-r] [-n both] [-c|-C classes] annotation > out.bed  # .out or GFF3 to BED
    TEkit mask [-X] [-k] [-l 60] genome.fa[.gz] regions.bed > masked.fa # genome masking

`TEkit bed` converts a RepeatMasker `.out` (TEano's or RepeatMasker's) or a GFF3 (TEano `-G`,
other tools') to BED6, plain or gzipped, `-` for stdin; the format is taken
from the content (`-F out|gff` to force). One line per fragment (a `.out` line; a GFF3 feature
that is no other feature's parent), or with `-E` per element (all `.out` lines of an ID joined,
first begin to last end, summed score, strand `.` if mixed; a GFF3 feature without a parent).
The name is `family#class` (`-n family` or `-n class` for one of them); from a GFF3 the family is
`Name`, else the first word of `Target`, else `ID`, and the class is `class`, else the parent's.
Score: the SW score, or the GFF3 score. `-c` keeps only the listed classes and `-C` drops them; a
top level such as `LTR` also matches `LTR/Gypsy`. With `-r`, BED9 coloured by class (a class not 
in the palette takes its top level's colour), after a `track ... itemRgb="On"` line, for genome 
browsers. From RepeatMasker's own `.out`, TEs only:

    TEkit bed -C Simple_repeat,Low_complexity,Satellite genome.fa.out > te.bed

`TEkit mask` masks a FASTA (plain or gzipped, `-` for stdin) at every interval of a BED file
(BED3 or more, 0-based half-open, plain or gzipped; `#`, `track` and `browser` lines skipped;
overlapping and unsorted intervals fine): soft (lower case) by default, hard (N) with `-X`. Bases
outside the intervals are upper-cased, or with `-k` left as they are, so the FASTA's own soft-masking
is kept and the intervals are masked on top of it. IUPAC codes and the header lines are kept;
sequence lines are rewrapped at `-l` (0: one line per sequence). Intervals on sequences not in
the FASTA are reported and ignored.

    TEkit bed te.out | TEkit mask [-X] genome.fa - > masked.fa

Annotations from two tools can be masked together, the second on top of the first:

    TEkit mask genome.fa te.bed | TEkit mask -k - repeats.bed > masked.fa

Other formats can be converted to BED and piped in for masking:

    TEkit bed te.gff3 | TEkit mask genome.fa - > masked.fa

## Limitations

- **Redundant libraries cost speed.** Every consensus is searched against the whole genome, so
  near-duplicate consensus multiply the alignments and the run time; their family labels are
  also close to ties. Removing or merging near-duplicates first helps on both counts.
- **Some old and short copies are missed.** Sensitivity falls with divergence and with length
  together: short fragments (under about 200 bp) more than about 20% diverged from their
  consensus are often not found, while longer copies are found at higher divergence.
- **TEs only.** Tandem repeats, microsatellites and low-complexity regions are not annotated.
