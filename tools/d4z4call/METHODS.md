# d4z4call: methods paragraph (0.3.0)

**d4z4call.** The pipeline used to catalogue D4Z4 copies and reconstruct the 4q35 and 10q26 ends
is distributed as a Python package (d4z4call 0.3.0; Python 3.12, pandas 2, BLAST+ 2.17.0,
MUMmer 3.23; conda environment file provided) that takes one haplotype assembly in FASTA format
and applies the rules, thresholds and frozen models described above without re-estimation:
BLAST searches with the D4Z4, DUX4, pLAM, qA, qB, DBE, promoter and Lemmers 2010 probe queries;
copy extraction (>= 85% identity, >= 350 bp); qA/qB assignment to the nearest strand-compatible
DUX4 hit within 15 kb; the pLAM interval of each copy and the presence of AATAAA or ATTAAA in it;
NUCmer genotyping of each copy against the reference unit and of each upstream probe locus at
positions 2,373 and 2,989; lineage and sub-lineage calls with the frozen two-pass naive Bayes
classifier (the 25-lineage taxonomy of the paper); array calls (>= 5 copies, gaps <= 10 kb;
juxtaposed when >= 50% of adjacent copies abut); the L01 majority vote; and the terminal-array
layer, unit counting and allele solve, the last two run from the original scripts. For every
placed end it reports placement, status, unit size at the 3,100- and 2,500-bp cut-offs, distal
type (qA/qB) and the presence of a pLAM polyadenylation signal. Per copy it also runs the DUX4
coding screen: the projected DUX4 ORF, its blastp alignment to DUX4-FL with the coverage of the two
homeodomains and of the C-terminal intervals, and the polyadenylation-signal hexamers in the 1 kb
after the DUX4 alignment, with the funnel of the published analysis; on the whole census it
reproduced the published funnel (42,450, 2,033, 978, 235 and 234 elements) and every computed
per-copy value of the published coding tables. On fourteen HPRC haplotypes, ten chosen to
cover every solve outcome and four further ones, the tool reproduced the published tables on all 122 checks.
A run took a median of 94 s (91.5-96.7 s) and 1.3 GB of memory per haplotype at 8 threads.
