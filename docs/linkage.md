# Linkage: Telling a Haplotype From a Coincidence

Two variants sitting in one codon are only a multi-nucleotide variant if the
same molecules carry both. get_MNV reports how strongly they travel together, as
`D'` with a p-value, in the `Haplotype LD` and `Haplotype LD p` columns
(`LD` / `LDP` in VCF output). Requires `--bam`.

## Why a co-occurrence ratio is not enough

The obvious measure is the fraction of molecules carrying one variant that also
carry the other. It has a flaw that gets worse the more common the variants are.

Take two substitutions each present on 90% of molecules, with nothing linking
them. By arithmetic alone they are found together on 81% of molecules, and the
ratio reports `0.9000`. Read as linkage, that says "these two nearly always
travel together". What it actually says is "these two are both common".

`MNV Phasing Support` is that ratio and it is still reported, because "how often
do they co-occur" is a fair question with a useful answer. But it cannot answer
the question underneath it, which is whether the co-occurrence means anything.

## What D' measures

`D'` is the excess co-occurrence over what the two frequencies predict,
normalised by the largest excess those frequencies could have produced. That
normalisation is what makes it comparable between sites, and it puts the value
in `[-1, 1]`.

| `D'` | Reading |
|---|---|
| `+1` | The variants travel together as far as their frequencies allow. One haplotype. |
| `~0` | They co-occur exactly as often as chance predicts. Two variants that happen to share a codon, which is not the same thing as an MNV. |
| `-1` | They exclude each other: both present, never on one molecule. |

The same data as above, scored properly:

| Molecules with both | one | the other | neither | Ratio | `D'` | p |
|---|---|---|---|---|---|---|
| 81 | 9 | 9 | 1 | 0.9000 | **0.0000** | 1.0 |
| 90 | 0 | 0 | 10 | 1.0000 | **1.0000** | 5.8e-14 |
| 3 | 0 | 0 | 97 | 1.0000 | **1.0000** | 6.2e-6 |
| 0 | 20 | 20 | 0 | 0.0000 | **-1.0000** | 1.5e-11 |
| 10 | 10 | 10 | 10 | 0.5000 | **0.0000** | 1.0 |

Rows one and five are the point. A ratio of 0.9 and a ratio of 0.5 look like
strong and moderate linkage; both are exactly what independence predicts.

## The negative side

`D'` near `-1` is a finding, not a failure. Both alleles are present in the
sample, at appreciable frequency, and no molecule carries both.

In a haploid organism that is not one variant with two forms. It is **two
lineages**, and at codon level it is the read-level signature of a mixed
infection or of distinct sub-populations.

A co-occurrence ratio of `0.0000` does report it, and reports it honestly:
molecules did span the site and none carried both. What it cannot do is say how
far that is from chance, so it reads the same whether the two exclude each other
or whether one of them is simply too rare for a shared molecule to be expected.
`D'` of `-1` with a small p-value distinguishes the two.

## The p-value

`D'` of `1.0` from four molecules and `D'` of `1.0` from four hundred are the
same number and not the same evidence. `Haplotype LD p` is the two-tailed Fisher
exact test on the 2x2 table of molecule counts, so it says whether the departure
from independence is more than the depth could produce by chance.

Read them together. A large `|D'|` with a p-value near 1 is a small sample
speaking confidently about nothing.

## When it is absent

`-` means the question could not be answered, and that is deliberately distinct
from an answer of zero:

- No `--bam`, or a single-variant row: nothing to correlate.
- **No molecule observed the variants together.** Common when a codon straddles
  an intron and the fragments are shorter than the intron.
- **One of the alleles is on every observing molecule, or none of them.** With
  no variation at that locus there is no correlation to measure, and `D'`'s
  denominator is zero. Reporting `0.0` there would claim independence was
  measured and found.

That last case is more common than it sounds. If twelve molecules carry three
variants and eight carry only the first two, the first two are on all twenty
molecules that observed the window: the row is reported with its eight
molecules, and its linkage is `-`, because within this window those two never
vary.

## Indel haplotypes get it too

The statistic is not codon-specific. A local indel haplotype row carries it as
well, computed over the variants that row claims travel together.

That row previously had only a read count, which cannot distinguish a real
association from two common variants meeting. Two windows, each holding an
insertion and a substitution:

| Molecules with both | insertion only | substitution only | neither | Event Reads | `D'` | p |
|---|---|---|---|---|---|---|
| 5 | 15 | 10 | 20 | 5 | -0.1667 | 0.75 |
| 18 | 2 | 2 | 18 | 18 | 0.8000 | 5.3e-7 |

Both rows are real: five and eighteen molecules genuinely carry those two
variants together. In the first the insertion is on 40% of molecules and the
substitution on 30%, and meeting on 10% is what chance predicts. In the second
both are on half the molecules and they meet on 45% where chance predicts 25%.

## Reading it beside the read count

They answer different questions and neither replaces the other.

- **`Event Reads` / `MNV Reads`**: how many molecules *are* this combination.
- **`Haplotype LD`**: whether its variants have anything to do with each other.

A haplotype carried by few molecules can be perfectly linked, and one carried by
many can be a coincidence. The first is a real minor species worth reporting;
the second is two variants that happen to be common in the same sample.

## Details of the calculation

- The table is built over **molecules**, not reads: the two mates of a
  paired-end fragment are one molecule. See
  [Indels and Local Haplotypes](indel-haplotypes.md) for what counts as one.
- Only molecules that observed **every** position of the row are included, on
  both sides of the table. A molecule that stopped between two positions saw no
  evidence about the pair.
- With three or more variants, every pair is scored and **the weakest decides**,
  because the row claims one molecule carries all of them, and that claim is
  only as good as its least-linked pair.
- `r²` is computed alongside and is available in the API. `D'` is reported
  because the question here is "are these on the same molecules", which is what
  `D'` answers; `r²` additionally reflects how far apart the two frequencies
  are, which is a different thing to know.

## How this is checked

[`tests/phasing/`](https://github.com/PathoGenOmics-Lab/get_MNV/tree/main/tests/phasing)
builds alignments molecule by molecule, choosing which reads carry which
variants, and compares against `D'` and an exact test derived a second time in
the suite itself. It sweeps 2x2 tables covering independence, both directions of
association, and the degenerate tables where `D'` has no value, alongside the
linkage-support sweeps.

## Cis or trans: the Codon Phase column

The `Codon Phase` column (the `CPHASE` INFO key) says how the row's
substitutions sit on the molecules that read all of them, the reading a person
would act on. It is read from the molecules, and `D'` confirms it with the
same two thresholds that decide when a catalogue match is withheld (below):

| `Codon Phase` | When | What it means for the codon |
|---|---|---|
| `cis` | no molecule carries one substitution without the others, and `D'` >= `--phase-conflict-dprime` with p <= `--phase-conflict-p` where `D'` is defined | One change: read the codon as one, as in `AA Changes` |
| `trans` | no molecule carries more than one, each is on molecules of its own, and `D'` <= minus `--phase-conflict-dprime` with p <= `--phase-conflict-p` | Separate populations: read each substitution on its own, unless `Catalogue Withheld` says one always travels with a change outside the row |
| `unresolved` | the molecules were read and are neither | Double mutants beside single ones, a substitution on no molecule, or too few molecules for `D'` to confirm |
| `-` | a row of one variant, or no molecule read every position | Nothing was measured; this is not a finding |

In a clonal sample a codon with two substitutions is `cis` by construction:
every molecule carries both, which leaves `D'` undefined and the arrangement
plain. The column matters in mixed samples, where two changes in one codon can
be one double mutant (`cis`) or two populations with one change each (`trans`).
In the second case the merged codon names an amino acid no molecule carries: a
mixture of `GAC>GGC` (Asp>Gly) and `GAC>AAC` (Asp>Asn) merges to `AGC` (Ser).
`D'` alone cannot tell these apart: with both substitutions on more than half
the molecules it reaches -1 while 30% of them carry the whole codon, which is
`unresolved` here, since both the codon and the single changes are on
molecules. In a row of three substitutions, two that travel together beside a
third on other molecules are `unresolved` too.

## When the reads refute a reading

A codon with two substitutions has two readings, and a catalogue match made
through one of them alone makes a claim about molecules. A codon-level match
in the `Catalogue` column asserts that one molecule carries every substitution
of the codon; a per-SNV match asserts that one carries a substitution without
the rest. With `--bam` the molecules can refute either claim. An entry matched
through a refuted reading **alone** names an amino acid nothing in the sample
carries, and get_MNV withholds it: the entry moves to the `Catalogue Withheld`
column (the `CATW` INFO key in the VCF), with the reason.

```
Catalogue           -
Catalogue Withheld  RIF: Assoc w R (rpoB p.Ser450Tyr, codon reading only: no molecule carries the whole codon)
```

The entry is still listed, so nothing is hidden, but it is no longer stated
as found. A match both readings make stands unless both are refuted (below),
and a match on a nucleotide (`c.1349C>A`, `g.761155C>A`) always stands: that
base is on the molecules whatever company it keeps.

**The molecules decide, `D'` confirms.** The codon reading is refuted when
none of the molecules spanning the codon carries every substitution (`MNV
Reads` is 0) and `D'` is at or below `-0.5`; a substitution's own reading is
refuted when every molecule with it carries the whole codon (its `SNP Reads`
is 0 while `MNV Reads` is not) and `D'` is at or above `0.5`. `D'` alone is
not enough: with both substitutions on more than half the molecules, some must
share one, so `D'` reaches `-1` with 30% of the molecules carrying the whole
codon, and that amino acid is in the sample. This needs `--bam`, since without
molecules there is nothing to count and nothing changes. Two thresholds govern
the `D'` side, and both must be met:

| Flag | Default | What it asks |
|---|---|---|
| `--phase-conflict-dprime` | `0.5` | how far from zero `D'` must be |
| `--phase-conflict-p` | `0.05` | largest Fisher exact p-value accepted |

Requiring both is deliberate. The p-value alone would let a deep sample refute
a reading on a `D'` of -0.05, a measurable but meaningless exclusion; the
magnitude alone would let three molecules do it. `--keep-unphased-codon-matches`
lists every such match in `Catalogue` as any other.

### When no molecule carries the amino acid

`D'` is measured against the row's own alternates, and in a codon with a
second alternate at one position that is not enough. Take a codon `GCT` read
on molecules as `CTT`, `TCT`, `CCT` and the reference: the row pairing `G>T`
at the first base with `C>T` at the second is trans, and the `C>T` molecules
(`CTT`) do lack that row's `G>T`, so by the row's own counts `C>T` stands
alone. It does not: it is always with `G>C`, and its per-SNV codon `GTT`
(Val) is on no molecule. So with `--catalogue` and `--bam` get_MNV also reads
all three bases of the codon on each molecule, for the rows of two or more
substitutions a catalogue entry matches, and translates them: what an entry
names is an amino acid, and a
molecule can carry it on another codon, with a synonymous change at another
base. A reading is withheld when no molecule carries the amino acid it gives
and the molecules spanning the codon are enough for the absence to be
evidence: had that amino acid been on a fraction `--catalogue-codon-min-freq`
(0.05) of them, seeing it on none would have probability at most
`--phase-conflict-p` (0.05). At the defaults that needs 59 molecules. A row of
one substitution is not read, and its match stands.

With fewer, the other row of the example can still tell: on the row pairing
`G>C` with `C>T`, every molecule with `C>T` carries `G>C`, which `D'` confirms
once there are molecules enough. A substitution's own reading is one codon
whichever row it appears on, the reference with that substitution alone, so it
gets one verdict for the whole codon: when any row shows that every molecule
with the substitution carries that row's other alternates, the reading is
withheld on every row it appears on, and the rows that could not see it from
their own counts give the reason `per-SNV reading only: no molecule carries
this substitution without another change at this codon` (from 59 molecules on,
the amino acid reason instead, which is checked first). The amino acid test
applies to the codon reading too, which a substitution on no molecule leaves
without a `D'` to refute it.

Both readings of a codon can be refuted at once, and an entry both make is
then withheld as well (`codon and per-SNV readings: no molecule carries
either`), as is a loss-of-function entry that rests on a stop no molecule
carries. `--keep-unphased-codon-matches` lists all of these too.

### Why this is withheld rather than deleted

Two samples can give byte-identical VCFs and mean opposite things: 30% of
molecules carrying `S450Y`, against a premature stop and a synonymous change
at 30% each on separate molecules. The first holds a resistant
sub-population; the second holds none, and calling it `S450Y` invents a variant
nothing carries. The VCF cannot tell them apart and the reads can, so the
honest output names the entry, says the molecules were asked, and says what
they answered.

## Limits

- The statistic is **within a window**: a codon, or a local haplotype window.
  get_MNV does not infer long-range phase, and a variant outside the window is
  not part of the table.
- It describes the molecules that were sequenced. Read-level linkage in an
  amplicon scheme is bounded by the amplicon, and a pair separated by more than
  a fragment simply has no molecules in common to count.
- It says nothing about which of two competing lineages is which. `D'` near
  `-1` reports that two exist; identifying them is a job for a phasing or
  strain-deconvolution tool.
