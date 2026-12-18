# Loimi design rationale

Loimi separates the base path chosen by Verkko's assembly graph from the
run lengths inferred from the reads. This document explains why that
separation matters and records the choices that changed during development.
The [README](README.md) is the reference for current options and defaults.
The [maintainer guide](MAINTAINING.md) covers source layout, memory lifetimes,
and regression checks.

## Keep the graph's base path during expansion

Verkko already supplies an ordered path in homopolymer-compressed (HPC)
space. The principal consensus problem is estimating one positive length for
each run on that path. A contig-wide partial-order alignment (POA) would
solve the broader problem of inferring base order from reads, duplicating
work the graph already did and potentially producing a different path.

For a templated multi-read tig, the expansion invariant is

```text
HPC(expand(template, run_lengths)) == template
```

Apply this check before end extension or polishing. Repeat refinement can
change which read runs inform a length while preserving the HPC base order.
End extension adds sequence outside the template, and polishing can change
the interior through recorded edits. A singleton passes through as the
oriented, clipped read and does not enter templated expansion.

MBG's HPC path projection and LJA's layout-constrained decompression helped
shape the fixed-path design. Shasta's modal repeat-count caller provided a
precedent for choosing the peak of a length distribution. Canu's layout and
alignment bookkeeping informed the native package interface and clipping
rules. POASTA, minipoa, and Theseus were considered as research context for
the broader graph-alignment problem. See [CREDITS.md](CREDITS.md) for citations
and the distinction between design influences and linked code.

## Use the native layout and infer the coordinate transform

Verkko supplies the native package and a corresponding graph-derived HPC
FASTA keyed by internal tig ID. The pipeline resolves graph-path and
scaffold-piece names before running Loimi. Using the native Canu readers
preserves placement coordinates, orientation, raw clipping, and multiplicity
without converting reads to a separate interchange format. The matching
Verkko build defines the package ABI.

A placement interval predicts where a read belongs, but its origin can
differ from the template's and its run correspondence can contain indels.
Loimi first infers the per-tig origin from agreeing unique reads. Exact HPC
matches then give a direct run map. Other reads use layout-constrained
pairwise Edlib alignment, including semi-global alignment at template
boundaries. The raw overhang outside the template remains available to the
terminal caller.

Early reads from a long tandem repeat can agree on the same wrong copy.
For large tigs, a bounded sample of unique placements from separate layout
windows cross-checks the early offset. Short read anchors propose a different
origin within a bounded search, and full read overlaps in multiple windows
confirm it. Short or sparse tigs and offsets already resolved by joint rescue
retain their existing paths.

Offset rescue separates **proposing a locus** from **accepting it**. Internal
and template anchors help when a read only partially overlaps the template.
Shared overlap scoring tests whether an origin explains multiple molecules
within their predicted layout windows. Short overlaps get less credit so a
small perfect match cannot easily displace a longer supported placement.
The last rescue keeps tied sequence locations long enough for other reads
to distinguish them. Sparse evidence can lower the required support under
ambiguity checks. A verified exact repeat allows a deterministic choice among
equivalent offsets without implying that a biological copy was identified.
If the final candidate set fits one phase of an exact repeat, a split vote
can choose a contained origin with independent support in one tier. Votes
for different copies never add to the support reported for the chosen
origin. An isolated outlier can suggest a different phase even when the
rest of the reads agree. In that case at least 75% of the informative
molecules in the deciding tier must vote exclusively for the same phase.
Copy selection still uses the support for each individual offset.

The layout and template can agree in one part of a tig and diverge in
another, for example by representing different numbers of repeat copies.
The global offset remains the default. When the truncation guard detects a
covered evidence gap, nearby failed unique placements can recover locally.
Exact anchors must agree across the read overlap and the resulting alignment
must pass the same HPC error limit. Recovered length votes are restricted to
the qualifying gap intervals, preserving all other draft calls.

## Separate placement evidence from read priority

Configured name globs assign tiers. Stored counts and distinct package
placements determine uniqueness. These are separate inputs to the vote.
Advancing through all unique tiers first lets a uniquely placed read type
protect a locus from ambiguous evidence in a higher tier. If no unique tier
has enough depth, pooling within a tier restores useful coverage without
letting abundance in another technology override its priority. Sparse votes
remain useful in low coverage, and a length of one for a completely
unsupported run preserves the template without inventing an expansion.

An incorrect offset can leave a long stretch with no observed lengths even
though the layout predicts coverage there. Expanding each of those runs to
one base can substantially shorten the draft and compromise end extension.
After repeat refinement, the truncation guard compares long evidence gaps
with placement intervals in the inferred coordinate system. An emitted stretch
of at least 50,000 unsupported runs with three eligible unique placements at
every run triggers a local recovery attempt. If a qualifying gap remains,
Loimi stops before publishing output. Failed HPC alignments count toward
expected depth, and recovered reads still count at
their original layout positions for this check. This gives the check
independent evidence of where support should exist and preserves the usual
fallback in genuinely sparse regions.

Matching HPC columns supply length observations. Local error filtering
allows clean portions of an imperfect read to contribute without letting a
bad segment donate lengths. Adjacent matching runs and raw query flanks
reduce votes from partial or unstable matches. Terminal flanks use the
inward sequence as the anchor while allowing less outward context. That
exception matters because excluding read overhangs during draft calling can
leave the end too poorly expanded to anchor extension.

The empirical mode chooses a length with the strongest observed support.
A mean can invent a length absent from the reads, while a median can miss
the most common length in a skewed or mixed histogram. Deterministic ties
use absolute deviation, then the shorter length. A per-tier model can
account for systematic length errors by maximizing the likelihood of the
selected histogram. Calibration belongs to the read-generation and
correction process. It changes the length estimate after evidence selection
and does not change tier order or placement eligibility.

## Keep local corrections tied to local evidence

**Repeat refinement** addresses a correspondence problem. A short repeat can
have the right HPC backbone and the wrong assignment of observed lengths to
neighboring runs. Reads that span distinguishing anchors on both sides can
score an alternative jointly. Improvement in the total score and agreement
among the scoring molecules are both required. Bounded windows and
candidate counts keep this a targeted repair. The trigger can miss a
uniformly wrong repeat with apparently strong support.

**End extension** uses overhangs from reads anchored at an actual template
end. The seed supplies a proposed path, and support is tested again at each
run along the extension. A longer supported candidate can continue a short
seed's call when the final 500 alignment columns of the overlap (or all
columns for a shorter overlap) have at most 5% edits. Up to five columns
ending at the join must match exactly. This keeps already called bases
while allowing deeper evidence from another tier to recover the rest of a
telomere. Extension stops when support runs out or at the cap. It
preserves packaged clips and does not turn internal regional crops into
biological ends.

**Raw polishing** handles residual changes after expansion. Grouping linked
differences from the same read lets equivalent alignment representations
support the same allele without combining separate reads' events. Spanning
depth, alternate support, strand checks, and rejection of conflicting edits
keep the correction pass conservative. Targeted homopolymer realignment
rebuilds evidence at uncertain runs separately from the non-HPC allele
caller.

## Derive final alignments from placements

The HPC trace and run-to-base coordinate map supply a provisional raw trace
within the placed interval. Raw realignment can repair correspondence when
that trace contains HPC errors or intersects a refined repeat. After
polishing, coordinates can be lifted outside edits, and reads touching
edits are realigned to the final sequence. Trace-derived edit bounds can
reduce search work while retaining the same canonical Edlib result.

CRAM export and sequence correction are independent options in the direct
caller. Alignment export retains distinct placements, so multiplicity is
visible to downstream tools. The first successfully emitted placement is
primary and later ones are secondary. MAPQ reflects placement multiplicity
rather than a new genome-wide mapping confidence calculation. Loimi writes
the alignment records and tags, and samtools sorts, encodes, and indexes the
final CRAM.

## Earlier proposals and what shipped

The October 2026 proposal explored several interfaces and algorithms that
differ from the implementation. The table keeps those decisions explicit
so older examples are not mistaken for supported behavior.

| Earlier proposal | Implemented design |
| --- | --- |
| Embed graph paths in newly written packages as the main integration | Verkko generates a companion HPC FASTA per partition. The caller can also read existing embedded tig bases. |
| Discard all multiply placed reads and emit a single alignment per read | Unique evidence gets first preference. Within-tier fallback can use known multiple placements. CRAM retains distinct placements with primary and secondary flags. |
| Reuse packaged HPC CIGARs or add an affine-gap ksw2 or WFA backend | Direct projection applies to exact HPC matches. Other alignments use the bundled unit-cost Edlib backend. |
| Weight votes with read qualities or use run-length sidecars | The caller uses selected histograms, with an empirical mode or a calibrated conditional likelihood. Unsupported runs follow the configured one-base or error policy. |
| Use disk-backed run chunks as a hard memory bound | Consensus runs one tig at a time with shared sequences, compact traces, bounded alignment batches, and per-run evidence arrays. Total memory still depends on the active tig. |
| Write CRAM through HTSlib directly and produce compressed, indexed edit VCFs and extra BED reports | Loimi invokes samtools for CRAM export. The edit VCF and consensus diagnostics are plain files. |
| Add an opt-in pipeline switch, then consider adopting Loimi | Verkko calls Loimi in its consensus workflow and uses a fast intermediate pass when phasing is followed by final consensus. |

The full earlier document, including the original research notes and proposed
interfaces, remains in Git at revision
`e62c43a00427cff2b46c83ef987bc76c49f9d7b7`. Those proposals are historical
material.

## Evaluating changes

Test the expansion invariant before extension and polishing. Compare
sequence, run calls, and decoded alignments when refactoring or optimizing.
For changes to calling policy, compare against independent truth and break
out homopolymer lengths, other substitutions and indels, and haplotype
differences. Include correctly called repeats and both terminal and interior
controls. K-mer QV and alignment-based evaluation answer different
questions and are useful together. The [test guide](tests/README.md) describes
the automated fixtures, and the [maintainer guide](MAINTAINING.md) describes
how to compare builds and measure performance.
