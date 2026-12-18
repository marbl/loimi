# Loimi

Loimi is Verkko's contig consensus module. It uses the reads and placements in
each Verkko `.cnspack` to expand the homopolymer-compressed (HPC) paths from the
assembly graph. It can then extend the contig ends, polish the draft, and write
read alignments against the final sequence. The executable is `hpc-consensus`.

## In Verkko

Verkko builds Loimi from `src/loimi` and installs the executable and the Revio
run-length model with its other tools and data. The workflow creates a matching
HPC template FASTA for each package and supplies the read tiers and model.

When phasing requires a second consensus pass, `07-consensus` runs fast
expansion for the intermediate assembly and `10-consensus` produces the final
consensus. In an unphased run, `07-consensus` produces the final consensus.
Final passes enable polishing, end extension, and repeat refinement with a 10 kb
window limit. Verkko requests CRAM when alignment output is enabled.

## Build and run directly

Build Verkko first so that Loimi can link against its `libverkko.a`. The build
uses GNU Make, a C++20 compiler with OpenMP, pkg-config, and development libraries
for OpenSSL, libcurl, liblzma, zlib, and bzip2. Use the same compiler and a
compatible store ABI. Python 3 is needed for tests and samtools for CRAM export.

From `verkko/src/loimi` the Makefile finds the parent checkout automatically.
In a separate checkout, pass `VERKKO_ROOT=/path/to/verkko` to both commands.
Set `CXX` if needed and use `VERKKO_BUILD` for a custom parent build directory.

```sh
make -j 4
make test
```

A direct invocation with the same tier patterns as Verkko looks like this.

```sh
mkdir -p results
build/bin/hpc-consensus \
  --import part018.cnspack \
  --template-hpc part018.template-hpc.fasta \
  --tier 'LA=hifi_m*' \
  --tier 'LAO=hifi_[0-9a-ln-z]*' \
  --tier 'UL=ont_*' \
  --threads 8 --output results/part018
```

- `--import` takes a native package containing the reads, HPC placement
  intervals, orientations, and clipping. Use packages from a compatible
  Verkko build.
- `--template-hpc` takes a FASTA of HPC sequences using A/C/G/T/N. Use the
  packaged tig ID as the header, for example `109`, `tig00000109`, or
  `piece000109`. If the package contains template bases, they can supply the
  template and must agree with any matching FASTA entry. Output names use
  the canonical form `tig00000109`.
- `--layout-offsets packages.offsets.csv` uses the offsets written by Verkko.
  Use the CSV from the same layout and package build. Loimi joins rows by
  numeric tig ID and uses the signed HPC offset when the full template length
  matches. It logs when a row is absent or the length differs and infers
  the offset in those cases. The offset TSV labels imported rows `LAYOUT_CSV`.
- List `--tier [LABEL=]GLOB` in priority order and quote the globs. The first
  match against the full packaged read name wins. Change the patterns to
  match your package. Unmatched eligible reads cause an error unless you
  select `--unmatched drop`.
- Give each run a fresh output prefix. For CRAM, use a destination on the
  same filesystem as the prefix so Loimi can publish it by rename.

Direct runs expand the template by default. Add `--polish-non-hpc` to polish
the draft, including local homopolymer realignment and end extension. Use
`--extend-ends` to extend without polishing. Add `--cram results/part018.cram`
with or without polishing. `--help` lists the available options.

### Run a region

Use `--region tig00000109:0-10000000` to process the first 10 Mb of a tig in
zero-based, half-open draft coordinates before terminal trimming. `--region-flank` controls
the context, with a default of 100,000. The caller still scans the package and
processes the template prefix through the requested end to establish raw
coordinates. FASTA, CRAM, and VCF coordinates are relative to the crop. An
internal crop edge does not qualify for end extension.

## How consensus works

### Offset calculation and read alignment

Loimi subtracts the signed offset of template position zero from each layout
placement. It uses Verkko's offset when supplied and length-checked. For
inference, it first looks for agreement among uniquely placed reads. With
enough unique reads, Loimi cross-checks the initial offset using up to four
reads in each of four layout windows. The minimum template length is four
times the 65,536-run search radius. A replacement must
pass read-overlap checks in at least two windows and at least three quarters
of the informative windows.

If the initial anchors fail, Loimi compares candidate offsets against
layout-constrained read overlaps. Rescue can use multiply placed reads
without changing their voting eligibility. Sparse cases can use fewer
supporting reads when those reads distinguish the placement. In an exact
repeat, candidates can resolve to a contained copy supported by at least
three independent molecules in one tier. If some candidates have a different
phase, the final rescue requires at least 75% of the informative molecules
in the deciding tier to support the same phase exclusively. An unresolved
offset stops the run.

Reads that cross the template boundary are aligned to its overlapping portion
and clipped at run boundaries. Those overhangs can later support extension.
A tig containing exactly one packaged read bypasses consensus and emits the
oriented, clipped read if it is eligible.

### Homopolymer run lengths

Matching HPC runs contribute their raw lengths. The caller filters poor local
alignments and requires adjacent matching runs and 500 raw query bases of
flank by default. At a biological end it can use a shorter outward flank
while retaining the inward requirement. Packaged clipping is respected, and
partial runs do not vote. Use `--hp-flank-bases` to adjust the flank or
`--no-hp-flank-filter` to disable it.

For each run, Loimi searches the tiers in this order.

1. Use the first tier with enough uniquely placed observations.
2. If none qualifies, use the first tier with enough unique and multiply
   placed observations combined within that tier.
3. If depth is still too low, retain the evidence from the first tier with
   observations.

The preferred depth is five (`--min-run-support`). `--unique-only` excludes
multiply placed votes. Uniqueness is based on the stored placement count and
distinct occurrences in the package. A repeat placement can still help infer
the offset even when it cannot vote. With the default `--missing-run one`,
Loimi trims consecutive unsupported runs from the biological ends. Internal
unsupported runs remain one base each. A tig with no supported runs fails.
`--missing-run error` fails on any unsupported run before trimming.

Before trimming, the truncation guard checks the draft for stretches of at least
50,000 unsupported runs with at least three eligible unique placements
expected at every run. Only then does Loimi retry nearby failed unique
placements, using exact anchors within 65,536 runs of the predicted position.
Recovered reads supply draft lengths only inside those stretches. Their original
placements still count toward expected coverage. If a qualifying gap remains
after the retry, Loimi stops before publishing output and reports the tig and
the zero-based, half-open HPC interval.

The empirical call is the most common run length. Ties favor the length with
the lowest total absolute distance to the observations, then the shorter
length.

#### Optional run-length model

Models affect the length estimate after tier selection. For each base and
candidate true length, Loimi sums the log likelihood of the observed read
lengths and chooses the best candidate without a length prior.

- `--tier-model LA=models/revio.run-model.tsv` selects the original Revio
  HiFi model passed by Verkko.
- `--tier-model LA=models/revio-49bp.run-model.tsv` selects the Revio fit
  with smoothed signed length errors for longer A/T runs. It preserves the
  original estimates for modal A lengths through 32 bp, modal T lengths
  through 31 bp, and all C/G lengths. The extension uses at least five
  observations and applies only to modal lengths through 49 bp. Beyond
  49 bp, the original empirical mode still applies.

Direct runs can supply a different model for each tier. The selected model
also applies when polishing re-estimates a homopolymer length.

### Repeat refinement

`--repeat-refine` looks for uncertain run assignments in short repeats before
draft expansion. It uses reads spanning distinguishing anchors on both sides
to compare alternative run lengths against the current draft. A change
requires improvement in the combined alignment score and preference from a
majority of scoring molecules. The HPC base order stays fixed. The direct
CLI defaults are a 6,000 raw base window including context and 256 spanning
placements (`--repeat-max-window` and `--repeat-max-reads`). Windows that
exceed a limit or lack support keep the original calls.

### End extension and polishing

Under the default missing-run policy, Loimi trims unsupported template runs,
including leading and trailing Ns, before raw alignment. End extension uses
anchored read overhangs at the trimmed biological end, including query bases
clipped during trimming.

`--max-error` (default `0.15`) controls read alignment, the terminal anchor
check over up to 100 alignment columns inside the contig, and overhang
alignment and vote filtering outside the contig. `--hpc-filter-error`
(default `0.15`) controls local voting during draft HPC expansion.

The caller starts with a seed from the first adequately supported tier,
repairs the seed path with read evidence, and stops its call at the first
unsupported run. An alternate seed can add a supported continuation if it
aligns from the same boundary and agrees across the final 500 alignment
columns before the join, or the full overlap if shorter. This separate splice
check allows up to 5% mismatches or indel bases (25 edits in 500 columns)
and requires exact matches in the final five columns, or across the entire
overlap if it is shorter than five.
Each added run requires two distinct read IDs by default. Use
`--min-end-support` to change that depth and `--max-end-extension` to change
the default cap of 50,000 raw bases per end. `--no-extend-ends` disables this
step during polishing.

Polishing makes one pass over raw alignments to the draft. It calls supported
substitutions and short indels, grouping differences from the same read when
normalizing one event reaches another. It checks unique groups in tier order
before considering multiply placed groups. The default thresholds are five
supporting reads, 90% support in the selected group, and a 500-base limit per
event allele (`--min-polish-support`, `--min-polish-fraction`, and
`--max-polish-indel`). When both strands span an event in the selected group, both
must support it. A local realignment separately re-estimates uncertain
homopolymer lengths. `--no-linked-events` and `--no-hp-realign` disable those
steps independently.

## Outputs

Files use the `--output PREFIX` unless a separate CRAM path is specified.

| File | Contents |
| --- | --- |
| `.fasta` | Final consensus |
| `.template-offsets.tsv` | Inferred HPC offsets, method, and support per tig |
| `.run-calls.tsv` | Input HPC run, unextended draft coordinates, called length, selected tier, depth, and modal count |
| `.read-decisions.tsv` and `.summary.json` | Read eligibility and alignment decisions, and counts for each stage |
| `.draft.fasta` and `.non-hpc-edits.vcf` | With polishing, the draft after any extension and all accepted edits, including homopolymer edits |
| `.end-extensions.tsv`, `.repeat-refinement.tsv`, `.hp-realignment.tsv` | Diagnostics when the corresponding stage runs |
| `.models.tsv` and `.region.tsv` | Model assignments or crop coordinates, when requested |
| CRAM, `.crai`, and `.fasta.fai` | Sorted, indexed alignments with an embedded reference, when requested |

VCF positions are one-based against the saved draft. To compare a run-call
coordinate with that draft after left extension, add `left_added` from
`.end-extensions.tsv`. Trimmed template runs retain their HPC indexes in
`.run-calls.tsv` and have length zero at the corresponding draft boundary.
Regional run calls for multi-read tigs include the
processed prefix and context. If a run fails, inspect the retained
`PREFIX.work.*` staging directory.

CRAM uses the final sequence and stores the read name, strand, clipping,
tier read group, and final-reference NM and MD tags. The first emitted
placement of each read ID in package order is primary, and repeats are
secondary. MAPQ is 60 for unique placements and is scaled by placement count
for ambiguous placements (3 for two placements, 2 for three). Unknown
multiplicity with a single observed placement gets MAPQ 0. Primary assignment
is per invocation. A successful HPC vote can still be followed by a failed
raw alignment, so the number of reads used for consensus can differ from the
number of CRAM records.

## Diagnostics and development

For calibration or debugging, `--evidence-sites FILE` accepts rows of
`TIG RUN` using zero-based input HPC indexes and writes
`.run-evidence.tsv` with run-length histograms before tier selection and
repeat refinement. Add `--evidence-read-votes` for per-placement details.
`--evidence-exclude-reads` excludes listed numeric read IDs from the diagnostic
only. Use `build/bin/extract-regions` (built by `make test`) for native fixtures
when you need evidence export on a smaller input. Its region list takes
`OUTPUT_PREFIX HPC_BEGIN HPC_END` rows, and its separate offset argument must
be verified independently.

Model files use the header `HPC_RUN_MODEL_V1 OBSERVED_MAX MINIMUM_DEPTH`,
followed by rows of `BASE TRUE_LENGTH TRAINING_LOCI` and probabilities for
observed lengths 0 through `OBSERVED_MAX`. The last bin includes larger
observations. For each modeled base, true lengths are contiguous from one.

`HPC_RUN_MODEL_V2` retains the same primary rows and adds
`TAIL_RADIUS OUTLIER_FRACTION MIN_OUTLIER_BINS` to the header. Each additional
`tail BASE TRUE_LENGTH ERROR PROBABILITY ...` row gives a distribution of
signed read length minus true length. The tail applies only when the
modal length is outside the primary range and has a corresponding tail row.
It scores tail candidates within the given radius of the mode. The outlier
mass is divided among at least `MIN_OUTLIER_BINS` lengths, or as many bins
as the longest observation if it is larger.

[scripts/calibrate_runs.py](scripts/calibrate_runs.py) trains V1 tables from
truth-labeled evidence and evaluates them on separate windows. Its
`--help` describes the entry point, and the script validates the input
manifest and evidence files.

Loimi processes one tig at a time and shares decoded read sequences across
repeated placements. `--batch-bases` limits alignment batch size (8 million
raw bases by default), while total memory also depends on decoded reads,
template length, stored evidence, and polishing. The log reports peak process
RSS, and samtools uses its own memory when sorting CRAM.

See [test coverage](tests/README.md), the [maintainer guide](MAINTAINING.md),
and the [design history](CONSENSUS_V2_DESIGN.md). The original code is licensed
under [MIT-0](LICENSE). See [credits](CREDITS.md) for upstream dependencies and
citations.
