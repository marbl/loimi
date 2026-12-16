# Testing hpc-consensus

## Automated tests

After building, run from the module directory:

```sh
make test
```

Add `VERKKO_ROOT=/path/to/verkko` for a separate checkout, and set `CXX`
externally if the default compiler is unsuitable.

`hp-refinement` covers model uncertainty, tier selection, ambiguous fallback
and rebuilt-evidence flank filtering. `hp-flanks` checks exact distance limits,
adjacent-match requirements, and usable overhang context at either end.
`native-hp-refinement` exercises the default combined behavior, independent
disable switches, a genuine corrected run, and final-reference CRAM output.
`native-end-flanks` verifies that default 500-bp filtering excludes short
interior votes while allowing extension at both ends, including reverse reads.

`linked-events` checks equivalent split/contiguous CIGAR representations,
the independent-event disable mode, and 2,000 generated haplotypes whose
normalized edits must exactly reconstruct the read. Grouping cannot invent
alleles by joining events from different reads.

The older tiny `native-package` and `native-offset` fixtures explicitly disable
HP flank filtering and refinement because they lack 500-bp query context.
The dedicated HP/end fixtures exercise the production defaults instead.
`maintenance` also verifies default CLI configuration, disable/re-enable
controls, and rejection of removed experimental options.

`core` tests run encoding (including long homopolymers), reverse complement,
name glob ordering, run-mode/tie selection, tier fallback/support, alignment
operation conventions, NM/MD generation, substitution and insertion correction,
homopolymer exclusion, and coordinate lifting.

Boundary regressions cover left/right/two-sided HPC overhang clipping, retained
boundary reads in native packages, soft-clipped CRAM records, and final-reference
NM/MD validation with `samtools calmd`.

Memory-refactor regressions compare one-read-sized and default batches, including
multi-tier fallback with minimum run support greater than one. Core tests cover
packed traces and compare indexed polishing depths with a brute-force scan over
100 deterministic randomized read sets. Biological equivalence is checked against
a preserved pre-refactor executable on E. coli with polishing and CRAM enabled.

`native-package` uses the selected Verkko checkout's `sqStoreCreate` and
`layoutToPackage` executables to generate real packages in a temporary directory.
It checks tier priority, ambiguous-read removal, reverse orientation, deterministic
thread counts, unmatched-read and existing-output errors, all four combinations
of correction/CRAM, and an actual incorrect-template-base correction. With
samtools available, it decodes CRAM, checks single primary placements and indexes,
and checks corrected-reference tags with `samtools calmd`.

CRAM checks are skipped if samtools is absent; a passing test in that environment
does not validate export. These synthetic fixtures are regression checks, not
biological accuracy or performance benchmarks.

## E. coli test bundle

Please provide a directory (or paths) containing:

1. The `.cnspack` file(s) to process, from the compatible Verkko build.
2. The corresponding HPC path/template FASTA in the exact packaged layout
   coordinate system. Use numeric tig IDs or matching `tig`/`piece`-prefixed IDs.
3. The ordered read-name wildcard tiers, including how unmatched reads should
   be handled. Example names from each technology help verify the patterns.
4. Optionally, the existing Verkko consensus for a direct baseline comparison.
5. Optionally, a trusted same-strain reference for accuracy assessment, including
   plasmids if relevant. A different-strain reference cannot distinguish all
   real variation from consensus errors.

Also identify the Verkko revision/build that made the packages and any known
layout trimming or coordinate shifts. A raw read FASTA is not needed because
the reads are in the package. Keep input files unchanged; runs use fresh prefixes.

Once supplied, the planned checks are:

- Confirm template IDs, lengths, HPC form, and placement compatibility.
- Run fast consensus; inspect unsupported runs, read rejection reasons, and
  tier usage, and verify that recompressing the output recovers the template.
- Run correction only, CRAM only, and both, recording elapsed time and peak
  memory with a platform-appropriate external timing tool.
- Compare sequences across modes and audit every reported correction against
  the saved draft. CRAM-only must not change the consensus.
- Decode/index-check CRAM, verify unique primary read names, CIGAR consumption,
  and NM/MD against the final FASTA.
- Compare with the baseline/reference when available, reporting substitutions,
  indels, and homopolymer errors separately and accounting for circular origin,
  orientation, and genuine strain differences.

This checklist describes how to repeat a biological evaluation; synthetic test
success alone is not a biological quality claim. Keep benchmark inputs and
results outside the tracked test suite.

## Maintenance and equivalence tests

`maintenance` runs 1,000 deterministic differential cases for insertion
normalization and edit application, covering packed/expanded traces, long repeat
shifts, substitutions, deletions and insertions. It also checks malformed edit
intervals, numeric parsing and FASTA wrapping. Checks stay enabled in Release.
Worker tests verify exactly-once execution and joined propagation of allocation
failures. Sanitizer builds are described in `../MAINTAINING.md`.

`compare_versions.py` accepts two executables and common native input arguments.
It compares all generated text artifacts and decoded CRAM records, retaining
timing logs and a JSON report in a new directory. See `../MAINTAINING.md` for
usage, module boundaries, coordinate contracts and benchmarking cautions.

Both biological end directions have synthetic regressions: molecule-count
support, reverse orientation, automatic/explicit/disabled extension, side flags,
internal regional boundaries and CRAM NM/MD validation.
# Offset fallback regressions

`offsets` checks internal exact anchors, whole and partial overlaps,
short-anchor rejection, repeated-template rejection, signed offsets,
coordinate-constrained rejection of a wrong origin, local coordinate
uncertainty, cross-tier sparse support, UUID deduplication, and rejection of
equally supported distant candidates. Tier-selection regressions cover split,
tied, and insufficiently corroborated higher tiers falling through, while a
decisive higher tier still wins over more numerous lower-tier observations.
`native-offset` generates a single native package containing four tigs with
reads overhanging both template ends. The second has five agreeing reads,
one offset outlier, and one uninformative read; the third has no unique reads.
The fourth has two noisy reads in different tiers and no long exact anchors.
Both full-package and region modes must finish with `--no-extend-ends`.
Additional fixtures verify that independent layout windows can replace an
incorrect early offset and that one outlying window cannot displace it.
The `core` suite checks the truncation guard at its length and depth thresholds,
including adjacent placement intervals, a shortened gap, and an interruption
in expected coverage. These tests use synthetic data.

The offset suite also checks split votes across copies of an exact repeat
with a stray phase, competing phases, and read identity deduplication.
Native fixtures introduce a 14-kb layout shift in either direction, with
reads on both strands. They verify correct expansion inside a qualifying
gap, normal calls outside it, and no retry for subthreshold gaps or short
regional crops. A covered tail with irreconcilable read sequence must still
trigger the guard and leave the FASTA unpublished.

Terminal regressions also cover reads ending at the template edge without any
overhang, default two-molecule extension versus one-molecule rejection and an
explicit higher support threshold, and tied one-sided boundary endpoints.
Native fixtures trim unsupported sequence at both ends, check reverse-strand
CRAM coordinates and NM/MD, and compare telomere extension after trimming
with extension from the identical supported core.
Negative cases preserve inward flank/adjacent-match requirements, interior
short-read filtering, and two-sided placement ambiguity rejection.

## Optional repeat refinement

`repeat_refinement.cpp` checks automatic detection and rejection of uniform
calls, positive-run backbone projection and resource limits, synthetic repeat
correction without supplied target coordinates, read-budget no-change behavior,
and fallback to a sufficiently covered lower unique tier. Haplotype-conflict
controls retain or recover six unique higher-tier molecules against 24
ambiguous or lower-tier molecules, exercise ambiguous-only fallback, and
retain the draft when unique alleles tie. Large synthetic repeat controls
exercise 10/12/15-kb limits separately for draft-window admission and for
anchored read intervals: a severely underexpanded draft can fit while its
correct supporting read intervals exceed the limit. Both controls remain
unchanged at 10/12 kb and are corrected at 15 kb. The test is part of
`make test`. Native HG002 off/on benchmark scripts and large fixtures remain
outside Git under `hg002-test/native-repeat-module`; their report records
automatic detection, Q100 accuracy, runtime and child-process peak RSS.
