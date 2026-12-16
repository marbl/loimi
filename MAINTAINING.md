# Maintaining Loimi

The [README](README.md) describes current behavior and the CLI.
The [design document](CONSENSUS_V2_DESIGN.md) explains the algorithm and its rationale.
This guide describes the implementation contracts to preserve when changing Loimi.

## Module map

| File | Responsibility |
| --- | --- |
| `src/options.hpp`, `src/options.cpp` | Configuration defaults, CLI parsing and validation |
| `src/io.hpp`, `src/io.cpp` | FASTA, literal-argument subprocess execution |
| `src/core.hpp` | Algorithm interfaces, coordinate conventions and ownership contracts |
| `src/core.cpp` | RLE, alignment adapters, local HPC filtering and empirical run estimator |
| `src/models.cpp` | Calibration file validation and likelihood estimator |
| `src/offsets.hpp`, `src/offsets.cpp` | HPC origin anchors, repeat-aware independent-read clustering and overlap validation |
| `src/coverage_guard.hpp` | Expected coverage sweep for long unsupported HPC intervals |
| `src/polish.cpp` | Raw-base candidate normalization, voting, edits and alignment tags |
| `src/hp_flanks.hpp` | Raw query flank eligibility, including usable template-boundary overhangs |
| `src/hp_refinement.hpp`, `src/hp_refinement.cpp` | Sparse uncertain-run local realignment and rebuilt tier evidence |
| `src/repeat_refinement.cpp`, `src/repeat_anchors.hpp` | Repeat detection, anchor matching, and bounded run-assignment repair |
| `src/ends.cpp` | Coverage-supported extension at biological template ends |
| `src/parallel.hpp` | Bounded worker scheduling and joined exception propagation |
| `src/main.cpp` | Native package ownership and pipeline stage orchestration |

The pipeline still owns the tier-by-tier dense/sparse evidence accumulator in
`main.cpp`. It is intentionally not replaced with a generic graph framework or
one pileup object per chromosome base. Further extraction should preserve its
storage lifetimes and original placement order, not just its final sequence.

## Invariants to preserve

- HPC run indexes, raw draft coordinates, and final sequence coordinates are
  different spaces. Internal ranges are zero-based, half-open; SAM/VCF positions
  are one-based. Run diagnostics describe the original unextended draft.
- Regional offset validation uses the same separated layout windows as a
  full-tig run. The truncation guard checks only the HPC runs overlapping the
  emitted draft crop. Keep failed HPC alignments in the guard's expected
  coverage so alignment failures cannot hide a long evidence gap. A recovered
  placement uses its validated coordinates for voting inside guard intervals
  and its original layout interval for the guard. Release failed unique read
  sequences after the guard has decided whether they are needed for recovery.
- Trim unsupported biological ends after the guard and before lifting raw
  alignments. Trimmed HPC runs occupy zero draft bases. Convert excluded query
  runs to oriented raw soft clips so extension can use read-supported overhangs.
  Keep packaged clipping excluded from extension.
- Run calling tries qualifying unique tiers in user order, then qualifying
  pooled evidence within each tier, then sparse fallback. No cross-tier pooling.
  End extension deliberately has no sparse fallback. Polishing has its own
  documented allele-fraction/strand gates; do not silently unify the policies.
- Read names determine only the configured tier. Placement counts determine
  uniqueness. Repeated placements share immutable bases; the first successfully
  exported occurrence is primary. Sorting the processing index is safe; sorting
  the original placement vector changes this output contract.
- `Alignment::bases()` includes soft clips and is oriented to the reference.
  `ops` may be packed or expanded according to `packed_ops`. Read RLE and expanded
  traces are temporary, not chromosome-lifetime objects.
- Models, alignment scoring, tie-breaking, filtering, and voting thresholds
  affect QV. Treat changes there as algorithm changes, not cleanup.
- cnspack is native ABI-dependent. Keep using the matching Verkko reader and
  build, and do not change third-party source as part of local refactoring.

## Development loop

`make` builds the executable. `make test` runs the C++ unit tests and Python
integration and calibration tests. Supply `VERKKO_ROOT` outside the expected
submodule layout.
Use a fresh `BUILD_DIR` after changing compiler or build flags. Keep the
Makefile source/test lists in sync when adding modules.

Expansion-only runs must avoid raw alignment work. Use the README for
the settings that enable polishing, end extension, and CRAM export.

1. Preserve a known-good executable before a behavior-preserving change.
2. Add a small deterministic regression for the affected contract. Prefer
   comparing optimized code with a simple reference algorithm over timing tests.
3. Format touched C++ with `.clang-format`, build, and run
   `make test`. C++ checks throw even in Release.
4. Use `tests/compare_versions.py` on a representative native fixture, with
   polishing and CRAM when relevant. The script requires a fresh work directory,
   preserves logs, compares text artifacts and decoded SAM records byte-for-byte,
   and checks CRAM integrity. Do not compare compressed CRAM bytes or path-bearing
   headers as a substitute for alignment equivalence.
5. For a biological algorithm change, additionally measure QV and compare to
   independent truth. Matching a baseline executable only proves equivalence,
   not that either sequence is biologically correct.

For memory/undefined-behavior checks, use a separate Make build directory,
retaining the same `VERKKO_ROOT` and compatible `CXX`:

```sh
make -j4 test BUILD_DIR=build-sanitize \
  CXXFLAGS='-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer' \
  LDFLAGS='-fsanitize=address,undefined'
```

This instruments this project's code, not the already-built Verkko archive.
Plain `make` omits test binaries and does not require Python.

Example (common input/tier flags follow the final `--`):

```sh
python3 tests/compare_versions.py \
  --before build/bin/hpc-consensus-before-maintenance \
  --after build/bin/hpc-consensus --work /path/to/new-comparison --cram -- \
  --import fixture.cnspack --template-hpc fixture.fasta \
  --tier 'LA=hifi_m*' --tier-model LA=models/revio.run-model.tsv \
  --tier 'LAO=hifi_[0-9a-ln-z]*' --tier 'UL=ont_*' \
  --threads 4 --polish-non-hpc
```

## Performance and memory

### Allocation lifetimes

| Stage | Storage and limits |
| --- | --- |
| Package scanning | The placement prepass reads one native read record at a time and retains package-wide placement counts. Main processing holds decoded reads for the active tig. Repeated placements share the decoded sequence, with a second copy only when the opposite orientation is needed. A regional run still scans the native package and loads the template FASTA, but retains reads only for the working prefix and its context. |
| HPC alignment and voting | Batches target `--batch-bases` raw bases (8 million by default) or 4,096 placements, whichever threshold comes first. The last admitted read can take a batch over the base target. Read run arrays and expanded traces are temporary. Later stages retain packed traces only when needed. |
| Draft construction | The dense vote bins, vote classes, and pending histograms are released before allocating the HPC-to-raw coordinate prefix array. Selected calls stay live while the draft is built. The calls are then released, and the coordinate array is released after the initial raw alignment stage. The truncation guard sweeps read interval endpoints only when it finds a long evidence gap. Its additional storage scales with gaps and eligible reads. |
| Raw alignment and polishing | Each alignment worker re-encodes its read and expands its trace locally. Worker scratch grows with the reads and intervals aligned concurrently. Polishing borrows sequences and packed traces, stores candidate events that pass the size, boundary, and homopolymer filters, and uses indexed interval endpoints to compute spanning depth. |
| CRAM output | Final realignment also uses the base and placement batch limits. Expanded traces are released as records are written. Workers realign independently and SAM emission stays serial in package order to preserve primary selection. Temporary SAM and sort files can require substantial disk space. |

On a typical 64-bit build, the dense voting arrays use approximately **26 bytes
per HPC run**: 8 bytes for the current bin, 16 for the selected call, and two
one-byte arrays for the vote class and call flags. For 170 million runs, that
is 4.42 GB (4.12 GiB). The dense allocation is independent of tier count.
Sparse overflow histograms and pending evidence are additional costs.
Pending evidence stores one 16-byte record per distinct observed length in a
below-threshold unique histogram for later pooling within that tier. With
the default support threshold of five, a pending histogram can have up to
four records per run per tier, before container overhead and spare capacity.
Increasing the threshold can increase that storage.

The coordinate prefix uses about 8 bytes per run on a 64-bit build, or 1.36 GB
(1.27 GiB) for the same 170-million-run tig. It coexists with the selected calls
and growing draft, so the dense voting estimate alone cannot predict peak
memory. Shared reads, diagnostic histograms, and alignment workspace also
contribute. Bounds on repeat windows and terminal overhangs limit individual
operations. Batch size alone cannot predict total RSS or bound a worker's
aligner workspace.

### Performance invariants

- The initial raw alignment can use the edit count from the expanded HPC
  trace as an Edlib search bound for the same sequence intervals and clipping.
  Final CRAM realignment bounds the search by accounting for edits that touch
  each read. These bounds must preserve the error limit and canonical trace.
- Use views to write FASTA and avoid reference-sized copies during edit
  application. Reuse the draft buffer when there are no edits. A lifetime
  improvement in a later stage may leave the overall peak unchanged.
- Keep external commands on the `posix_spawnp` path in `src/io.cpp`. Launching
  samtools with `fork` can incur extra page-table and memory commit overhead in
  a process that still has a large address space.
- Let allocation failures propagate after workers join. Treating resource
  exhaustion as an ordinary read rejection can silently discard evidence.
  A failed run retains its staging directory for diagnosis.

### Measuring changes

Measure sequential runs with the same optimized build settings, input, model,
options, and thread count. Repeat and alternate the order if the difference
is small. Record wall time, CPU time, and peak RSS separately. Use
`/usr/bin/time -l` on macOS (peak RSS in bytes) or `/usr/bin/time -v` on Linux
(peak RSS in KiB).

Caller `[memory]` lines show the process high-water mark in GiB across the
whole invocation. The first stage that raises it helps locate the allocation.
A later flat or high value says nothing about how much memory that stage
currently holds. Loimi's stage logs exclude child memory. For CRAM runs,
measure samtools sort or the whole job if the scheduler charges the parent
and child together.

Compare exact alignments as well as the final FASTA when optimizing alignment
or changing batch sizes. Small fixtures are good output-equivalence checks.
Use a representative large tig to verify memory and runtime at the scale
where the optimization matters.
