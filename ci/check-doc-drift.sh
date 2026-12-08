#!/usr/bin/env bash
# ci/check-doc-drift.sh — doc/code drift guards (doc_v4 03-architecture.md §3.6).
#
# Every guard asserts a claim a STATUS file makes about the code, so a
# reversal of the code fails here instead of silently contradicting the
# documentation (the 01 F4-2 class of error: "C3 not done" while the code
# was done).
#
# Usage: bash ci/check-doc-drift.sh   (exit 1 on drift)
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

fail=0
check() {
    local label="$1"; shift
    if "$@"; then
        printf 'ok   %s\n' "$label"
    else
        printf 'DRIFT %s\n' "$label" >&2
        fail=1
    fi
}

# docs/rounds/v3/STATUS.md: C3 (reed-filter is noodles-free) is done.
check "reed-filter has no noodles dependency (doc_v3 C3)" \
    bash -c '! grep -q noodles crates/reed-filter/Cargo.toml'

# docs/rounds/v3/STATUS.md: C4 (reed-qc merged into reed-stats) is done.
check "the reed-qc crate is gone (doc_v3 C4)" \
    bash -c '[ ! -d crates/reed-qc ]'

# docs/rounds/v2/05-naming.md §4: no version suffixes on types.
check "no FilterSpecV2/SiteRulesV2 remain (doc_v2 05 §4)" \
    bash -c '! grep -rq "FilterSpecV2\|SiteRulesV2" crates/*/src'

# doc_v4 02 §5 (W0b): the plink2 spellings are the real flags; the withdrawn
# --max-missing family survives only as parse-time errors (never as aliases).
# NOTE: these three guards report DRIFT until W0b lands -- expected, since the
# documents are reverted and the code is not yet.
check "the withdrawn --max-missing flags error (doc_v4 02 §5.2)" \
    grep -q 'fn removed_max_missing' crates/reed-cli/src/cli/filter_flags.rs
check "no text points at the withdrawn --max-missing name (doc_v4 02 §5.2)" \
    bash -c '! grep -rq "use --max-missing" crates/*/src'
check "the funnel ids are after_mask.missing / sample.mind (doc_v4 02 §5.3)" \
    grep -q 'after_mask.missing' crates/reed-filter/src/funnel.rs

# doc_v4 W1: index documents and enforces its file-only input.
check "reed index rejects stdin (doc_v4 W1/F4-4)" \
    grep -q 'stdin is not supported' crates/reed-cli/src/translate/index.rs

# doc_v4 03 §3.3: the verbosity contract lives in one place.
check "the shared Verbosity enum exists (doc_v4 03 §3.3)" \
    grep -q 'pub(crate) enum Verbosity' crates/reed-cli/src/cli/verbosity.rs

# doc_v6 06 Y0 / A6-22 + doc_v0.7 F-09: the unsound AVX-512 count kernel was
# deleted, leaving the mmap as the only audited `unsafe` site (doc_v6 03 §5).
# Since 0.7 the mmap call lives in its own whitelist module
# (`chunk/mmap.rs`) with a module-level allow and a removal plan. A new site
# must change the docs and this guard first. Test-only allocators
# (`crates/*/tests/`) are excluded: they cannot ship in the binaries.
check "the only production allow(unsafe_code) is chunk/mmap.rs (doc_v6 06 Y0, doc_v0.7 F-09)" \
    bash -c '[ "$(grep -rl "allow(unsafe_code)" crates --include=*.rs | grep -v "/tests/" | wc -l)" -eq 1 ] &&
        grep -q "allow(unsafe_code)" crates/reed-io/src/chunk/mmap.rs &&
        ! grep -q "allow(unsafe_code)" crates/reed-io/src/chunk/bgzf.rs'
check "the unsafe whitelist carries a removal plan (doc_v0.7 F-09)" \
    grep -q "Removal plan" crates/reed-io/src/chunk/mmap.rs

# doc_v26 V26-03 / review item 3: the --threads ceiling is a user-facing
# constraint, so the spec row and the code constant must agree.
check "the --threads ceiling is documented (doc_v26 V26-03)" \
    bash -c 'grep -q "pub const MAX_THREADS: usize = 1024;" crates/reed-engine/src/budget.rs &&
        grep -q "1–1024" README.md &&
        { [ ! -f docs/spec/cli.md ] || grep -q "上限 1024" docs/spec/cli.md; }'

# doc_v5 03 §6 / A5-3: the stale names are gone from the code.
check "no code says sample.max_missing (doc_v5 A5-3)" \
    bash -c '! grep -rq "sample\.max_missing" crates/*/src'
check "no code says --fst-pops (doc_v5 A5-3)" \
    bash -c '! grep -rq -e "--fst-pops" crates/*/src'

# doc_v5 03 §6 / C-2: the deprecated `reed qc` subcommand is gone.
check "reed qc is gone (doc_v5 03 C-2)" \
    bash -c '! grep -q "Command::Qc" crates/reed-cli/src/main.rs'

# doc_v5 08 §6.4: the front/back-end boundary. The front end depends on the
# facade alone; the backend never prints; the facade is a re-export list.
check "reed-cli depends only on the facade (doc_v5 08 §6.4.1)" \
    bash -c '! grep -qE "reed-(core|io|engine|stats|filter)" crates/reed-cli/Cargo.toml'
check "the front end never compiles plans or assigns groups (doc_v5 08 §6.2)" \
    bash -c '! grep -rqE "assign_groups|plan::compile" crates/reed-cli/src --include=*.rs'
check "the backend never prints to stdout/stderr (doc_v5 08 §6.4.2)" \
    bash -c '! grep -rqE "eprintln!|println!" crates/reed/src crates/reed-core/src crates/reed-io/src crates/reed-engine/src crates/reed-stats/src crates/reed-filter/src --include=*.rs'
check "the facade's modules are the prelude and the hidden frontend (doc_v5 08 §6.4.3, doc_v30 P3)" \
    bash -c '[ "$(grep -c "^pub mod" crates/reed/src/lib.rs)" -eq 2 ] &&
        grep -q "^pub mod prelude" crates/reed/src/lib.rs &&
        grep -q "^pub mod frontend" crates/reed/src/lib.rs &&
        grep -B1 "^pub mod frontend" crates/reed/src/lib.rs | grep -q "^#\[doc(hidden)\]"'

# doc_v5 08 §4 L-1: the README describes v0.3, not the v0.2 API.
check "the README has no v0.2 API examples (doc_v5 08 §4 L-1)" \
    bash -c '! grep -qE "WindowBuffer|exec::execute|--groups" README.md'

# doc_v0.7 §7.2: the user-facing docs state the workspace version. The docsite
# landing and install pages lagged at 0.4.0 while the crates bumped to 0.7.0.
check "the docs site states the workspace version (doc_v0.7 §7.2)" \
    bash -c 'version=$(sed -n "s/^version = \"\(.*\)\"/\1/p" Cargo.toml | head -1) &&
        grep -q "Current version ${version}\." docsite/src/content/docs/index.md &&
        grep -q "当前版本 ${version}。" docsite/src/content/docs/zh-cn/index.md &&
        grep -q "reed ${version} (" docsite/src/content/docs/install.md &&
        grep -q "reed ${version} (" docsite/src/content/docs/zh-cn/install.md'

# doc_v5 08 §4 L-3: reed-io no longer re-exports noodles.
check "no noodles re-export remains (doc_v5 08 §4 L-3)" \
    bash -c '! grep -rq "noodles_vcf" crates'

# doc_v5 06-layout / 07 X2: the directory tree moved; no top-level doc_vN/
# or scripts/ remains, and the docs index uses the new paths.
check "the top-level doc_vN/ dirs are gone (doc_v5 X2)" \
    bash -c '! ls -d doc_v[0-9] 2>/dev/null | grep -q .'
check "scripts/ is now ci/ (doc_v5 X2)" \
    bash -c '[ ! -d scripts ] && [ -f ci/check-doc-drift.sh ]'
check "the docs index has no doc_vN/ path (doc_v5 X2)" \
    bash -c '[ ! -f docs/README.md ] || ! grep -rq "doc_v[0-9]/" docs/README.md'
check "the gold products live under target/ (doc_v5 X2)" \
    bash -c '[ ! -d gold/work ] && [ ! -d gold/out ]'

# doc_v5 03 §5 / 07 X3: the summary consumes the reports scan; it has no
# scanner of its own any more.
check "the summary has no second scanner (doc_v5 X3)" \
    bash -c '! grep -qE "GenotypeScanner|QcScratch" crates/reed/src/stats/writers/summary.rs'

# doc_v5 05 §3.4 / X4.4: the LD path is chunk-boundary independent — the
# worker carry resets per chunk and the sink owns every cross-chunk pair.
# doc_v6 02 §2.2 / 06 Y1: the stats LD path collects the site-major matrix
# (the reducer only concatenates runs); the head/tail carry is retired.
check "the stats LD path is matrix-based, carry retired (doc_v6 06 Y1)" \
    bash -c '! grep -rq "The LD carry is per chunk" crates/reed/src/stats/ && grep -rq "ld_matrix" crates/reed/src/stats/'

# doc_v6 Y6 S4: job.rs is split into request/run/sink, and the flat table
# renders from structured rows (no text buffer in the sink, no tsv field).
check "stats/job.rs is split into request/run/sink/driver (doc_v6 Y6 S4)" \
    bash -c '[ ! -f crates/reed/src/stats/job.rs ] && [ -f crates/reed/src/stats/run.rs ] && [ -f crates/reed/src/stats/sink.rs ] && [ -f crates/reed/src/stats/request.rs ] && [ -f crates/reed/src/stats/driver.rs ]'
check "the stats report carries no pre-rendered tsv (doc_v6 Y6 S4)" \
    bash -c '! grep -q "pub tsv" crates/reed/src/stats/request.rs'

# doc_v6 06 Y0 / E6-13: vendor vocabulary is out of the production code
# (test directories keep the reference-tool names, naming.md §2.5).
check "no pixy vocabulary in production src (doc_v6 E6-13)" \
    bash -c '! grep -rniE "\bpixy" crates/*/src --include=*.rs'

# doc_v6 06 Y0 / E6-14: the non-standard `ponytail` markers are gone.
check "no ponytail markers remain (doc_v6 E6-14)" \
    bash -c '! grep -rq ponytail crates'

# doc_v6 06 Y0 / E6-16: one module style — no `foo.rs` + `foo/` sibling pairs.
check "no sibling foo.rs + foo/ module pairs (doc_v6 E6-16)" \
    bash -c 'for d in crates/*/src; do for f in "$d"/*.rs; do [ -d "${f%.rs}" ] && exit 1; done; done; exit 0'

# doc_v6 06 Y0 / E6-16: every product crate defines its error in error.rs.
check "the four product crates have error.rs (doc_v6 E6-16)" \
    bash -c '[ "$(ls crates/reed-core/src/error.rs crates/reed-io/src/error.rs crates/reed-engine/src/error.rs crates/reed-filter/src/error.rs 2>/dev/null | wc -l)" -eq 4 ]'

# doc_v6 06 Y0 / E6-11: the binary carries its build provenance.
check "reed-cli has a build.rs for --version provenance (doc_v6 E6-11)" \
    grep -q 'REED_BUILD_COMMIT' crates/reed-cli/build.rs

# doc_v6 06 Y0 / E6-10: the declared license has its texts.
check "LICENSE-MIT and LICENSE-APACHE exist (doc_v6 E6-10)" \
    bash -c '[ -f LICENSE-MIT ] && [ -f LICENSE-APACHE ]'

# doc_v8 01 §1 / D8-5b + D8-6: every rayon par_iter/into_par_iter in
# production src sits inside a run_auxiliary closure's *parallel branch*
# (`if parallel {`), never on the rayon global pool. D8-6 taught the lesson:
# a par_iter in the serial path still lazily spawns the 56-thread global
# pool. New par_* outside an `if parallel {` arm fails here and must be
# registered in docs/rounds/v8/01-review.md §1 first.
check "rayon parallelism is behind the parallel branch (doc_v8 D8-1/D8-6)" \
    bash -c 'for f in $(grep -rl "par_iter\|into_par_iter" crates/reed/src --include=*.rs); do
        n_par=$(grep -c "par_iter\|into_par_iter" "$f")
        n_guard=$(grep -cE "if parallel \{" "$f")
        [ "$n_par" -le "$n_guard" ] || { echo "unguarded par_iter in $f"; exit 1; }
    done; exit 0'

# doc_v8 D8-4: the per-contig caps read budget.auxiliary(), not the raw CLI
# thread count.
check "per-contig caps use budget.auxiliary (doc_v8 D8-4)" \
    bash -c '! grep -rn "max_prune: opts.threads\|max_ld_jobs: opts.threads" crates/reed/src'

# doc_v9 D9-7: spec §7.7 describes backpressure, not "over budget → error".
# The implementation follows v2/03 §4.2; the spec line was stale.
check "spec §7.7 describes backpressure, not an error (doc_v9 D9-7)" \
    bash -c 'test -f docs/spec/architecture.md && ! sed -n "/### 7.7/,/^### 7.8/p" docs/spec/architecture.md | grep -q "超出时报 \`EngineError::MemBudgetExceeded\`"'

# doc_v9 D9-2: the pipeline channels must honour the send result
# (`res.is_ok()`), never bind it to `_` and report success on a disconnect.
check "pipeline sends check their result (doc_v9 D9-2)" \
    bash -c '! grep -q "send(.*) -> _ => true" crates/reed-engine/src/pipeline.rs'

# doc_v9 D9-1: the reducer records its own errors before returning (`bail`):
# the helper exists and both error exits (the loop's `Err` and the panic arm)
# call it.
check "reducer errors go through bail (doc_v9 D9-1)" \
    bash -c 'grep -q "fn bail" crates/reed-engine/src/pipeline.rs && [ "$(grep -c "bail(" crates/reed-engine/src/pipeline.rs)" -ge 3 ]'

# doc_v9 D9-3: the newline path finalizes the stitcher on both the parallel
# and sequential paths, so an unterminated final record cannot be dropped.
check "NewlineStitcher is finalized at stream end (doc_v9 D9-3)" \
    bash -c '[ "$(grep -c "stitcher.finish()" crates/reed-engine/src/pipeline.rs)" -ge 2 ]'

# doc_v10 D10-1: the GT width follows the encoded value domain — INT8 ends
# at allele 62, INT16 at 16382 (2a+3 <= 127 / 32767). A regression to the
# old allele-domain thresholds (32766) truncates codes with `as i16`.
check "GT width follows the encoded value domain (doc_v10 D10-1)" \
    bash -c 'grep -q "fn gt_width" crates/reed-io/src/bcf/encode_native.rs &&
        grep -q "max_allele <= 16382" crates/reed-io/src/bcf/encode_native.rs &&
        ! grep -q "max_allele <= 32766" crates/reed-io/src/bcf/encode_native.rs'

# doc_v10 D10-2: a (NULL, count>0) descriptor is rejected at the one read
# gate (`Cursor::typed`), so the empty payload never reaches the renderers.
check "null descriptors with a nonzero count are rejected (doc_v10 D10-2)" \
    grep -q "null-typed descriptor has a nonzero count" crates/reed-io/src/bcf/record.rs

# doc_v10 D10-3: the dictionary is sparse (a BTreeMap), so an attacker
# `IDX=` cannot drive an allocation; the htslib ceiling is enforced.
check "the BCF dictionary is sparse and IDX-bounded (doc_v10 D10-3)" \
    bash -c 'grep -q "strings: BTreeMap<u32, Vec<u8>>" crates/reed-io/src/bcf/dict.rs &&
        grep -q "IDX_MAX" crates/reed-io/src/bcf/dict.rs'

# doc_v10 D10-4: BSIZE below the 18-byte header length is rejected in
# `parse_block_size`, before any caller slices or underflows.
check "undersized BGZF blocks are rejected (doc_v10 D10-4)" \
    bash -c 'grep -q "bsize + 1 < BGZF_HEADER_LEN" crates/reed-io/src/bgzf/block.rs'

# doc_v10 D10-5: the text index carries possibly-incomplete lines to the
# reducer and decodes each record once, whole (`feed`/`CarriedLine`); the
# worker no longer parses head/tail fragments.
check "the text index decodes carried fragments on the reducer (doc_v10 D10-5)" \
    bash -c 'grep -q "fn feed" crates/reed/src/index.rs &&
        grep -q "CarriedLine" crates/reed/src/index.rs &&
        grep -q "HeadEntry::Carried" crates/reed/src/index.rs'

# doc_v10 D10-6: plain gzip is read as a multi-member stream (htslib resets
# into the next member), not a single-member decoder.
check "plain gzip is decoded multi-member (doc_v10 D10-6)" \
    bash -c 'grep -q "MultiGzDecoder" crates/reed-io/src/chunk/plain.rs &&
        ! grep -qE "[^i]GzDecoder::new" crates/reed-io/src/chunk/plain.rs'

# doc_v10 D10-7: the output header declares PASS even when the input does
# not (htslib injects it on both sides).
# doc_v26 V26-10: the mutation moved behind the opaque header type, so the
# guard follows the behaviour (the filter calls with_pass_filter) and the
# implementation (reed-io declares PASS) rather than an old helper name.
check "the output header declares PASS (doc_v10 D10-7)" \
    bash -c 'grep -q "with_pass_filter()" crates/reed/src/filter/mod.rs &&
        grep -q "fn with_pass_filter" crates/reed-io/src/header/vcf_header.rs'

# doc_v10 D10-8: record field sizes go through the checked `field_bytes`
# helper, never a raw `type_width(ty) * count` product.
check "BCF field sizes are computed with checked multiplication (doc_v10 D10-8)" \
    bash -c 'grep -q "pub fn field_bytes" crates/reed-io/src/bcf/record.rs &&
        ! grep -rn "type_width(ty) \* count" crates/reed-io/src/bcf/render.rs crates/reed-io/src/bcf/encode_native.rs'

# ---- doc_v11 (facade API) --------------------------------------------------
# N1: `Levels`'s default is the window level, not the all-false bool tuple.
check "the default Levels is the window level (doc_v11 A11-1)" \
    bash -c 'grep -q "impl Default for Levels" crates/reed/src/stats/request.rs &&
        ! grep -q "derive(Clone, Copy, Debug, Default, PartialEq, Eq)" crates/reed/src/stats/request.rs'

# N2: the popgen driver borrows its request like its sibling drivers (the
# v14 rename: run_stats -> run_popgen, StatsRequest -> PopgenRequest).
check "run_popgen borrows its request (doc_v11 A11-2, doc_v14 §6)" \
    bash -c 'grep -q "request: &PopgenRequest" crates/reed/src/stats/driver.rs'

# N3: `to_args` reports unspellable requests as usage errors, never panics.
check "PopgenRequest::to_args errors instead of panicking (doc_v11 A11-3, doc_v14 §6)" \
    bash -c 'grep -q "pub fn to_args(&self, group_names: &\[String\]) -> Result<Vec<String>, crate::error::Error>" crates/reed/src/stats/render.rs &&
        ! grep -q "panic!" crates/reed/src/stats/render.rs &&
        ! grep -q "assert!" crates/reed/src/stats/render.rs'

# N5: `Error` is a sealed struct; the variant payload types stay out of the
# public surface.
check "the facade Error is sealed (doc_v11 A11-5)" \
    bash -c 'grep -q "pub struct Error(Box<ErrorInner>)" crates/reed/src/error.rs &&
        grep -q "^enum ErrorInner" crates/reed/src/error.rs'

# N6: the four drivers and their reports are all at the root (the v14
# rename: run_reports -> run_stats, ReportsOutcome -> StatsOutcome).
check "run_stats and its types are at the facade root (doc_v11 A11-6, doc_v14 §6)" \
    bash -c 'grep -q "run_stats" crates/reed/src/lib.rs &&
        grep -q "StatsOutcome" crates/reed/src/lib.rs &&
        grep -q "FilterReport" crates/reed/src/lib.rs'

# N8: the dead re-exports stay gone (bgzf/chunk are live front-end helpers).
check "no dead LdWindow/header re-exports (doc_v11 A11-8)" \
    bash -c '! grep -q "LdWindow" crates/reed/src/lib.rs &&
        ! grep -q "reed_io::{bgzf, chunk, header}" crates/reed/src/lib.rs'

# N9: OpenedInput keeps its transport fields crate-internal.
check "OpenedInput fields are crate-internal (doc_v11 A11-9)" \
    bash -c '! grep -q "pub source: Box<dyn ChunkSource>" crates/reed/src/input.rs &&
        ! grep -q "pub facts: HeaderFacts" crates/reed/src/input.rs'

# N13: one `--flag value` renderer shared by both to_args contracts.
check "the to_args flag renderer is defined once (doc_v11 A11-13)" \
    bash -c 'grep -q "pub fn push_flag" crates/reed-core/src/args.rs &&
        [ "$(grep -rn "fn flag(" crates --include=*.rs | wc -l)" -eq 0 ]'

# The API-surface gate: a test that imports only the facade.
check "the facade API-surface test exists (doc_v11)" \
    bash -c 'grep -q "use reed::{" crates/reed/tests/api_surface.rs'

# ---- doc_v12 (INFO-field compatibility) ----

# N1: the driver's strategy override respects a tail rule that reads the record.
check "the strategy override respects a tail record reader (doc_v12 D12-1)" \
    bash -c 'grep -q "tail_reads_record" crates/reed-filter/src/plan/mod.rs &&
        grep -q "tail_reads_record" crates/reed/src/filter/mod.rs'

# N2: the recompute consults has_gt (a GT-less record keeps its AC/AN).
check "the INFO recompute is gated on has_gt (doc_v12 D12-2)" \
    bash -c 'grep -q "if !counts.has_gt" crates/reed-filter/src/eval/edit_plan.rs'

# N3: the integer writer checks the BCF value range.
check "out-of-range integers become missing (doc_v12 D12-3)" \
    bash -c 'grep -q "INT32_MIN_VALUE..=INT32_MAX_VALUE" crates/reed-io/src/bcf/encode_native.rs'

# N4: the Flag-with-value and String-dot rules are htslib's.
check "Flag values and String dots keep their bytes (doc_v12 D12-4/5)" \
    bash -c '! grep -q "if v == b\".\" { &\[\] }" crates/reed-io/src/bcf/encode_native.rs &&
        grep -q "InfoType::Flag, None" crates/reed-io/src/bcf/encode_native.rs'

# N5: -q/-Q honour the cohort gate.
check "-q/-Q follow the cohort change (doc_v12 D12-6)" \
    bash -c 'grep -q "info_trusted" crates/reed-filter/src/expr/mod.rs &&
        grep -q "cohort_changed" crates/reed-filter/src/plan/mod.rs'

# N6: the expression layer receives the header's types.
check "the expression layer sees the tag types (doc_v12 D12-7)" \
    bash -c 'grep -q "fn check_inner" crates/reed-filter/src/expr/mod.rs &&
        grep -q "fn info_operand" crates/reed-filter/src/expr/mod.rs'

# N7: any requires a satisfying element.
check "quantifier any applies the comparison (doc_v12 D12-8)" \
    bash -c 'grep -q "any |= ok" crates/reed-filter/src/eval/head.rs'

# N8: the packed counters are checked before the write.
check "record counts are checked before packing (doc_v12 D12-9)" \
    bash -c 'grep -q "fn pack_allele_info" crates/reed-io/src/bcf/encode_native.rs &&
        grep -q "fn pack_fmt_sample" crates/reed-io/src/bcf/encode_native.rs'

# N9: ALT counting is one rule; -M 1 is representable.
check "ALT counting is one rule (doc_v12 D12-10)" \
    bash -c 'grep -q "pub fn count_alts" crates/reed-core/src/site.rs &&
        ! grep -q "pub fn count_alts" crates/reed-io/src/vcf/site.rs &&
        grep -q "max_alt_alleles: Option<u32>" crates/reed-filter/src/spec/mod.rs'

# N10: --fill-tags validates its list.
check "--fill-tags validates its tags (doc_v12 D12-11)" \
    bash -c 'grep -q "fn canonical_fill_tag" crates/reed-filter/src/spec/recompute.rs'

# N11: the default -x list is documented in the help.
check "the default -x list is in the help (doc_v12 D12-12)" \
    bash -c 'grep -q "InbreedingCoeff,DP" crates/reed-cli/src/cli/mod.rs'

# N12: AC/AN reading is one implementation (doc_v12 D12-13; the reader moved
# to reed-filter's semantics module in doc_v25 V25-04).
check "AC/AN INFO reading is one implementation (doc_v12 D12-13)" \
    bash -c '[ "$(grep -rn "fn info_af(info" crates --include=*.rs | wc -l)" -eq 1 ]'

# N13: one INFO number grammar.
check "INFO number parsing is one grammar (doc_v12 D12-14)" \
    bash -c 'grep -q "pub fn parse_info_number" crates/reed-core/src/vcf/info.rs &&
        ! grep -q "pub fn parse_info_number" crates/reed-io/src/vcf/info.rs 2>/dev/null'

# N14: the dead re-parse is gone.
check "edit_vcf_line does not re-parse its LineRef (doc_v12 D12-15)" \
    bash -c '! grep -q "LineRef::parse(line.line)" crates/reed-core/src/vcf/line_edit.rs'

# Guard 15: the deliberate divergences are registered in the CLI spec.
check "the deliberate htslib divergences are registered (doc_v12 2.5-B)" \
    bash -c 'grep -q "与 htslib 的有意分歧" docs/spec/cli.md'

# --- doc_v14 (the stats/popg split, grouped help, --hist, rename) ------------
# Guard 1/2: the six commands, each in exactly one help group (the unit test
# in cli/mod.rs is the full check; this pins the group table's existence).
check "the v14 commands and the GROUPS table exist (doc_v14 guard 1/2)" \
    bash -c 'grep -q "Popg(PopgCli)" crates/reed-cli/src/cli/mod.rs &&
        grep -q "Rename(RenameCli)" crates/reed-cli/src/cli/mod.rs &&
        grep -q "pub(crate) const GROUPS" crates/reed-cli/src/cli/mod.rs &&
        grep -q "groups_cover_every_command_exactly_once" crates/reed-cli/src/cli/mod.rs'

# Guard 3/11/D14-2: the moved flags on `stats` are parse-time usage errors
# naming the rewrite (never silent aliases).
check "the moved stats flags redirect to reed popg (doc_v14 guard 3/11, D14-2)" \
    bash -c 'grep -q "fn moved_flag" crates/reed-cli/src/translate/stats.rs &&
        grep -q "moved to \`reed popg\`" crates/reed-cli/src/translate/stats.rs &&
        grep -q "moved_flags_redirect_to_popg" crates/reed-cli/src/translate/stats.rs'

# Guard 4/D14-7: the renamed drivers are at the facade root.
check "run_popgen and run_stats are at the facade root (doc_v14 guard 4, §6)" \
    bash -c 'grep -q "run_popgen_opened" crates/reed/src/lib.rs &&
        grep -q "run_stats_opened" crates/reed/src/lib.rs &&
        grep -q "PopgenRequest" crates/reed/src/lib.rs'

# Guard 6/7: `--hist` has its contract and determinism gates.
check "--hist has its e2e and determinism gates (doc_v14 guard 6/7)" \
    bash -c 'grep -q "HistMetric" crates/reed/src/stats/writers/histogram.rs &&
        grep -q "builtin_metrics_write_hist_files" crates/reed/tests/e2e_hist.rs &&
        grep -q "hist_is_deterministic_across_threads" crates/reed/tests/e2e_hist.rs'

# Guard 8/D14-4: `rename` never decodes genotypes (structural: no scanner or
# GtCode reference in the module).
check "rename never decodes genotypes (doc_v14 guard 8, D14-4)" \
    bash -c '! grep -rn "GenotypeScanner\|GtCode" crates/reed/src/rename/ | grep -v "//" | grep -q .'

# Guard 9/D14-5: contig renames touch the header and the records together.
check "rename --rename-chrs has its both-sides gate (doc_v14 guard 9, D14-5)" \
    bash -c 'grep -q "contig_rename_touches_header_and_records_together" crates/reed/tests/e2e_rename.rs'

# Guard 10/D14-4: rename refuses coordinate/allele edits (no such flags).
check "rename takes no POS/REF/ALT edits (doc_v14 guard 10, D14-4)" \
    bash -c '! sed -n "/pub(crate) struct RenameCli/,/^}/p" crates/reed-cli/src/cli/mod.rs | grep -q "update-map\|update-alleles"'

# Guard 13: the grouped help renderer and its snapshot test exist.
check "the grouped help is rendered and snapshotted (doc_v14 guard 13)" \
    bash -c 'grep -q "render_grouped_commands" crates/reed-cli/src/cli/mod.rs &&
        grep -q "grouped_help_lists_the_five_groups" crates/reed-cli/src/cli/mod.rs'

# Guard 14/C3-d: `stats --pop` stratifies the QC reports (the request
# carries the populations, the stratified files exist, the gate compares
# against per-population plink2 runs, and --pop alone is refused).
check "stats --pop stratifies the QC reports (doc_v14 guard 14, 02 §2.2)" \
    bash -c 'grep -q "populations: Option<Populations>" crates/reed/src/stats/writers/reports.rs &&
        grep -q "afreq.pop" crates/reed/src/stats/writers/reports.rs &&
        grep -q "pop_stratifies_freq_missing_and_singletons" crates/reed/tests/e2e_hist.rs &&
        grep -q "pop_requires_a_stratified_report" crates/reed-cli/src/translate/stats.rs &&
        test -f gold/popgen/run_popqc.sh'

# --- doc_v13 (`reed convert`) ------------------------------------------------
# Guard 1: the subcommands exist and are listed (v13 had four; v14 adds
# Popg and Rename, v16/v17 add Pca and Distance — the guard pins the
# eight-name set).
check "Command has exactly eight variants including Convert (doc_v13 guard 1, doc_v14 guard 1, doc_v16/v17)" \
    bash -c 'grep -q "Convert(ConvertCli)" crates/reed-cli/src/cli/mod.rs &&
        [ "$(grep -c "^    [A-Z][a-z]*(.*Cli)" crates/reed-cli/src/cli/mod.rs)" -eq 8 ]'

# Guard 2/6: the SFS request construction is one shared function (D13-6) and
# --phylip is opt-in.
check "SFS request building is shared (doc_v13 D13-6)" \
    bash -c '[ "$(grep -rn "fn build_sfs_request" crates --include=*.rs | wc -l)" -eq 1 ] &&
        grep -q "build_sfs_request" crates/reed-cli/src/translate/popg.rs &&
        grep -q "build_sfs_request" crates/reed-cli/src/translate/convert.rs'

# Guard 3: the SFS fold has one implementation (D13-5).
check "push_sfs is the single SFS fold (doc_v13 D13-5)" \
    bash -c '[ "$(grep -rn "fn push_sfs" crates --include=*.rs | wc -l)" -eq 1 ]'

# Guard 4: the IUPAC tables live in reed-core with the reference sizes.
check "the IUPAC tables are in reed-core (doc_v13 guard 4)" \
    bash -c 'grep -q "pub mod iupac" crates/reed-core/src/lib.rs &&
        grep -q "AMBIG: &\[AmbigEntry\] = &\[" crates/reed-core/src/iupac.rs &&
        grep -q "GEN_BIN: &\[(&\[u8\], u8)\] = &\[" crates/reed-core/src/iupac.rs'

# Guard 5: convert does not grow a --mind (the stats-side rule: it needs
# multiple passes, so the flag would have to be a usage error anyway).
check "convert has no --mind (doc_v13 guard 5)" \
    bash -c '! sed -n "/pub(crate) struct ConvertCli/,/^}/p" crates/reed-cli/src/cli/mod.rs | grep -q "mind"'

# Guard 7: the resolve draw is deterministic and tested.
check "resolve-iupac determinism is tested (doc_v13 guard 7)" \
    bash -c 'grep -q "fn resolve_iupac_is_deterministic" crates/reed/tests/e2e_convert.rs &&
        grep -q "fn resolve_pick" crates/reed/src/convert/job/msa.rs'

# Guard 8: the facade exports the convert surface at the root.
check "run_convert is at the facade root (doc_v13 guard 8)" \
    bash -c 'grep -q "pub use crate::convert::{" crates/reed/src/lib.rs &&
        grep -q "run_convert_opened" crates/reed/src/lib.rs'

# Guard 9/10: the parity gate exists; the renderers use no temp files.
check "the convert parity gate exists (doc_v13 guard 9)" \
    bash -c '[ -f gold/popgen/run_convert_parity.sh ]'
check "the convert renderers use no temp files (doc_v13 D13-2)" \
    bash -c '! grep -qE "tempfile|NamedTempFile|mkstemp" crates/reed/src/convert/*.rs'
# Guard: the MSA renderer's per-sample passes read only that sample's slice
# (seek-based), never whole frames (doc_v13 D13-2's no-repeated-IO decision,
# refined by doc_v15 D15-7).
check "the MSA renderer seeks per sample instead of re-reading frames (doc_v15 D15-7)" \
    bash -c 'grep -q "fn next_frame_for_sample" crates/reed/src/convert/spill.rs \
        && ! grep -q "next_frame(" crates/reed/src/convert/writers.rs'

# Guard 11: the row-level GT view is one implementation (D13-3/D13-7).
check "the row-level GT parse is one implementation (doc_v13 D13-7)" \
    bash -c '[ "$(grep -rn "fn parse_gts" crates --include=*.rs | wc -l)" -eq 1 ]'

# Guard 12/13: the B13-8/B13-5 contracts have their tests.
check "--012 half-call contract is tested (doc_v13 B13-8)" \
    bash -c 'grep -q "fn count_matrix_matches_vcftools_and_flags_half_calls" \
        crates/reed/tests/e2e_convert.rs'
check "the hapmap declared-alleles contract is tested (doc_v13 B13-5)" \
    bash -c 'grep -q "fn hapmap_layout_and_alphabet" crates/reed/tests/e2e_convert.rs'

# Guard 14/15: the B13-9/B13-10 contracts have their tests.
check "the AMBIG-miss/index-overflow skip is tested (doc_v13 B13-9)" \
    bash -c 'grep -q "fn ambig_miss_and_index_overflow_are_skipped_and_counted" \
        crates/reed/tests/e2e_convert.rs'
check "the hapmap alphabet convergence is tested (doc_v13 B13-10)" \
    bash -c 'grep -q "TASSEL alphabet" crates/reed/tests/e2e_convert.rs'

# Guard 16: --vcf exists, is exclusive with VCF-input targets, and the target
# is exported at the facade root (D13-8).
check "the --vcf target is gated and exported (doc_v13 guard 16)" \
    bash -c 'grep -q "cannot mix --vcf" crates/reed/src/convert/job/mod.rs &&
        grep -q "ConvertTarget::Vcf" crates/reed/src/convert/mod.rs &&
        grep -q "to_vcf: bool" crates/reed-cli/src/cli/mod.rs &&
        grep -q "fn run_vcf_cli" crates/reed-cli/src/translate/convert.rs'

# Guard 17: the IUPAC inverse is tested and the round trip is asserted.
check "the IUPAC inverse and hapmap round trip are tested (doc_v13 guard 17)" \
    bash -c 'grep -q "fn expand_inverts_iupac" crates/reed-core/src/iupac.rs &&
        grep -q "fn hapmap_vcf_round_trip_is_faithful_and_deterministic" \
        crates/reed/tests/e2e_convert.rs'

# Guard 18: the hapmap→VCF header declares no ##contig (TASSEL writes none)
# and the provenance lines are the only ##reed_* additions (§3.12).
check "the hapmap VCF header shape is locked (doc_v13 guard 18)" \
    bash -c '! grep -qE "\"##contig" crates/reed/src/convert/hapmap.rs &&
        grep -q "##reed_version=" crates/reed/src/convert/hapmap.rs'

exit "$fail"
