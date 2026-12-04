# 0121: The corpus check runs in shards

**Status:** ready
**Owner:** @NoeFontana
**Implementation:** #249: `gen shard`, `corpus.tasks`, `corpus.run_tasks`, `corpus.fill_shard`, `just corpus-shard`, the `corpus-shard` and `corpus-check` CI jobs.

## Context

[`0108`](./0108-the-corpus-check-proves-each-thing-once.md) made a pull request skip `corpus-check`
when nothing it proves has changed, and otherwise replay unchanged tasks from `main`'s memo.
`main`'s run stays a run of every task. Its *Further work* says to shard that run across jobs "if
its time comes to matter". It now matters.

- **`main`.** `corpus-check` is the critical path of every push: 782 s on run 43788072514 and
  2558 s on run 44673643937, three weeks and three spline and `eig_sym` ids later. That is one
  4-vCPU runner, against the job's 60-minute timeout. The nightly job does the same run, also under
  60 minutes.
- **A pull request that edits `gen/`.** On #247 (run 46341276549) the job took 878 s, and 868 s of
  that was generation: `memo: 5197 tasks replayed, 123 replayed and run again, 338 run`. The 338
  are every spline task. `0120` edited `gen/spline.py`, which every spline id runs, so the memo's
  per-file dependencies re-run every stratum of the 19 spline ids, not only the 3 new ones. Every
  other job of that run ended within 6 minutes; the critical path of a pull request that does not
  touch `gen/` is `test` (265–443 s).
- **The work is throughput.** `se3_spline_acc` costs 136 s serially over 20 strata of 6 records,
  about 1.1 s a record. In a cProfile of one stratum, `mp.diff` over the reference curve, whose
  points are 4×4 mpmath `expm` calls, is most of the evaluation, and the knot-continuity check
  (`check_spline._knot`) evaluates the record twice more. The longest single task is seconds; a
  run is thousands of them.
- **Local loops are not the problem.** `just dev helicoid` 30 s, `just test-fast` 37 s cold and 16 s
  warm, on a 16-core host. `just corpus-regen fresh` there is 540 s wall and 8030 CPU-s: the same
  work as `main`'s 2558 s on four vCPUs. With a warm memo, `just corpus-check` takes `0108`'s
  minute.

## Decision

1. **A run's tasks are one list, and a shard is a hash of each task's name.** `corpus.tasks`
   enumerates them in catalogue order, `corpus.run_tasks` runs any list on the pool, largest
   first, and `build_all` is those two plus assembly. `corpus.shard_of(task, n)` is the sha256 of
   the task's memo name, modulo `n`. Every job of a run computes the same partition with no plan
   passed between jobs, and a shard's cost is a uniform sample of the run's.
2. **`gen shard --index i --count n --export DIR`** (`just corpus-shard i n DIR [mode]`) runs
   shard `i` through the memo, in replay mode with the audit or in `fresh` mode. It then copies
   each of its tasks' entries to `DIR`. `memo.entry` names an entry's path.
3. **CI: `corpus-shard` × 6, then `corpus-check`, the join.**
   - Each shard does what `0108`'s job did on its share: verify, look up the proof key on a pull
     request, restore `main`'s memo on a pull request, run `memo` there or `fresh` on `main`, and
     upload its entries.
   - The join keeps the name `corpus-check`. It fails unless every shard succeeded, downloads every
     shard's entries into an empty memo, and runs `just corpus-regen memo 0`: it replays them with
     no audit (the shards audited) and compares the corpus byte for byte. A task with no entry,
     because it is not memoisable, runs in the join.
   - `main`'s join writes the proof marker and saves the memo, as before. Every entry it replayed
     was run fresh by a shard of the same run on the same commit, and a replay returns the stored
     value, so its bytes are those of a fresh run.
   - The count is the matrix's length, read as `strategy.job-total`.
4. **The nightly job stays one runner, unsharded and with no cache**, with a 120-minute timeout. It
   is the ground truth for the memo and for the shards, and it is the run `just corpus-check
   fresh` makes locally.
5. **The nightly job runs only for a corpus key it has not proven.** After a run it saves its own
   marker, `corpus-nightly-<key>`, beside `corpus-verified-<key>`. Where the marker exists, the
   job stops after `corpus-key`. `workflow_dispatch` takes `force` to run anyway.

## Rationale

- **Sharding is the lever that scales.** The run is thousands of seconds-long tasks, so its wall
  time on one runner is its CPU time over four. Sharding divides it by the shard count, and it
  grows with the corpus without another decision. It changes no reference, check or byte.
- **A hash, not a plan.** Longest-first assignment over measured costs balances a little better,
  but every job would have to read the same costs. That needs either a plan job on the critical
  path or the same memo restored by every shard, and a restore can race a newer save. A hash
  gives each shard about 940 tasks, and no task is near a shard's total. The test bounds the task
  counts, not their cost; the costs are uneven (a spline task is seconds, a scalar one
  milliseconds), so the balance in time is what the first runs measure.
- **Six shards.** Predicted, not yet measured: `main`'s 2558 s becomes about 430 s a shard, plus
  setup and a join that replays every entry (2 s locally). That is near `test`'s time, which bounds
  the run anyway. More shards add jobs to a run that already has about seventeen, against an
  account limit on concurrent jobs this record does not know, for little on the critical path.
- **Not taken: finer memo dependencies.** Keying a task on the code objects it ran instead of the
  files would have re-run the 3 new spline ids, not 19. But a module-level name is bound by its
  file, and a new `def` can shadow an import that a running function looks up, and no
  per-function rule sees that. Such a miss would surface only as an audit failure or a `main`
  mismatch. `0108` accepted that backstop for files, not for every edit inside one; this record
  does not widen it.
- **Not taken: cheaper references or checks.** The cross-checks are what the corpus's trust rests
  on (`0108`, *Not taken*). A faster reference is a numerics change: it owes its own record, and
  it must leave every byte unchanged.
- **The key, not the commits, says what changed.** A fresh run's bytes are a function of
  `corpus-key`'s inputs: the generator's files (with `uv.lock`, so mpmath), the exact interpreter
  build, the machine and the manifest. A commit that touches none of them proves nothing new; a
  runner update that moves the interpreter changes no commit, and it is the drift the nightly run
  exists to catch. Its own marker keeps it independent of `main`'s sharded proof. An evicted
  marker (unread for 7 days, or the 10 GB cap) means one more run, never a skip.
- **Not taken: larger runners.** They cost money, which is the owner's call. With shards, the
  standard runners are enough.

## Consequences

- A run has six more jobs. Each uploads its entries as an artifact for one day: about 33 MB in
  all, gzip, so a run's artifacts are about the memo's size.
- `corpus-check` keeps its name and stays not required. It now starts when the last shard ends.
- A night with no new corpus key costs a minute of setup, not a 45-minute run.
- An edit to `gen/corpus.py` or `gen/memo.py` re-runs every task once (`0108`); this record's PR
  is one, and its CI is the first sharded run of every task.

## Implementation plan

1. This record, the generator changes, the recipes and the jobs, in one PR. Verified by
   `tests/test_memo.py`'s `ShardTest` (every task in exactly one shard, balanced; a replay of
   every shard's entries is the run's bytes, all hits; an index out of range is refused),
   `just corpus-check`, and the PR's CI: every task runs in the shards, and the join replays them
   all and runs none.

## Open questions

None.

## Further work

- Function-level memo dependencies, with a rule for module-level bindings that a shadowing `def`
  cannot defeat.
- The spline references' cost: one curve point per stencil node and component is already
  memoised. What is left is the 4×4 `expm` and the knot check's two evaluations.
- Python 3.13 or later for the generator: the interpreter is part of the corpus identity, so it
  is a pin change with its own measurement.
