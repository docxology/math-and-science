# Clifford+T comparator replays

These transcripts record independent replays of the frozen workspaces at [`0cd09ee741e400dbb8fa2f08b53485259d3eca32`](https://github.com/NousResearch/math-and-science/tree/0cd09ee741e400dbb8fa2f08b53485259d3eca32/primal_dual_clifford_t/lean) on December 12, 2026 UTC. They document the listed declarations at that revision.

Each run used `lake comparator --paranoid` in the indicated workspace, with Linux arm64 Lean 4.35.0 from the official release, Lake 5.0.0-src+eb6cafb, bubblewrap 0.12.0, and the checked-in dependency manifest. Each workspace explicitly enables nanoda, so its acceptance appears twice in a successful paranoid transcript.

The build used mathlib’s pinned binary cache. The later workspaces also received the build cache for the locally compiled `Statements.lean` module shared by these projects. Lake checked its trace and rebuilt it when needed. That module consists of the single line `import Mathlib`. Lake built and exported each workspace’s frozen Challenge and Main modules in its standard sandbox.

The [machine-readable run record](replays.json) contains the input and transcript digests, binary digests, dependency commits, exit codes and accepted checkers. The first two lines of each transcript identify the source revision, workspace and command. The remaining lines are the merged stdout and stderr from Lake.

| Workspace | Named targets | Exit code | Distinct checkers accepted | Transcript |
| --- | ---: | ---: | ---: | --- |
| `pdc-dual-beyond-iso` | 2 | 0 | 6 | [Log](pdc-dual-beyond-iso/comparator-paranoid.log) |
| `pdc-dual-parametric-gf2k` | 7 | 0 | 6 | [Log](pdc-dual-parametric-gf2k/comparator-paranoid.log) |
| `pdc-dual-starter6` | 6 | 0 | 6 | [Log](pdc-dual-starter6/comparator-paranoid.log) |
| `pdc-dual-world-records` | 2 | 0 | 6 | [Log](pdc-dual-world-records/comparator-paranoid.log) |
| `pdc-primal-gf-extensions` | 2 | 0 | 6 | [Log](pdc-primal-gf-extensions/comparator-paranoid.log) |
| `pdc-primal-records` | 8 | 0 | 6 | [Log](pdc-primal-records/comparator-paranoid.log) |

The [endpoint evidence table](endpoint-evidence.md) identifies the proof or witness behind each of the 26 numerical endpoints.
