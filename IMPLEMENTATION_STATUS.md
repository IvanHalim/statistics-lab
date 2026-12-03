# Implementation status

Version 1.0.0 is complete within the scope documented in README and METHODS.

| Component | State |
|---|---|
| 35 core statistical functions | Implemented and tested |
| 15 lessons and generated notebooks/scripts | Complete and source-consistent |
| 55 notebook code cells | Executed in fresh per-notebook R processes with saved outputs |
| 15 plain R lesson scripts | Executed in fresh R sessions |
| Reference experiments and data | Regenerated from the independent working copy |
| R package installation, documentation and examples | Passed R CMD check --no-manual |
| 78 mathematical, reference and input-contract tests | Passed |
| Method limitations and exercise answers | Documented |
| GitHub workflow | Included; not run remotely |

The successful notebook validation engine is the R batch runner. Interactive IRkernel
transport could not start in the restricted build environment, so frontend operation
is not claimed as tested. No statistical computation was skipped because of that
restriction. See VALIDATION_REPORT.md for evidence and boundaries.

There are no pending implementation tasks for this release. Future topics mentioned
as out of scope in METHODS are possible extensions, not unfinished v1 functions.
