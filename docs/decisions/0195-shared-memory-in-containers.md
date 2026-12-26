# 0195: The container route gives MPI 2 GB of shared memory, and a bus error names its cause

Date: 2026-12-26. Status: accepted. Work packages L.8 and L.13 (follow-up).

## Context

`celfoam test --all` in a fresh Rocky 9 container (Open MPI 4.1.1) failed 11 of 33 checks: from one point on every run on
several processors ended with "Bus error" (signal 7), which says nothing about the reason. The ranks of one node pass their
messages through files in `/dev/shm`. Docker gives a container 64 MB of it, whatever the machine has. When it is full the
next rank that touches its file is killed.

The same job with `--shm-size=4g` passes all 33 checks. Sampled once a second, the checks used at most 34 MB together, so
the peak at the start of a run on 4 processors is shorter than a second, or files of ended runs added up; which of the two
was not looked into.

A cluster node gives `/dev/shm` half of its memory, so installations without a container are not affected. The `celfoam`
command written by `install.sh --container` started its container with docker's 64 MB, and was.

## Decision

- That command starts the container with `--shm-size=2g`; so does the command by hand in `INSTALL.md`. The value is an upper
  limit, not a reservation.
- `celfoam test --all` looks for a bus error in the logs of the checks that failed, and names the cause, the size of
  `/dev/shm` and the cure.
- `install.sh --container --no-link` puts the command in `<prefix>/bin`, as the other routes do. The test needs it to leave
  the machine alone.
- Both troubleshooting tables have the message.

## Consequences

`tests/test_install.sh` checks the command with a stand-in for docker, `tests/test_capability_check.sh` the message. The
Rocky 9 job of `install.yml` starts its container with 4 GB, as a cluster node would have it.
