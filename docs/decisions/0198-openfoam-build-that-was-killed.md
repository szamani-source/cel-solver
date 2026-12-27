# 0198: install.sh goes on with an OpenFOAM build that was killed

Date: 2026-12-27. Status: accepted. Work package L.8 (follow-up of 0149).

## Context

On a cluster `install.sh --build-openfoam` compiles OpenFOAM for one to two hours. The installer says that running it
again resumes, and a job time limit or a restart of the machine makes that a normal case. On the test copy of a cluster
(Rocky 9) two things turned out wrong after such a stop:

- An object file of length zero was left behind. `make` looks at dates only, takes it for finished, and the library that
  needs it is never linked.
- OpenFOAM compiles all objects first and links after that. A build killed while it links already has `libOpenFOAM.so` and
  `blockMesh`, and these two were all the installer looked for: it would have gone on with an incomplete OpenFOAM.

## Decision

The build log is called `log.Allwmake.part` until the build ends. As long as a file of that name is there, the OpenFOAM
does not count as built. Before the build goes on, empty objects and every file written in the last five minutes before the
stop are deleted (the date of the log tells when that was).

## Consequences

- Resuming costs at most five minutes of compiling again.
- An OpenFOAM that was built completely is recognised as before.
- `tests/test_openfoam_resume.sh` checks both functions on a made-up tree, in one second.
