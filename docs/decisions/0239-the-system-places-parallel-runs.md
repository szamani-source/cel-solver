# 0239: The operating system places the processes of a parallel run on a workstation

Date: 2027-01-02. Status: accepted.

## Context

The tutorial `largeSilo` runs two cases side by side on two processors each. On a machine with four free cores they
went 22 times slower than they should: 30 steps in 8 s instead of 650.

## Finding

Open MPI ties every process of a run with one or two processes to one core, and it starts at the first core in every run. It does not know of
other runs. So both runs had cores 0 and 1, and cores 2 and 3 were idle. Processes that wait for each other on one core wait actively, so they lose
much more than half of their speed.

## Decision

- The `Allrun` that the setup tool writes sets `OMPI_MCA_hwloc_base_binding_policy=none` (Open MPI 4) and
  `PRTE_MCA_hwloc_default_binding_policy=none` (Open MPI 5), so the system places the processes. Not inside a cluster
  job (SLURM, PBS, LSF): there the batch system gives every job its own cores, and a fixed place is right.
- The same in the tutorials that call `mpirun` themselves, and in `tests/run_tests.sh`, where several tests start parallel runs at a time.
  `celfoam test --all` has done it before.

## Consequences

- Two or more cases at a time on one workstation keep their speed. One run alone is as fast as before.
- No result changes: only the place of the processes does.
- A case written by an older version: put the two `export` lines at the head of its `Allrun`, or start it with them set.
