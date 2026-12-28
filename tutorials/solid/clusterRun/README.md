# clusterRun: a run on a cluster, stopped and continued

How to run on a cluster: a job script for SLURM, several processors, a clean stop before the
time limit, and further jobs that go on from there. The case itself is a small tank that
takes a minute, so you can try every step before you start a long run.

## What this case teaches

- `celfoam slurm ... -- ./job.sh` writes the job script. It loads the modules and celFoam
  itself; nothing needs the internet.
- `./Allrun` always goes on from the last write. A job that was stopped, or killed at its
  time limit, loses only the time since then (`writeInterval`).
- `job.sh` stops the run two minutes before the job ends. Submit it several times with
  `--dependency=singleton`: the jobs wait for each other, and those left over at the end
  find nothing to do.
- Give each processor 5,000 cells or more. With fewer, the processors spend their time
  talking to each other. This small case is too small to gain from more than one.

More: [time step, output, restart and parallel runs](../../LESSONS.md#time-step-output-restart-and-parallel-runs).

## Setup

A plane tank, 0.40 m wide, holds sand to 0.50 m. A slot of 60 mm opens in its floor at 0.2
s. The run is cut into 18 short jobs on two processors and compared with one run without a
stop on one processor.

| | |
| --- | --- |
| Tank | 0.40 x 0.62 m, one cell deep; slot of 60 mm in the middle of the floor, open from 0.2 s |
| Material | Mohr-Coulomb: rho 1800 kg/m^3, E 0.1 MPa (soft, for a short run), nu 0.3, phi 35 deg, c 0 |
| Walls | friction 20 deg |
| Mesh | 40 x 62 cells of 10 mm |
| Processors | strips along x; the number is the second argument of `./Allrun`, or the ranks of the job |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- `system/decomposeParDict` cuts the mesh into one part per processor; each writes to its
  own folder `processorN`. The case's `Allrun` joins them again at the end.
- `./case/Allstop` stops the run and keeps the last write; the steps since then are computed
  again. The file `case/run.status` says where the run stands.
- A restart reads every field of the last complete write, also the stored state of the walls
  and the outlet's mass.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/clusterRun

# on this computer
./Allrun                        # 1 s simulated, 4 processors, about a minute
./Allrun 1.0 1 whole            # the same on one processor, in the folder whole
python3 plot.py                 # restart.png
./Allclean

# on a cluster with SLURM
celfoam slurm -n 4 -t 00:30:00 -J tank -- ./job.sh     # writes job.slurm; -p and -A for your partition and account
sbatch --dependency=singleton job.slurm                # one job of half an hour
sbatch --dependency=singleton job.slurm                # and one more, starts when the first is done

# try the stop without SLURM: each call runs for 0.1 minutes at most
./job.sh 0.1
```

## Expected results

![Discharged mass of the run in 18 jobs and of the run without a stop](restart.png)

Discharged mass of the run cut into 18 jobs, on two processors, against one run without a
stop on one processor.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Discharged at 1.0 s | 72.74 kg per metre of depth | 72.67 without a stop on one processor: 0.10 % more |
| Largest difference on the way | 0.08 kg per metre of 73 |  |

Run of 2026-12-26 with 2.3.0.

- A restart on the same number of processors gives the same digits. On another number the
  sums are rounded in another order, and granular flow makes tiny differences grow: compare
  averages such as the discharged mass and not single cells.
- If the job ends with `job.sh: stopped`, it worked: submit it again. `case/run.status` and
  the end of `case/log.celFoam` tell more.
- The case check ends with `verdict: FAIL`, and it is right: 10 mm cells are ten grains wide
  and only six span the outlet. That is fine for this short lesson about restarts. For a
  discharge rate you trust, follow the check and refine the outlet.

## Make it your own case

- Copy `job.sh` next to the folder of your case. In it, set `case=` to the name of that folder and
  change the line `./Allrun &` to `"./$case/Allrun" &`. Any `Allrun` made by the setup tool goes on
  from the last write, and a stop also holds while it still meshes or fills the case.
- Set `writeInterval` so that a write comes every 10 to 30 minutes of computing time:
  `celfoam check case` estimates the time of the run.
- More nodes: `celfoam slurm -N 2 -n 64 ...`. The section on clusters in `INSTALL.md` has
  the choices for MPI and containers.
- Without the internet: install the offline package as `docs/CLUSTER_AGENT_INSTALL.md` says;
  every tutorial works there.
