# Author: Sia Zamani, first version 2026-12-02, celFoam 2.4.0 of 2026-12-31
"""WP UI.4 done-when checks: the run scripts celSetup writes (decision 0147).

On the hotTank example (temperature on, so its restart state is checked
too), about 6000 stable steps with a write every 1000:
1. ./Allrun --background, then the solver is killed (kill -9, as a crash or
   a lost machine): the watcher restarts it from the last write and the run
   finishes at its end time; run.status says so; the energy balance stays at
   round-off across the restart; mirrorTo holds a copy with the last write.
2. ./Allstop stops a background run; run.status says stopped; ./Allrun
   continues from the last write to the end.
3. A last write cut short (a corrupt field): celFoam fails on it twice, the
   watcher sets it aside (time.incomplete) and continues from the one before.
   A last write without its end marker (killed between two files, decision
   0162) is set aside at once, and never restarted from.
4. On 2 processors: decomposed, run, reconstructed (reconstructPar) at the end.
5. More processes than cores (a laptop with 2 cores and 4 threads) are allowed by Allrun, as Open
   MPI refuses them; not inside a cluster job. Seen by a stand-in for mpirun.
6. A stop asked for while Allrun still prepares the case (the fill of a large mesh takes minutes)
   is kept: the run stops before its first step, in the foreground and in the background (decision
   0201). A solver that dies without a word after an earlier run has ended is not "finished".

    python3 tests/celsetup/run_checks.py WORKDIR
"""
import os
import re
import shutil
import signal
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, HERE)
from celsetup import case, miniyaml  # noqa: E402
from runcheck import values  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
N, EVERY = 6000, 1000
os.environ.setdefault("OMPI_ALLOW_RUN_AS_ROOT", "1")
os.environ.setdefault("OMPI_ALLOW_RUN_AS_ROOT_CONFIRM", "1")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def status(c):
    try:
        return open(f"{c}/run.status").read().strip()
    except OSError:
        return ""


def wait(cond, timeout=300):
    t0 = time.time()
    while time.time() - t0 < timeout:
        if cond():
            return True
        time.sleep(0.2)
    return False


def times(c, d="."):
    p = os.path.join(c, d)
    return sorted(float(x) for x in os.listdir(p) if re.fullmatch(r"[0-9.eE+-]+", x))


def last(c, d="."):
    t = times(c, d)
    return t[-1] if t else 0.0


def make(name, nprocs=1, mirror=None):
    raw = miniyaml.load(os.path.join(EX, "hotTank.yaml"))
    raw["run"].update(nProcs=nprocs, writeInterval=1.0, endTime=1.0)
    if mirror:
        raw["run"].update(mirrorTo=mirror, mirrorEvery=1)
    c = os.path.join(WORK, name)
    case.write_case(case.resolve(raw), c)
    case.run_mesh_and_fill(c)
    subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celCheck"), c, "--json",
                    c + ".json"], capture_output=True)
    import json
    dt = json.load(open(c + ".json"))["dt"]
    set_times(c, N * dt, EVERY * dt)
    return c, dt


def set_times(c, end, every):
    for k, v in (("endTime", end), ("writeInterval", every)):
        subprocess.run(["foamDictionary", "-entry", k, "-set", repr(v), "system/controlDict"],
                       cwd=c, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def sh(c, *args):
    return subprocess.run(list(args), cwd=c, env=dict(os.environ, PWD=c),
                          capture_output=True, text=True)


def complete(c):
    """The last write has its end marker (uniform/celFoamWrite)."""
    d = [x for x in os.listdir(c) if re.fullmatch(r"[0-9.eE+-]+", x)]
    d = max(d, key=float, default="0")
    return float(d) > 0 and os.path.isfile(f"{c}/{d}/uniform/celFoamWrite")


def main():
    # 1. crash and restart, with a mirror
    mir = os.path.join(WORK, "mirror")
    c, dt = make("crash", mirror=mir)
    end = N * dt
    sh(c, "./Allrun", "--background")
    ok = wait(lambda: complete(c) and os.path.exists(f"{c}/run.solverpid"))
    pid = int(open(f"{c}/run.solverpid").read()) if ok else None
    t_kill = last(c)
    if pid:
        os.kill(pid, signal.SIGKILL)
    done = wait(lambda: status(c).startswith("finished"))
    log = open(f"{c}/log.celFoam").read()
    alog = open(f"{c}/log.Allrun").read() if os.path.exists(f"{c}/log.Allrun") else ""
    bal, en = values(log, "Energy balance"), values(log, "Thermal energy at start")
    check(ok and done and "restart 1 of 5" in alog and abs(last(c) / end - 1) < 1e-4,
          f"killed at {t_kill:.4g} s: restarted from the last write, finished at {last(c):.4g} s "
          f"(end {end:.4g} s): {status(c)!r}")
    check("Temperature: restart state read from" in log and bal and abs(bal[-1]) < 1e-9 * en[0],
          f"temperature restart: energy balance {bal[-1:]} J of {en[:1]} J")
    check(os.path.isdir(mir) and abs(last(mir) - last(c)) < 1e-12 and os.path.exists(f"{mir}/log.celFoam"),
          f"mirror holds the case to {last(mir) if os.path.isdir(mir) else None} s")

    # 2. Allstop, then Allrun continues
    set_times(c, 2 * N * dt, EVERY * dt)
    sh(c, "./Allrun", "--background")
    ok = wait(lambda: last(c) > end * 1.05 and os.path.exists(f"{c}/run.solverpid"))
    r = sh(c, "./Allstop")
    stopped = wait(lambda: status(c).startswith("stopped"))
    t_stop = last(c)
    check(ok and stopped and t_stop < 2 * N * dt * 0.999, f"Allstop: {status(c)!r} ({r.stdout.strip()})")
    r = sh(c, "./Allrun")
    check(r.returncode == 0 and status(c).startswith("finished") and abs(last(c) / (2 * N * dt) - 1) < 1e-4,
          f"./Allrun continues from {t_stop:.4g} s to {last(c):.4g} s")

    # 3. a cut-short last write is set aside
    ts = times(c)
    bad = ts[-1]
    name = [x for x in os.listdir(c) if re.fullmatch(r"[0-9.eE+-]+", x) and float(x) == bad][0]
    with open(f"{c}/{name}/U", "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n"
                "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> 99999 (\n")
    set_times(c, 2 * N * dt + 2 * EVERY * dt, EVERY * dt)
    r = sh(c, "./Allrun")
    alog = open(f"{c}/log.Allrun").read()
    check(r.returncode == 0 and status(c).startswith("finished") and f"{name} set aside" in r.stdout + alog
          and os.path.isdir(f"{c}/{name}.incomplete") and abs(last(c) / (2 * N * dt + 2 * EVERY * dt) - 1) < 1e-4,
          f"corrupt write {name}: set aside, run continued to {last(c):.4g} s: {status(c)!r}")

    # a kill between two files of a write: fields there, restart state and marker not
    bad = last(c)
    name = [x for x in os.listdir(c) if re.fullmatch(r"[0-9.eE+-]+", x) and float(x) == bad][0]
    for x in ("celFoamWrite", "heatTransfer"):
        os.remove(f"{c}/{name}/uniform/{x}")
    end3 = 2 * N * dt + 4 * EVERY * dt
    set_times(c, end3, EVERY * dt)
    n0 = open(f"{c}/log.celFoam").read().count("Temperature: restart state read from")
    r = sh(c, "./Allrun")
    alog = open(f"{c}/log.Allrun").read()
    log = open(f"{c}/log.celFoam").read()
    check(r.returncode == 0 and status(c).startswith("finished") and f"{name} set aside" in r.stdout + alog
          and log.count("Temperature: restart state read from") == n0 + 1
          and f"restart state read from {name}/" not in log and abs(last(c) / end3 - 1) < 1e-4,
          f"write {name} without its end marker: set aside, run continued to {last(c):.4g} s: {status(c)!r}")

    # 4. two processors
    c, dt = make("par", nprocs=2)
    r = sh(c, "./Allrun")
    check(r.returncode == 0 and status(c).startswith("finished")
          and abs(last(c, "processor0") / (N * dt) - 1) < 1e-4
          and abs(last(c) / (N * dt) - 1) < 1e-4,
          f"2 processors: finished, reconstructed to {last(c):.4g} s: {status(c)!r}")
    # one processor killed during the last write
    name = [x for x in os.listdir(f"{c}/processor0") if re.fullmatch(r"[0-9.eE+-]+", x)
            and float(x) == last(c, "processor0")][0]
    os.remove(f"{c}/processor1/{name}/uniform/celFoamWrite")
    set_times(c, (N + EVERY) * dt, EVERY * dt)
    r = sh(c, "./Allrun")
    check(r.returncode == 0 and status(c).startswith("finished")
          and all(os.path.isdir(f"{c}/{p}/{name}.incomplete") for p in ("processor0", "processor1"))
          and abs(last(c, "processor0") / ((N + EVERY) * dt) - 1) < 1e-4,
          f"2 processors: write {name} cut short on one, set aside on both, run continued to "
          f"{last(c, 'processor0'):.4g} s: {status(c)!r}")

    # 5. what mpirun is told about more processes than cores, and about tying them to cores (decision 0239)
    fake = os.path.join(WORK, "bin")
    os.makedirs(fake, exist_ok=True)
    with open(f"{fake}/mpirun", "w") as f:
        f.write('#!/bin/sh\necho "seen <$OMPI_MCA_rmaps_base_oversubscribe>'
                '<$PRTE_MCA_rmaps_default_mapping_policy>'
                '<$OMPI_MCA_hwloc_base_binding_policy><$PRTE_MCA_hwloc_default_binding_policy>"\necho End\n')
    os.chmod(f"{fake}/mpirun", 0o755)
    seen = []
    for job in ("", "7"):
        env = {k: v for k, v in os.environ.items()
               if not k.startswith(("OMPI_MCA", "PRTE_MCA")) and k not in ("PBS_JOBID", "LSB_JOBID")}
        env.update(PWD=c, SLURM_JOB_ID=job, PATH=f"{fake}:{env['PATH']}")
        subprocess.run(["./Allrun"], cwd=c, env=env, capture_output=True)
        seen.append(re.findall(r"seen (.*)", open(f"{c}/log.celFoam").read())[-1])
    check(seen == ["<1><:oversubscribe><none><none>", "<><><><>"],
          f"more processes than cores, none tied to a core: on a workstation, not in a job {seen}")

    # 6. a stop during the preparation; the "End" of an earlier run
    c, dt = make("early")
    fill = os.path.join(WORK, "celSetupThatStops")
    with open(fill, "w") as f:       # the fill, during which somebody calls Allstop
        f.write("import subprocess, sys\nsubprocess.run(['./Allstop'])\n"
                f"sys.exit(subprocess.call([sys.executable, '{ROOT}/tools/celSetup'] + sys.argv[1:]))\n")
    os.chmod(fill, 0o755)
    env = dict(os.environ, PWD=c, CELSETUP=fill)
    for how in ([], ["--background"]):
        os.remove(f"{c}/0/alpha")
        if os.path.exists(f"{c}/run.status"):
            os.remove(f"{c}/run.status")
        subprocess.run(["./Allrun"] + how, cwd=c, env=env, capture_output=True)
        wait(lambda: status(c).startswith(("stopped", "finished")))
        check(status(c).startswith("stopped") and last(c) == 0 and os.path.exists(f"{c}/0/alpha"),
              f"Allstop while the case is filled{' ' + how[0] if how else ''}: {status(c)!r}")
    r = sh(c, "./Allrun")
    check(r.returncode == 0 and status(c).startswith("finished") and abs(last(c) / (N * dt) - 1) < 1e-4,
          f"./Allrun then runs to {last(c):.4g} s: {status(c)!r}")
    with open(f"{fake}/celFoam", "w") as f:
        f.write("#!/bin/sh\nexit 1\n")
    os.chmod(f"{fake}/celFoam", 0o755)
    subprocess.run(["sed", "-i", "s/^ATTEMPTS=[0-9]*/ATTEMPTS=0/", "Allrun"], cwd=c)
    r = subprocess.run(["./Allrun"], cwd=c, env=dict(os.environ, PWD=c, PATH=f"{fake}:{os.environ['PATH']}"),
                       capture_output=True)
    check(r.returncode != 0 and status(c).startswith("failed"),
          f"a solver that dies at once, after an earlier run has ended: {status(c)!r}")
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    WORK = os.path.abspath(sys.argv[1])
    os.makedirs(WORK, exist_ok=True)
    sys.exit(main())
