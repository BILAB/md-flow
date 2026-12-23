# HPC submission

English | [日本語](hpc.ja.md)

Bundled site profiles (`local`, `pbs`, `torque`, `slurm`, `uge`) live under
`src/mdflow/sites/` and contain only generic placeholders. Cluster-specific
values (queue name, AMBER path, conda env, node selector) MUST be filled in a
profile you keep outside this package, then referenced from `system.yaml`:

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --jobname myrun --dry-run
mdflow submit -c system.yaml --jobname myrun
```

`submit` writes one script per replica (`submit_<jobname>_rNN.sh`, each running
`mdflow run ... --replica N`) and submits them; the first replica job to start
builds `a_top/` while the others wait for it. It supports
`--site {local,pbs,torque,slurm,uge,<path>}`, `--jobname`, `--from <stage>`, `--to <stage>`, `--replica N`, and
`--dry-run`. Use `--dry-run` to inspect the scripts before submitting.
`--site` replaces `hpc.site_file` and prints a warning. Omit `--site` to use
the profile in `system.yaml`.

MPI uses the final `ncpus` value after the profile and `hpc` settings are
merged. To use fewer ranks, set `mpi_np_minimize` to a value from 1 through
`ncpus`.

For UGE, `queue` sets `-q`. Set `uge_gpu_resource` to your site's GPU resource
name when `ngpus` is above 0. Set `uge_parallel_env` to your site's parallel
environment name when `ncpus` is above 1. mdflow writes the GPU count and CPU
slots from those settings. Remove corresponding raw requests from
`uge_resources` and `extra_pbs_directives` when migrating a profile.

A job that hits its walltime can resume with the same script. If `prepare`
was killed, mdflow reclaims `a_top/.prepare.lock` when it can confirm that
the process on the current host has stopped. For a lock held on another host,
the waiting message names the owner and lock path. Confirm that the process
and its job have stopped, run the removal command in the message, and resubmit.

After submission, use the queue to check the job.

```bash
while qstat -u $USER | grep -q '<jobid>'; do sleep 60; done
```
