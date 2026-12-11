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
mdflow submit -c system.yaml --site pbs --jobname myrun --dry-run  # writes the script only
mdflow submit -c system.yaml --site pbs --jobname myrun            # writes + qsubs
```

`submit` writes one script per replica (`submit_<jobname>_rNN.sh`, each running
`mdflow run ... --replica N`) and submits them; the first replica job to start
builds `a_top/` while the others wait for it. It supports
`--site {local,pbs,torque,slurm,uge,<path>}`, `--jobname`, `--from <stage>`, `--to <stage>`, `--replica N`, and
`--dry-run`. A job that hits its walltime is resumed by resubmitting the same
script. After submission, poll the queue rather than tailing output files:

```bash
while qstat -u $USER | grep -q '<jobid>'; do sleep 60; done
```
