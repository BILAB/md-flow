# HPC への投入

[English](hpc.md) | 日本語

同梱のサイトプロファイル（`local`、`pbs`、`torque`、`slurm`、`uge`）は `src/mdflow/sites/` にあり、汎用的なプレースホルダのみを含みます。クラスタ固有の値（キュー名、AMBER のパス、conda 環境、ノード指定）は、必ずパッケージ外に置いたプロファイルに記述し、`system.yaml` から参照してください。

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --site pbs --jobname myrun --dry-run  # writes the script only
mdflow submit -c system.yaml --site pbs --jobname myrun            # writes + qsubs
```

`submit` はレプリカごとに 1 つのスクリプト `submit_<jobname>_rNN.sh`（内部で `mdflow run ... --replica N` を実行）を生成して投入します。最初に開始されたレプリカのジョブが `a_top/` を作成し、他のジョブは作成が終わるまで待機します。`--site {local,pbs,torque,slurm,uge,<path>}`、`--jobname`、`--from <stage>`、`--to <stage>`、`--replica N`、`--dry-run` に対応しています。walltime に達したジョブは、同じスクリプトを再投入すれば再開できます。投入後は出力ファイルを `tail` するのではなく、キューの状態を定期的に確認してください。

```bash
while qstat -u $USER | grep -q '<jobid>'; do sleep 60; done
```
