# HPC への投入

[English](hpc.md) | 日本語

同梱のサイトプロファイル（`local`、`pbs`、`torque`、`slurm`、`uge`）は `src/mdflow/sites/` にあり、汎用的なプレースホルダのみを含みます。クラスタ固有の値（キュー名、AMBER のパス、conda 環境、ノード指定）は、必ずパッケージ外に置いたプロファイルに記述し、`system.yaml` から参照してください。

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --jobname myrun --dry-run
mdflow submit -c system.yaml --jobname myrun
```

`submit` はレプリカごとに 1 つのスクリプト `submit_<jobname>_rNN.sh`（内部で `mdflow run ... --replica N` を実行）を生成して投入します。最初に開始されたレプリカのジョブが `a_top/` を作成し、他のジョブは作成が終わるまで待機します。`--site {local,pbs,torque,slurm,uge,<path>}`、`--jobname`、`--from <stage>`、`--to <stage>`、`--replica N`、`--dry-run` に対応しています。
`--dry-run` を付けると投入前にスクリプトを確認できます。`--site` を付けると、その実行では `hpc.site_file` の代わりに `--site` のプロファイルが使われ、警告が出ます。`system.yaml` のプロファイルを使う場合は `--site` を省いてください。

MPI プロセス数の既定値は、プロファイルと `hpc` の設定を統合した後の `ncpus` です。少ないプロセス数で実行するには、`mpi_np_minimize` に 1 から `ncpus` までの整数を指定します。

UGE では `queue` が `-q` に反映されます。`ngpus` が 1 以上の場合は `uge_gpu_resource` にサイトの GPU 資源名を指定します。`ncpus` が 2 以上の場合は `uge_parallel_env` にサイトの並列環境名を指定します。mdflow はこれらの設定を使って GPU 台数と CPU スロット数を指定します。既存のプロファイルを移行する場合は、対応する指定を `uge_resources` と `extra_pbs_directives` から削除してください。

制限時間に達したジョブは、同じスクリプトで再開できます。`prepare` が強制終了した場合、ロックの所有者が同じホストのプロセスで、停止していることを確認できれば、mdflow は `a_top/.prepare.lock` を引き継ぎます。所有者が別のホストのプロセスの場合は、待機メッセージに所有者とロックのパスを表示します。プロセスとジョブが停止したことを確認してから、メッセージに表示されたロックの削除コマンドを実行して再投入してください。

投入後はキューでジョブの状態を確認してください。

```bash
while qstat -u $USER | grep -q '<jobid>'; do sleep 60; done
```
