# パイプラインの実行

[English](running.md) | 日本語

`mdflow run` は系を 1 回構築し（`prepare`）、レプリカごとに以下のステージを順に実行します。出力はステージごとのディレクトリに分かれます。

## ステージと出力ディレクトリ

<img src="figures/stages.ja.svg" alt="ステージは prepare（a_top）、minimize（b_min）、equilibrate（c_eq、1 ns）、rest_pr（d_rest_pr、50 ns）、pre_pr（e_pre_pr、約 10 ns）、production（f_pr、200 ns）、mmpbsa（g_mmpbsa）の順に実行される。溶質の重原子への位置拘束は equilibrate でのみかかり、その強さは 10 から 0.1 kcal/mol/Å² まで段階的に下がる。100 K から 300 K へ昇温する NVT で 10、続く 8 段の NPT で 10、10、5、2、1、0.5、0.2、0.1。system.yaml で設定した距離と角度の拘束は、minimize、equilibrate、rest_pr では最大強度でかかり、pre_pr では 1、0.5、0.2、0.1、0.05、0.02、0.01 の係数が掛かり、production ではかからない。平衡化の判定（gate）は equilibrate の後に行われる。rest_pr と pre_pr は拘束を設定した場合のみ実行される。">

```
mysys/
├── system.yaml              # config (input, force field, MD, MMPBSA, HPC)
├── complex.cif              # your structure
├── a_top/                   # tleap solvate + ions (shared by all replicas)
├── rep01/ … rep03/          # one directory per replica
│   ├── b_min/               # 2-stage minimization
│   ├── c_eq/                # NVT heat + descending positional-restraint NPT
│   ├── d_rest_pr/           # restraints at full strength, no positional restraints
│   ├── e_pre_pr/            # release ladder (restraint force constants scaled down)
│   ├── f_pr/                # production MD, segments md1..mdN joined into md.nc
│   └── g_mmpbsa/            # ante-MMPBSA + per-residue + pairwise decomp
└── submit_mdflow_r01.sh …   # one submit script per replica (mdflow submit)
```

<img src="figures/layout.ja.svg" alt="作業ディレクトリには、ユーザーが用意した system.yaml と構造ファイル、a_top（1 回だけ構築され、全レプリカで共有。complex.parm7、complex.rst7、complex.pdb を含む）、レプリカごとのディレクトリ（rep01 から rep03。それぞれに run.log と status.json）、レプリカごとの投入スクリプトがある。レプリカのディレクトリには、ステージのディレクトリが b_min（エネルギー最小化）、c_eq（平衡化。gate.json を含む）、d_rest_pr（最大強度の拘束）、e_pre_pr（拘束の段階的な解除）、f_pr（production。セグメント md1 から mdN を md.nc に連結）、g_mmpbsa（RESULTS_MMPBSA.dat）の順に並ぶ。MD の各ステージのディレクトリには run_record.jsonl がある。">

MD の各ステージのディレクトリには `run_record.jsonl` が出力され、エンジンとその引数、pmemd が使用した乱数シード、および入力・トポロジー・初期座標・拘束の各ファイルの SHA-256 ハッシュがセグメントごとに記録されます。`md.seed` を設定するとセグメントごとのシードを固定できます（レプリカ・ステージ・セグメントごとに異なるシードが割り当てられます）。未設定の場合は pmemd がシードを選択します。

## 平衡化の判定（gate）

rest_pr、pre_pr、production に進む前に、完了した平衡化の出力ファイルを検証します。検証項目は、適用された位置拘束マスク、最終温度（`temp_final` から 15 K 以内）、エネルギー最小化構造からの溶質 RMSD（< 2 Å）、正味電荷、すべての拘束が出力・記録されていること、および NPT ステージ全体で 50 フレーム以上が保存されていることです。1 つでも満たさない場合は実行を停止し、全項目の結果を `c_eq/gate.json` に記録します。基準は `md.gate`（キーは `defaults.py` を参照）で変更して `mdflow gate -c system.yaml` で再判定するか、`md.gate.enabled: false` で判定を無効にしてください。

RMSD を求める際の構造の重ね合わせには、溶質の Cα 原子を使います。3 原子に満たない場合は溶質の主鎖重原子を使い、それでも足りなければ溶質の全重原子を使います。使用したマスクは `c_eq/gate.json` に記録します。原子を指定するには、3 原子以上を選ぶ Amber マスクを `md.gate.rmsd_mask` に設定してください。

## 再開

セグメントを再利用するには、`md.engine` を記録された実行エンジンにそろえてください。エンジンを変更する場合は新しい出力ディレクトリを使います。本計算のトラジェクトリの連結では、パスに空白を含められます。

MD の各ステージの完了判定には、完結した native 出力とリスタートファイルが必要です。production ではさらに、最終ステップ、トラジェクトリの原子数・フレーム数、座標が有限値であること、native の時刻順も検証します。同じコマンドを再実行すると、最初の未完了セグメントから再開します。既存の結果を再利用するには、生成される入力・拘束の一致に加え、記録済みのトポロジーと前ステージのリスタートファイルのハッシュが現在のファイルのハッシュと一致している必要があります。来歴情報の欠落や不一致がある場合は、ステージに応じた再実行手順を表示して停止します。`--from` より前のステージは完了済みで、同様のハッシュ照合を通過している必要があります。入力の比較はそのステージを実行するときにのみ行われます。特定のステージだけをやり直すには `mdflow run -c system.yaml --from STAGE --to STAGE --force` を使います。`--force` のみを指定すると、全レプリカで prepare 以降の全ステージをやり直します。強制再実行では古い出力を退避し、正常完了するまで未完了マーカーを残すため、途中で中断しても古い後続セグメントが暗黙に再利用されることはありません。

## 実行の監視

各実行ディレクトリ（`repNN/`、`prepare` では作業ディレクトリ）には、pmemd の出力を解析せずに監視ツールから参照できる 2 つのファイルが出力されます。`run.log` には 1 行に 1 つの JSON オブジェクトが追記され、`ts`、`event`、`stage`、`segment` と、イベント（`pipeline_start`、`stage_start`、`segment_start`、`segment_done`、`stage_done`、`stage_skipped`、`gate`、`failed`、`interrupted`、`pipeline_done`）ごとのフィールドが記録されます。`status.json` は状態変化のたびに更新され、`state`（`running`、`failed`、`done` のいずれか）、`stage`、`segment`、`updated`、`host`、`pid` のほか、失敗時には `error`（種別とメッセージ）を含みます。レプリカの失敗はそのレプリカのディレクトリ内にのみ記録されるため、全レプリカの状態をまとめて確認するには `jq -r '[input_filename, .state, .stage, .segment] | @tsv' rep*/status.json` を使います。gate で不合格になった場合は `stage: gate` となり、検査項目と理由は `run.log` に記録されます。外部から強制終了された実行（walltime 超過、ノード喪失など）では `failed` を書き込めないため、`status.json` が `running` のまま `updated` が古くなり、`host` 上に該当 `pid` のプロセスが存在しない状態になります。なお、mdflow はこれらのファイルを実行制御の判断には使用せず、書き込みに失敗しても警告を出すのみです。
