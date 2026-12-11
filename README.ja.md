# md-flow

[English](README.md) | 日本語

酵素–基質複合体を対象とした、AMBER 力場による分子動力学（MD）ツールです。MD は pmemd、sander、OpenMM のいずれかで実行でき、NVIDIA cuPotential による高速化も可能です。トラジェクトリ解析、MM/PBSA、元フレームからのスナップショット採取、再現可能な報告書の作成にも対応しています。公開している agent skill は **md-flow**、Python パッケージと CLI は `mdflow` です。構造予測とドッキングは別 skill の **enzy-rx-pair** が扱います。MD には `system.yaml` を、解析には原子マスク・トラジェクトリ区間・化学種固有の基準を明示した `analysis.yaml` を使います。

## インストール

```bash
git clone https://github.com/BILAB/md-flow
cd md-flow
conda env create -n mdflow -f conda-env.yml   # AmberTools + GROMACS from conda-forge
conda activate mdflow
pip install -e '.[report]'  # plotting and HTML/Markdown reports; MCP is optional
```

`conda-env.yml` を使うと、AmberTools（tleap、antechamber、cpptraj、sander、MMPBSA.py）と GROMACS（`gmx`、`prepare` でのイオン配置に使用）がインストールされます。

MD の実行エンジンには pmemd、sander、OpenMM を選択できます。pmemd は非商用の利用なら無料、sander と OpenMM は無料のオープンソースです。デフォルトの MD エンジンの pmemd を利用する場合、<https://ambermd.org/GetAmber.php> からインストールして、その `amber.sh` を source してください。`md.engine` が未指定かつ pmemd が無い場合、mdflow はその旨を示して停止します。`md.engine: sander` を指定すると、代わりに AmberTools の `sander` を CPU で実行できますが、速度が遅いため、テストと小さな系以外には非推奨です。

**OpenMM** でも、`md.engine: openmm` を指定して同じステージを実行できます（[エンジンの選択](#エンジンの選択)および `skills/md-flow/engines.md` を参照）。

```bash
conda install -c conda-forge openmm       # or: pip install -e '.[openmm]'
python -m openmm.testInstallation         # on the GPU node: is the CUDA platform usable?
pip install nv-openmm-plugin              # optional: NVIDIA cuPotential (Linux, Python 3.12, OpenMM 8.4)
```

conda-forge 版の AmberTools は MPI なしでビルドされているため、MM/PBSA の計算にはデフォルトで逐次版の `MMPBSA.py` を使用します。クラスタ上の環境など、`MMPBSA.py.MPI` と `mpirun` を含む AmberTools が `PATH` の上位にあれば、そちらを使用します。

```bash
source /path/to/ambertools/amber.sh   # optional: AmberTools with MMPBSA.py.MPI
source /path/to/pmemd/amber.sh        # pmemd, pmemd.cuda_SPFP, pmemd.MPI
export GMX=/path/to/gromacs/bin/gmx   # optional: another gmx
```

### AMBER バージョンの選び方

- 利用可能な**最新の AmberTools と pmemd を使ってください。** pmemd は 2 年ごとにリリースされます（AmberTools 25 + pmemd 24、AmberTools 26 + pmemd 26 など）。クラスタに `pmemd 26` 以降があれば、それを使うのが最も簡単です。AmberTools 24 同梱の `parmed` は numpy 2.x では動作しませんが、AmberTools 25 では修正され、`<AMBERHOME>/miniconda/` 内に `mpi4py` が同梱されています。
- **Blackwell GPU（compute capability 12.0）** では、`sm_120` カーネルを含めてビルドした pmemd が必要です（CUDA ≥ 12.8。確認方法は後述の「エンジンの選択」を参照）。対応方法は以下の 3 つです。
  1. **利用可能な最新の pmemd を使う。** pmemd 26 以降は Blackwell 用カーネルを含みます。
  2. **pmemd をソースから再ビルドする。** クラスタ上の AMBER ソースツリー（または <https://ambermd.org/GetAmber.php>）から、CUDA ≥ 12.8 およびドライバ ≥ 565 の環境で `-DCMAKE_CUDA_ARCHITECTURES="80;86;89;90;120-real"` を指定してビルドします。論文用の数値として採用する前に、CPU で計算した短いトラジェクトリと比較して検証してください。pmemd は AMBER consortium のライセンスに基づく非フリーソフトウェアのため、再ビルドしたバイナリは再配布しないでください。
  3. **CC 8.x / 9.x の GPU（Ampere / Ada Lovelace / Hopper）で実行する。** 標準ビルドの pmemd をそのまま使用します（短いテストであれば `MDFLOW_FORCE_CPU=1` で CPU 実行も可能です）。

## クイックスタート

```bash
mdflow init mysys                 # writes mysys/system.yaml
cp my_complex.cif mysys/complex.cif  # drop your structure
mdflow run -c mysys/system.yaml --to production  # MD for every replica
mdflow status -c mysys/system.yaml
```

デフォルトの実行手順は minimize → equilibrate → rest_pr（最大強度の拘束で 50 ns）→ pre_pr（拘束を段階的に解除、約 10 ns）→ production（200 ns、拘束なし）です。1 つのトポロジーから作成した独立な 3 レプリカで実行します。rest_pr と pre_pr は拘束を設定した場合のみ実行されます。各ステージは前ステージの最終リスタートファイルから開始します。

**平衡化の判定（gate）：** rest_pr、pre_pr、production に進む前に、完了した平衡化の出力ファイルを検証します。検証項目は、適用された位置拘束マスク、最終温度（`temp_final` から 15 K 以内）、エネルギー最小化構造からの溶質 CA RMSD（< 2 Å）、正味電荷、すべての拘束が出力・記録されていること、および NPT ステージ全体で 50 フレーム以上が保存されていることです。1 つでも満たさない場合は実行を停止し、全項目の結果を `c_eq/gate.json` に記録します。基準は `md.gate`（キーは `defaults.py` を参照）で変更して `mdflow gate -c system.yaml` で再判定するか、`md.gate.enabled: false` で判定を無効にしてください。

**再開：** MD の各ステージの完了判定には、完結した native 出力とリスタートファイルが必要です。production ではさらに、最終ステップ、トラジェクトリの原子数・フレーム数、座標が有限値であること、native の時刻順も検証します。同じコマンドを再実行すると、最初の未完了セグメントから再開します。既存の結果を再利用するには、生成される入力・拘束の一致に加え、記録済みのトポロジーと前ステージのリスタートファイルのハッシュが現在のファイルのハッシュと一致している必要があります。来歴情報の欠落や不一致がある場合は、ステージに応じた再実行手順を表示して停止します。`--from` より前のステージは完了済みで、同様のハッシュ照合を通過している必要があります。入力の比較はそのステージを実行するときにのみ行われます。特定のステージだけをやり直すには `mdflow run -c system.yaml --from STAGE --to STAGE --force` を使います。`--force` のみを指定すると、全レプリカで prepare 以降の全ステージをやり直します。強制再実行では古い出力を退避し、正常完了するまで未完了マーカーを残すため、途中で中断しても古い後続セグメントが暗黙に再利用されることはありません。

**実行の監視：** 各実行ディレクトリ（`repNN/`、`prepare` では作業ディレクトリ）には、pmemd の出力を解析せずに監視ツールから参照できる 2 つのファイルが出力されます。`run.log` には 1 行に 1 つの JSON オブジェクトが追記され、`ts`、`event`、`stage`、`segment` と、イベント（`pipeline_start`、`stage_start`、`segment_start`、`segment_done`、`stage_done`、`stage_skipped`、`gate`、`failed`、`interrupted`、`pipeline_done`）ごとのフィールドが記録されます。`status.json` は状態変化のたびに更新され、`state`（`running`、`failed`、`done` のいずれか）、`stage`、`segment`、`updated`、`host`、`pid` のほか、失敗時には `error`（種別とメッセージ）を含みます。レプリカの失敗はそのレプリカのディレクトリ内にのみ記録されるため、全レプリカの状態をまとめて確認するには `jq -r '[input_filename, .state, .stage, .segment] | @tsv' rep*/status.json` を使います。gate で不合格になった場合は `stage: gate` となり、検査項目と理由は `run.log` に記録されます。外部から強制終了された実行（walltime 超過、ノード喪失など）では `failed` を書き込めないため、`status.json` が `running` のまま `updated` が古くなり、`host` 上に該当 `pid` のプロセスが存在しない状態になります。なお、mdflow はこれらのファイルを実行制御の判断には使用せず、書き込みに失敗しても警告を出すのみです。

すぐに使えるサンプルは [`examples/`](examples/) を参照してください。インストール確認用の系（`1ubq_protein/`、ユビキチン／タンパク質のみ）と、実践的なタンパク質–リガンド系のワークフロー（`trypsin_benzamidine/`、GAFF2 + ABCG2 によるリガンド準備）の両方をパッケージに同梱しています。

## ファイルの配置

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

MD の各ステージのディレクトリには `run_record.jsonl` が出力され、エンジンとその引数、pmemd が使用した乱数シード、および入力・トポロジー・初期座標・拘束の各ファイルの SHA-256 ハッシュがセグメントごとに記録されます。`md.seed` を設定するとセグメントごとのシードを固定できます（レプリカ・ステージ・セグメントごとに異なるシードが割り当てられます）。未設定の場合は pmemd がシードを選択します。

## 最小限の設定

```yaml
input: { pdb: complex.cif }
forcefield: { protein: ff19SB, water: opc, general: gaff2 }
mmpbsa:
  receptor_chains: [A]
  ligand_chains: [B]
  method: gb             # or pb (Poisson-Boltzmann; settings under mmpbsa.pb)
hpc: { site: local }     # or pbs / torque / slurm / uge / path to your own profile YAML
```

`forcefield.water` に `opc` 以外を指定する場合は、`water_box`、`water_frcmod`、`ions_frcmod` の設定も必要です（TIP3P なら `TIP3PBOX`、`frcmod.tip3p`、`frcmod.ionsjc_tip3p`）。これらを省略すると水ボックスとイオンのパラメータが OPC のままになってしまうため、mdflow は設定の読み込み時に停止します。

### `input.pdb` には溶質の構造を指定

`prepare` は `input.pdb` を `a_top/complex.cif` にコピーし、`equilibrate` ステージはこのファイルから位置拘束マスクを `:1-{n_solute_residues} & !@H=` と決定します。残基数は `pdb.solute_residue_count()` で算出され、水と塩イオン（`Na+`、`Cl-`、`K+`。残基名は `defaults.py` に定義）は除外されます。したがって、入力に含まれる結晶水は拘束**されません**が、Mg²⁺ などの他のイオンは溶質として数えられます。

なお、このマスクはトポロジー内で溶質残基が先頭に並んでいることを前提としています。tleap は水を溶質の後ろへ移動させますが、それ以外の順序は入力のまま維持します。そのため、入力構造でリガンドより前に塩イオン（`NA`、`CL`、`K`）があると、そのイオンがマスク範囲に入り、リガンドが範囲外へ押し出されてしまいます。この場合、`equilibrate` は該当残基を示すエラーを出して停止するため、塩イオンはリガンドの後ろへ移動するか削除してください。

系ごとに一度はマスクを確認してください。ステージが決定したマスクは実行時に表示され、実際に適用されたマスクは `c_eq/md1.in` に記録されます。また、平衡化の判定処理でもこの 2 つが比較されます。

```console
$ grep restraintmask rep01/c_eq/md1.in
  ntr=1, restraintmask=':1-234 & !@H=', restraint_wt=10.0,
```

### 別のツールで構築した系：`input.parm7` と `input.rst7`

mdflow は別のツールで構築した系の計算も実行することができます。その AMBER のトポロジーと座標を、`input.pdb` の代わりに `input.parm7` と `input.rst7` で指定します。

```yaml
input:
  parm7: built/system.parm7
  rst7: built/system.rst7     # or one file per replica: [a.rst7, b.rst7, c.rst7]
mmpbsa:
  ligand_mask: ":311"         # AMBER mask of the ligand residues; the rest of the solute is the receptor
```

AMBER 力場を使用し、溶媒和と中和が済んでいる系が必要です。たとえば、自作の tleap スクリプトで構築した系や、`prepare` では構築できない、ジスルフィド結合以外の残基間結合を含む系です（[既知の制限](#既知の制限)）。`prepare` はファイルを検査し、内容を変更せずに `a_top/complex.parm7` と `a_top/complex.rst7`（レプリカごとのファイルをリストで指定した場合は `a_top/complex.repNN.rst7`）へコピーします。以降のステージは、mdflow が構築した系の場合と同じように実行されます。検査では、CHARMM 形式（chamber）または AMOEBA 形式のトポロジー、原子数がトポロジーの原子数と異なる座標、周期境界のボックスの情報を含まない座標、絶対値が 0.001 e 以上の正味電荷のいずれかがあると停止します。`forcefield` と `solvent` は完成済みのトポロジーには作用しないため、どちらか一方でも `input.parm7` と併せて設定するとエラーになります。

`input.start` には渡した座標から開始するステージを指定します。mdflow は `prepare` の次にそのステージを実行します。その間のステージは実行されず、`mdflow status` には skipped と表示されます。

| `input.start` | 座標 | `prepare` の後に実行されるステージ |
|---|---|---|
| `minimize`（デフォルト） | 構築したままの系 | すべて |
| `equilibrate` | エネルギー最小化後の構造 | 平衡化以降。gate はこの座標を基準に溶質 CA RMSD を計算します |
| `rest_pr`、`pre_pr`、`production` | 平衡化済みの系のリスタートファイル（速度の有無は不問） | そのステージ以降。平衡化の判定（gate）は行いません |
| `mmpbsa` | `input.rst7` の代わりに `input.trajectory`（NetCDF） | そのトラジェクトリに対する MM/PBSA |

位置拘束マスクが前述のとおり `:1-{n_solute_residues} & !@H=` であるため、`minimize` と `equilibrate` では、トポロジー内で溶質残基が先頭に並んでいる必要があります。水と前述の塩イオンを除くトポロジーのすべての残基が、残基数に数えられます。溶質残基より前に水や塩イオンがあると、`prepare` は停止します。

`rest_pr`、`pre_pr`、`production` では、リスタートファイルが速度を含む場合、その速度から計算を継続します。速度を含まないファイルの場合は、開始するステージの温度で、レプリカごとに新しい速度を割り当てます。`input.coordinates_only: true` を設定すると、速度を含むリスタートファイルも同じ扱いになり、座標とボックスだけが読み込まれます。AMBER で `ntx=1` と `irest=0` を指定した場合と同じです。

`input.rst7` と `input.trajectory` のリストには、レプリカの順に、レプリカごとのファイルを 1 つずつ指定します。リストの長さが最上位のキー `replicas` の値（デフォルトは 3）と一致しないと、mdflow は停止します。ファイルを 1 つだけ指定すると、すべてのレプリカでそのファイルが使用されます。ただし、`rest_pr`、`pre_pr`、`production` で速度を含むリスタートファイルを 1 つだけ指定すると、すべてのレプリカが同じ座標と速度から開始することになるため、`replicas` が 2 以上の場合に mdflow は停止します。その場合はリストを指定するか、`input.coordinates_only: true` または `replicas: 1` を設定してください。トラジェクトリが 1 つの場合は `replicas: 1` を設定してください。

parm7 には鎖 ID がありません。そのため、`receptor_chains` と `ligand_chains` の代わりに `mmpbsa.ligand_mask` を使用し、拘束の原子は鎖の接頭辞を付けずに（`":311@C1"`）、トポロジーの残基番号で指定します。`input.rst7` を指定した場合は `prepare` が `a_top/complex.pdb` も書き出すので、残基番号はこのファイルで調べることができます。

### 拘束：2 原子なら距離、3 原子なら角度

```yaml
restraints:
  distance:
    - atoms: [":11@OG", ":234@PG"]          # 2 atoms -> distance, Angstrom
      r1: 0.0
      r2: 0.5
      r3: 3.3
      r4: 8.0
      k: 10.0                               # kcal/mol/A^2
      comment: forming bond
    - atoms: [":453@O44", ":453@C66", ":453@CAH"]   # 3 atoms -> ANGLE about the middle one
      r1: 0.0                               # r1..r4 in DEGREES
      r2: 85.0
      r3: 135.0
      r4: 180.0
      k: 100.0                              # kcal/mol/rad^2  (AMBER uses k*dtheta^2, no 1/2)
      comment: Buergi-Dunitz window
```

いずれの形式の拘束も同じ `disang.rst` に書き込まれ、`minimize`、`equilibrate`、`rest_pr`、`pre_pr` で適用されます（`md.production.restraints: true` の場合は `production` でも適用されます）。

**角度を 1–3 距離で代用しないでください。** 余弦定理による変換では角度を挟む 2 辺の長さを固定と仮定する必要があるため、サンプリングされる距離に応じて角度の範囲がずれます。たとえば r = 3.6 Å（C=O = 1.239 Å）で変換した 85–135° の範囲は、r = 3.40 Å では 94–156°、r = 3.76 Å では 78–123° に変化します。さらに拘束の抜け道も生じます。角度を 75° に保ったまま r を 3.83 Å まで伸ばしても 1–3 距離の下限は同様に満たされるため、代用の距離拘束を強めても角度は固定されず、かえって*距離*のほうが範囲外へ押し出されます。

### 知っておくとよい平衡化の設定

| キー（`md.equilibrate` 配下） | デフォルト値 | 変更する理由 |
|---|---|---|
| `keep_trajectories` | `true` | `false` にすると、ステージ終了後に `c_eq/md*.nc` を削除します。平衡化の状態を確認したり、拘束座標を後から再計測したりする場合は残してください。 |
| `ntwx` | 5000 | 1 フレームあたり 10 ps に相当し、デフォルトの 1 ns の平衡化で約 100 フレーム出力されます。 |
| `dumpfreq` | `ntwx` | 拘束の記録（`<segment>_dist.dat`）を出力するステップ間隔です。AMBER は `DUMPFREQ` の重み変更設定がある場合に**限り** `DUMPAVE` ファイルを出力するため、この設定によって拘束の記録が作られます。 |

## 対象：AMBER 力場に限定

本パッケージは **AMBER 系力場**（タンパク質は `ff19SB`、リガンドはデフォルトで `GAFF2` / ABCG2、水は `OPC`）を対象とし、`pmemd`、`sander`、OpenMM のいずれかで MD を実行して `MMPBSA.py` で解析します。GROMACS と CHARMM は代替の MD エンジンとしては意図的に組み込んでいません。MM/PBSA はもともと AMBER に備わっている手法であり、独自の入力を要するエンジンを追加すると、テンプレート・拘束・トポロジーの管理対象が倍増する割に得られる利点が小さいためです。別のツールで AMBER 力場を用いて構築した系は、[`input.parm7`](#別のツールで構築した系inputparm7-と-inputrst7) で指定します。

必要に応じて RESP や AM1-BCC も使用できます。GAFF2/RESP とするか、`forcefield.general: gaff` を指定して、文書に記載した GAFF/AM1-BCC の組み合わせを使用してください。各モデルの電荷・原子タイプ・結合パラメータは、組にしたまま使用します。RESP の HF/ESP 計算を PySCF で行い、続けて AmberTools の `resp` で処理することも可能ですが、バックエンド間の同等性を主張するには、事前に表面の格子点をそろえて出力を検証する必要があります。準備の手順は `skills/md-flow/forcefield_setup.md` を参照してください。

別の構成が必要な場合：

- **CHARMM36m 力場**（膜・脂質・糖鎖系）または**任意の OpenMM スクリプト**：OpenMM を直接使用してください。OpenMM は AMBER の `parm7` と CHARMM の `psf` を同じ API で読み込めるため、本パッケージの `a_top` ステージの出力を入力として再利用できます（`md.engine: openmm` を指定すれば、mdflow 自身の各ステージも OpenMM で実行されます）。
- **GROMACS で MD を実行し、続けて MM/PBSA を行う場合**：そのワークフロー向けに開発された [`gmx_MMPBSA`](https://pypi.org/project/gmx-MMPBSA/) を使用してください。

トポロジーの準備のみを本パッケージで行い、以降の MD を別エンジンで実行したい場合は、`a_top` ステージ（CIF/PDB → 溶媒和・中和済みの AMBER `parm7` + `rst7`）が最も再利用に適しています。

```bash
mdflow run -c system.yaml --to prepare     # a_top/complex.parm7 + complex.rst7 only
mdflow run -c system.yaml --to equilibrate # also repNN/c_eq/md8.rst7 (last eq stage)
```

いずれも標準的な AMBER ファイルであるため、`parm7`/`rst7` に対応したツールであればそのまま利用できます。

## 実際の系での検証

現在の酵素系での評価では、3 つの系を対象とし、系あたり独立した 3 レプリカで各 10 ns の拘束なし本計算を実施しています。完了したステージ、モデル、テスト内容、および限界については [benchmark.ja.md](benchmark.ja.md) を参照してください。トリプシンの入力構造には 6 つのジスルフィド結合の注記があり、`prepare` はそれに従って S–S 結合を作成します（後述の「既知の制限」を参照）。科学的な結論を導く際は、実際に使用する系・力場の組み合わせ・計算手順を検証してください。

### エンジンの選択

`equilibrate`、`rest_pr`、`pre_pr`、`production` では、共通の `equilibrate._engine()` で実行コマンドが決まります。

| 条件 | 実行されるコマンド |
|---|---|
| `md.engine: sander` | `MDFLOW_MPI_NP` が設定されており、`sander.MPI` と `mpirun` が PATH にあれば `mpirun -np $MDFLOW_MPI_NP sander.MPI`、なければ `sander` |
| `MDFLOW_FORCE_CPU` と `MDFLOW_MPI_NP` が設定されており、`pmemd.MPI` と `mpirun` が PATH にある | `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` |
| `MDFLOW_FORCE_CPU` が設定されており、上記以外 | `pmemd`（逐次実行。通常は非推奨） |
| 上記以外 | `pmemd.cuda_SPFP`（なければ `pmemd.cuda`） |

`md.engine: openmm` を指定すると、最小化を含むすべてのステージを `python -m mdflow.openmm_engine` で実行します。このモジュールは pmemd と同じコマンドライン引数を受け取り、共通の `.in` / `disang.rst` ファイルを読み込んで、pmemd と同じ形式の `.out`、NetCDF トラジェクトリ、`rst7` リスタートファイルを出力するため、再開、来歴の記録、gate、解析の動作は変わりません。`md.openmm` では、プラットフォーム（`auto`：CUDA → OpenCL → CPU の優先順）、精度、GPU、および非結合相互作用の実装（`openmm` または NVIDIA の `cupotential`）を選択できます。設定の対応関係、pmemd との差異、cuPotential の要件は [`skills/md-flow/engines.md`](skills/md-flow/engines.md) を参照してください。

実行ファイルが見つからない場合はエラーになります（pmemd の場合は入手先も表示されます）。`minimize` は CPU 上で `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` を実行します（`md.engine: sander` の場合は `sander.MPI`、MPI が利用できなければ `sander`）。`ngpus: 0` のサイトプロファイルでは、投入スクリプト内で `MDFLOW_FORCE_CPU=1` を export します。

CUDA ビルドのバイナリは、カーネルがコンパイルされた対象のアーキテクチャでのみ動作します。CUDA 12.4 でビルドしたバイナリは `sm_120` を含まないため、Blackwell 世代（CC 12.0）の GPU では `no kernel image is available` となり異常終了します。一方、CUDA 12.8 でビルドしたバイナリは `sm_120` を含みますが、より新しい glibc に加え、対応する CUDA 12.8 の数値計算ライブラリが `LD_LIBRARY_PATH` 上に必要です。長時間の計算を投入する前に、`strings $(command -v pmemd.cuda_SPFP) | grep -o sm_[0-9]*` の結果を対象ノードの `nvidia-smi --query-gpu=compute_cap` の結果と照合し、`ldd` で未解決のライブラリがないことを確認してください。

## 既知の制限

実行の停止や意図しない挙動につながりうる点と、その対処法です。

- **gate の合否は出力間隔に左右されます。** 拘束記録の検査では、平衡化の各ステージを少なくとも `ntwx` ステップ実行する必要があります（最初の記録はステップ `ntwx` で出力されます）。また、デフォルトのステージ構成では `ntwx` が約 7000 を超えると 50 フレームの検査に通りません（5000 なら 80 フレーム保存されます）。短いテストでは `md.gate.enabled: false` を設定してください。
- **gate の判定は再開のたびに再実行されます。** 判定には `c_eq/md*.nc` と cpptraj を使うため、平衡化のトラジェクトリを削除していると再開時にここで停止します（この場合は gate を無効にして再開してください）。最終温度は 1 点のみの値であるため、数千原子の系では偶然不合格になることがあります。溶質の CA RMSD（上限 2 Å）は、平衡化の最終構造と最小化後の構造を比較した値です。
- **拘束の `comment` を変えただけでも** `disang.rst` が変化するため、完了済みのステージで再開が拒否されます。
- **ジスルフィド結合は入力で宣言されている場合にのみ作成されます**（PDB の `SSBOND`、または mmCIF の `struct_conn` 内の `disulf`）。`prepare` は対象の Cys を `CYX` に改名し、対ごとに tleap の `bond` を記述します。最終的なトポロジーで S–S 結合の数が対の数と一致しない場合や、2.5 Å を超える S–S 結合がある場合は停止します。ジスルフィド結合が宣言されていない 2 つの Cys は、遊離 Cys のままになります。それ以外の残基間結合（PDB の `LINK`、mmCIF の `covale`、残基間の `CONECT`）は拒否されます。これらを含む入力には、別途作成して結合を検証した AMBER トポロジーを使用し、`input.parm7` で指定してください。金属の `LINK` は明示的に解決する必要があります。mmCIF の金属配位の注記は共有結合としては扱われません。
- **`--force` による再実行（各ステージまたは `prepare`）が中断した場合は**、再開前に改めて `--force` でやり直す必要があります。mdflow は出力を変更する前に `.recompute_incomplete.json` を書き出し、そのステージの以前の生成物とログを `.previous/run-*/` に退避します。このマーカーは、すべての native 出力と production の連結（該当する場合）が検証に通るまで、`--from` より前の前提となるステージも含めて再利用を抑止します。再利用する各セグメントでは、`run_record.jsonl` の最新の記録にあるハッシュが、現在のトポロジーおよび前ステージのリスタートファイルのハッシュと一致している必要があります。この記録がないか内容が変わっている場合は、ステージに応じた強制再実行コマンドを表示して停止します。また、SIGKILL で停止した `prepare` は `a_top/.prepare.lock` を残します。次の実行は 2 時間待機したあと、ロックファイルのパスを報告します。
- 作業ディレクトリ、gmx のパス、ユーザー指定のファイル名に**空白やシェルの特殊文字**（`$(`）が含まれると、投入スクリプト、cpptraj の入力、LEaP で不具合が生じます。
- **`solvent.ion_pos` / `ion_neg` に Na⁺/Cl⁻ 以外を指定すると**、デフォルトのイオンに対する名前の変更やマスク処理は適用されません。
- **`site: local` での `mdflow submit`** は、その呼び出し内で全手順を実行し、最後に出力を表示します。UGE の `-pe` は `extra_pbs_directives` で渡します。`hpc.ncpus` を下げても、プロファイル内の `mpi_np_minimize: 16` はそのまま残ります。
- **平衡化の各ステージでは、最小化後の構造ではなく、そのステージの開始構造を基準に位置拘束をかけます。**

## HPC への投入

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

## MCP

オプションの `mcp` extra をインストールし（`pip install -e '.[mcp]'`）、stdio サーバを Claude Code に登録します。

```bash
claude mcp add mdflow -- mdflow-mcp
```

これで Claude Code から `prepare`、`run`、`render_submit_script`、`status`、および各ステージのツールを呼び出すことができます。ツール一覧と入力スキーマは [`skills/md-flow/mcp_usage.md`](skills/md-flow/mcp_usage.md) を参照してください。

## skill

`skills/` には `md-flow` と、それを補完する `mdflow-parameters` の 2 つの skill があります。同じ Markdown 資料を Claude Code、Codex、Antigravity で共通して利用することができます。パラメータの参照を解決できるよう、2 つの skill は一緒に配置してください。

Claude Code では、skill をコピーするか、このリポジトリをローカルプラグインとして読み込みます。

```bash
cp -r skills/* ~/.claude/skills/
claude --plugin-dir /absolute/path/to/md-flow
```

Codex では、2 つの skill を `~/.agents/skills/` にコピーするか、対応するプラグイン読み込み機能でリポジトリの `.codex-plugin/plugin.json` を取り込みます。Antigravity は `.antigravity-plugin/plugin.json` を使用し、`agy plugin validate --strict .` で検証できます。

`skills/md-flow/` に含まれるファイル：

| ファイル | 内容 |
| --- | --- |
| `SKILL.md` | 対象範囲、科学的な選択、実行、結果の解釈 |
| `prepare_system.md` | a_top：tleap + gmx、入力要件、別のツールで構築した系 |
| `forcefield_setup.md` | デフォルトの GAFF2 + ABCG2／オプションの RESP と AM1-BCC／HF–ESP バックエンドの要件／コミュニティの準備用データベース |
| `run_md.md` | b_min〜f_pr、rest_pr / pre_pr、レプリカ、再開、GPU の事前確認、検証 |
| `engines.md` | pmemd、sander、OpenMM、cuPotential：各エンジンの実行対象、入力の対応、相違点、要件 |
| `distance_restraints.md` | NMR 形式 `disang.rst` の生成、角度拘束 |
| `restraint_recipes.md` | 反応の型ごとの拘束対象。NAC の基準は拘束の目標値ではない |
| `run_mmpbsa.md` | GB または PB／分解／除去マスク |
| `pitfalls.md` | ビルド、拘束、監査、cpptraj 解析での症状 → 原因 → 対処 |
| `mcp_usage.md` | MCP サーバのインストールとツール一覧 |
| `analysis.md` | RMSD/RMSF/PCA/NAC、追加の測定項目、RMSD クラスタリング、NAC 統計、同時分布、誤差の見積もり、元フレームの採取、来歴、報告書 |
| `methods_and_defaults.md` | モデルの一次文献、デフォルト値とその根拠 |
| `assets/report-template.md` | 方法、結果、解釈、限界を記述するための編集可能なテンプレート |
| `assets/report-template.html` | 生成される報告書と同じレイアウト、文字組み、表、ライト／ダーク配色を備えた単体の報告書テンプレート |

## トラジェクトリ解析と報告書

[解析の資料](skills/md-flow/analysis.md)を参照し、実際のトポロジーとトラジェクトリに基づいて `analysis.yaml` を作成してください。フレーム区間と原子選択は明示的に指定してください。あらゆる系に通用する NAC の閾値はありません。RMSF の計算前に構造の重ね合わせを行い、レプリカ間の比較には単一の共通 PCA 基底を使用します。基質の姿勢はタンパク質で重ね合わせた後に測定し、NAC が自発的に現れる回数は拘束なしの本計算でのみ数えます。

`analysis.yaml` では、以下の解析も指定できます。二面角、原子群の中心間距離、複数の距離の最小値、水素結合の占有率と水分子を介した架橋、特定部位周辺の水分子数、慣性半径、表面積、接触、二次構造、原子変位の相関、および MD 出力に含まれる温度・密度・エネルギーの時系列です。平均値には、フレーム間の相関を考慮したレプリカ内の標準誤差と、レプリカ間の平均および標準誤差が付与されます。

反応機構の解析に向けて、`analysis.yaml` ではフレームの RMSD クラスタリングと各クラスターの代表フレーム、および 2 つの観測量の同時分布（NAC の基準を重ねて描画）も指定できます。NAC については、主たる定義に加えて別の定義でも該当フレームを集計でき、全レプリカを統合した割合とともに、時間ブロック単位のブートストラップ区間、自由エネルギー −RT ln p、NAC の滞在回数と滞在時間が算出されます。`mdflow sample` では、クラスターの代表フレーム、選択した観測量の値が広く散らばるフレーム、または各レプリカから一定数のフレームを採取でき、さらに各フレームで特定部位に最も近い水分子を追加することもできます。

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
mdflow report -a analysis -o report.html --snapshots snapshots
```

解析とフレーム採取には、cpptraj と本パッケージが依存する数値計算ライブラリを使用します。報告書の作成にはオプションの `report` extra が必要です。既存の結果を保護するため、出力先にはまだ存在しないパスを指定してください。報告書は編集可能な Markdown 版と同じデータを使用し、失敗した入力や除外された入力を記録するとともに、採取した各フレームの出所の情報を保持します。MM/PBSA は別途 `mdflow mmpbsa` で実行します。解析時に方法、分割、エントロピーの情報を明示すれば、エネルギーの各項と残基ごとの分解を含め、既存の MM/PBSA 出力を取り込むことができます。

## 非標準のパラメータ

`skills/mdflow-parameters/` には、tleap に未登録のリガンド、補因子、修飾残基を扱うための手順が用意されています。

| ファイル | 内容 |
| --- | --- |
| `SKILL.md` | パラメータの出所の完全な記録、組み合わせたモデルの整合性、手順、前提ツール |
| `references/single_provenance.md` | GAFF2 の網羅範囲の確認、公開済みのパラメータ一式、捏造されたパラメータ一式の見分け方 |
| `references/seed.md` | プロトン化状態、配座、立体化学 |
| `references/geometry.md` | UMA + xTB ALPB による構造最適化、電子温度に起因する失敗 |
| `references/charges.md` | HF/6-31G(d) の Merz-Kollman ESP、2 段階の多配座 RESP |
| `references/bonded_terms.md` | ヘシアン射影による結合項、不足している項の補完 |
| `references/validation.md` | 配置したファイルの確認、候補パラメータ一式の比較、記録すべき項目 |
| `references/pitfalls.md` | 症状 → 原因 → 対処 |

## デフォルト値

MD と MM/PBSA の数値のデフォルト値は `src/mdflow/defaults.py` に集約されています。デフォルト値は `system.yaml` で上書きし、生成された `.in` ファイルは直接編集しないでください。一方、解析区間、ブロックサイズ、PCA の成分数、スナップショットの採取方法・数・乱数シードは明示的に指定する必要があります。主要な文献、正確な設定、および検証根拠の限界については、[方法とデフォルト値の根拠](skills/md-flow/methods_and_defaults.md)を参照してください。報告書では実際に使用した方法を引用し、デフォルト値を変更した場合はその値、単位、および出典または実用上の理由を明記してください。

## ライセンス

本パッケージは [MIT License](LICENSE) の下で配布されます。AMBER 自体には AMBER consortium による別のライセンスが適用されます。本パッケージは正規に利用できる AMBER の実行ファイルを呼び出すのみです。

## 引用

このパイプラインで得た結果を公表する場合は、少なくとも以下を引用してください。

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
