# md-flow

[English](README.md) | 日本語

酵素–基質複合体を対象とする、AMBER 力場の分子動力学（MD）の道具です。MD は pmemd、sander、
OpenMM のいずれかで実行でき、NVIDIA cuPotential で高速化することもできます。トラジェクトリ解析、
MM/PBSA、元のフレームからのスナップショット採取、再現可能な報告書の作成も行います。
公開している agent skill は **md-flow**、Python パッケージと CLI は `mdflow` です。
構造予測とドッキングは別の **enzy-rx-pair** skill が扱います。
MD は `system.yaml` を使い、解析は原子マスク、トラジェクトリの区間、化学種に固有の基準を
明示した `analysis.yaml` を使います。

## インストール（editable）

```bash
git clone https://github.com/BILAB/md-flow
cd md-flow
conda env create -n mdflow -f conda-env.yml   # AmberTools + GROMACS from conda-forge
conda activate mdflow
pip install -e '.[report]'  # plotting and HTML/Markdown reports; MCP is optional
```

`conda-env.yml` を使うと、AmberTools（tleap、antechamber、cpptraj、sander、MMPBSA.py）と
GROMACS（`gmx`。`prepare` がイオンの配置に使います）がインストールされます。

**pmemd は conda にありません。** pmemd は AmberTools とは別に配布されています（非商用は無料、
<https://ambermd.org/GetAmber.php>）。インストールして、その `amber.sh` を source してください。
pmemd が無い場合、mdflow はその旨を示して停止します。`md.engine: sander` を指定すると、
代わりに AmberTools の `sander` を CPU で実行します。ずっと遅いため、テストと小さな系に使います。

**OpenMM** でも、`md.engine: openmm` で同じ段を実行できます
（[エンジンの選択](#エンジンの選択)と `skills/md-flow/engines.md` を参照）。

```bash
conda install -c conda-forge openmm       # or: pip install -e '.[openmm]'
python -m openmm.testInstallation         # on the GPU node: is the CUDA platform usable?
pip install nv-openmm-plugin              # optional: NVIDIA cuPotential (Linux, Python 3.12, OpenMM 8.4)
```

conda-forge の AmberTools は MPI なしでビルドされているため、MM/PBSA は既定で逐次版の
`MMPBSA.py` を実行します。クラスタにインストールされたものなど、`MMPBSA.py.MPI`（と `mpirun`）を
含む AmberTools が `PATH` の前のほうにあれば、そちらを使います。

```bash
source /path/to/ambertools/amber.sh   # optional: AmberTools with MMPBSA.py.MPI
source /path/to/pmemd/amber.sh        # pmemd, pmemd.cuda_SPFP, pmemd.MPI
export GMX=/path/to/gromacs/bin/gmx   # optional: another gmx
```

### AMBER のバージョンの選び方

- 環境で使える**最新の AmberTools と pmemd を使ってください。**
  pmemd は 2 年ごとに公開されます（AmberTools 25 + pmemd 24、
  AmberTools 26 + pmemd 26、…）。クラスタに `pmemd 26`（またはそれ以降）があれば
  それを使うのが最も簡潔です。AmberTools 24 に同梱の `parmed` は numpy 2.x で
  動きません。AmberTools 25 ではこれが修正され、`<AMBERHOME>/miniconda/` の中に
  `mpi4py` が同梱されています。
- **Blackwell GPU（compute capability 12.0）** には `sm_120` のカーネルを含めてビルドした
  pmemd が必要です（CUDA ≥ 12.8。確認方法は下の「エンジンの選択」にあります）。選択肢は 3 つです。
  1. **使える最新の pmemd を使う**（pmemd 26 以降は Blackwell のカーネルを含みます）。
  2. **pmemd をソースから再ビルドする。** クラスタの AMBER のソースツリー（または
     <https://ambermd.org/GetAmber.php>）から、CUDA ≥ 12.8 とドライバ ≥ 565 に対して
     `-DCMAKE_CUDA_ARCHITECTURES="80;86;89;90;120-real"` でビルドします。論文に使う数値として
     信頼する前に、短い CPU のトラジェクトリと比べて検証してください。pmemd は AMBER
     consortium のライセンスによる非フリーのソフトウェアなので、再ビルドしたバイナリは再配布しないでください。
  3. **CC 8.x / 9.x の GPU（Ampere / Ada Lovelace / Hopper）で実行する。** 標準の pmemd の
     ビルドを使うか、短いテストでは `MDFLOW_FORCE_CPU=1` を設定します。

## クイックスタート

```bash
mdflow init mysys                 # writes mysys/system.yaml
cp my_complex.cif mysys/complex.cif  # drop your structure
mdflow run -c mysys/system.yaml --to production  # MD for every replica
mdflow status -c mysys/system.yaml
```

既定の手順は、minimize → equilibrate → rest_pr（拘束を最大の強さにして 50 ns）
→ pre_pr（拘束を段階的に外す、約 10 ns）→ production（200 ns、拘束なし）です。
1 つのトポロジーから作った独立な 3 つのレプリカで実行します。rest_pr と pre_pr は
拘束を設定した場合にのみ実行します。各段は前の段の最後のリスタートファイルから始まります。

**平衡化の判定（gate）。** rest_pr、pre_pr、production の前に、終わった平衡化を
その出力ファイルから検査します。検査項目は、使われた位置拘束のマスク、最終温度（`temp_final` から
15 K 以内）、エネルギー最小化した構造からの溶質の CA RMSD（< 2 Å）、正味の電荷、すべての拘束が
書き出されて記録されたこと、NPT の段を通じて 50 フレーム以上が保存されたことです。1 つでも
満たさなければ実行は停止し、`c_eq/gate.json` にすべての項目が記録されます。基準は `md.gate` で
変更し（キーは `defaults.py` にあります）、`mdflow gate -c system.yaml` で再検査するか、
`md.gate.enabled: false` を設定してください。

**再開。** MD の各段は、完了した native の出力とリスタートファイルを必要とします。
production ではさらに、最後のステップ、トラジェクトリの原子数とフレーム数、座標が有限であること、
native の時刻の並びも検査します。同じコマンドを再実行すると、最初の未完了のセグメントから続けます。
再利用するには、生成した入力と拘束が一致し、記録したトポロジーと前の段のリスタートファイルの
ハッシュが現在のファイルのハッシュと一致する必要があります。来歴が欠けている、または一致しない場合は、
段に応じた再実行の指示を示して停止します。`--from` より前の段は完了していて、同じハッシュの
照合に通る必要があります。入力の比較はその段を実行するときだけ行います。
1 つの段をやり直すには `mdflow run -c system.yaml --from STAGE --to STAGE --force` を使います。`--force` だけを
付けると、すべてのレプリカで prepare 以降のすべての段をやり直します。強制実行では古い出力を
別に保存し、正常に完了するまで未完了の印を残すため、中断した実行が古い後続のセグメントを
気づかないうちに再利用することはありません。

**実行の監視。** 各実行ディレクトリ（`repNN/`、`prepare` では作業ディレクトリ）には、pmemd の
出力を解析しなくても監視の道具が読める 2 つのファイルがあります。`run.log` には 1 行に 1 つの
JSON オブジェクトが追記されます。中身は `ts`、`event`、`stage`、`segment` と、イベント
（`pipeline_start`、`stage_start`、`segment_start`、`segment_done`、
`stage_done`、`stage_skipped`、`gate`、`failed`、`interrupted`、`pipeline_done`）ごとの項目です。`status.json` は
変化のたびに書き直され、`state`（`running`、`failed`、`done` のいずれか）、`stage`、`segment`、
`updated`、`host`、`pid`、失敗した場合は `error`（その種類とメッセージ）を持ちます。レプリカの失敗は
そのレプリカのディレクトリのファイルにだけ記録されるため、
`jq -r '[input_filename, .state, .stage, .segment] | @tsv' rep*/status.json` ですべての
レプリカを一度に一覧できます。gate で不合格になった場合は `stage: gate` となり、項目とその理由は
`run.log` にあります。外部から停止された実行（walltime、ノードの喪失）は `failed` を書けません。
その `status.json` は `running` のままで、`updated` が古く、`host` に `pid` のプロセスがありません。
mdflow はこれらのファイルに基づいて制御を判断することはなく、書き込みに失敗しても警告を出すだけです。

すぐに使える出発点は [`examples/`](examples/) を参照してください。インストールの確認用の系
（`1ubq_protein/`、ユビキチン／タンパク質のみ）と、実際のタンパク質–リガンドの手順
（`trypsin_benzamidine/`、GAFF2 + ABCG2 によるリガンドの準備）の両方を
パッケージに同梱しています。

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

MD の各段のディレクトリには `run_record.jsonl` があり、セグメントごとに、エンジンとその引数、
pmemd が使った乱数の種、入力・トポロジー・初期座標・拘束の各ファイルの SHA-256 ハッシュを
記録します。`md.seed` を設定するとセグメントごとの種を固定できます（レプリカ、段、
セグメントごとに別の種になります）。設定しなければ pmemd が種を選びます。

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

`forcefield.water` を `opc` 以外にする場合は、`water_box`、`water_frcmod`、
`ions_frcmod` も必要です（TIP3P では `TIP3PBOX`、`frcmod.tip3p`、`frcmod.ionsjc_tip3p`）。
指定しないと、水の箱とイオンのパラメータが OPC のままになるため、mdflow は読み込みの時点で停止します。

### `input.pdb` には溶質の構造を指定

`prepare` は `input.pdb` を `a_top/complex.cif` にコピーし、`equilibrate` の段はこのファイルから
位置拘束のマスクを `:1-{n_solute_residues} & !@H=` として決めます。残基数は
`pdb.solute_residue_count()` が数え、水と塩のイオン（`Na+`、`Cl-`、
`K+`。残基名は `defaults.py` にあります）を除きます。このため、入力に含まれる結晶水は
拘束**されません**が、Mg²⁺ などのほかのイオンは溶質として数えます。このマスクは、トポロジーの中で
溶質の残基が先頭にあることを前提とします。tleap は水を溶質の後ろへ移しますが、それ以外は入力の順を
保ちます。そのため、入力でリガンドより前に塩のイオン（`NA`、`CL`、`K`）があると、そのイオンが
マスクの中に入ってリガンドをマスクの外へ押し出します。この場合 `equilibrate` はその残基を示す
エラーで停止します。そのようなイオンはリガンドの後ろに置くか、削除してください。

系ごとに一度確認してください。段は決めたマスクを表示し、`c_eq/md1.in` には実際に使ったマスクが
記録され、平衡化の判定がその 2 つを比べます。

```console
$ grep restraintmask rep01/c_eq/md1.in
  ntr=1, restraintmask=':1-234 & !@H=', restraint_wt=10.0,
```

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

どちらの形式も同じ `disang.rst` に書き込まれ、`minimize`、
`equilibrate`、`rest_pr`、`pre_pr` で適用されます（`md.production.restraints: true` の場合は
`production` でも適用されます）。

**角度を 1–3 距離で表さないでください。** 余弦定理による変換では、角度を決める 2 本の辺の長さを
固定と仮定する必要があるため、角度の範囲がサンプリングされる距離とともにずれます。r = 3.6 Å で
変換した 85–135° の範囲は（C=O を 1.239 Å として）、r = 3.40 Å では 94–156°、r = 3.76 Å では
78–123° になります。また、抜け道も残ります。角度を 75° に保ったまま r を 3.83 Å まで伸ばしても
1–3 距離の下限は同じように満たされるため、代わりの距離拘束を強めても角度は固定されず、
*距離*のほうが範囲の外へずれます。

### 知っておくとよい平衡化の設定

| キー（`md.equilibrate` の下） | 既定値 | 変更する理由 |
|---|---|---|
| `keep_trajectories` | `true` | `false` にすると、段の終了後に `c_eq/md*.nc` を削除します。平衡化を調べたり、拘束した座標を後で測り直したりするには残してください。 |
| `ntwx` | 5000 | 1 フレームあたり 10 ps で、既定の 1 ns の平衡化で約 100 フレームです。 |
| `dumpfreq` | `ntwx` | 拘束の記録（`<segment>_dist.dat`）の間隔のステップ数です。AMBER は `DUMPFREQ` の重みの変更がある場合に**限り** `DUMPAVE` ファイルを書くため、この設定によって拘束の記録が作られます。 |

## 対象：AMBER 力場のみ

このパッケージは **AMBER 力場の系統**（タンパク質は `ff19SB`、リガンドは既定で
`GAFF2` / ABCG2、水は `OPC`）を対象とし、`pmemd`、`sander`、OpenMM の
いずれかで実行して `MMPBSA.py` で解析します。GROMACS と CHARMM は、意図して別の MD エンジンとして
組み込んでいません。MM/PBSA は本来 AMBER のものであり、専用の入力が必要なエンジンを加えると
扱うテンプレート・拘束・トポロジーの範囲が倍になる一方で、得られる利点はわずかなためです。

RESP と AM1-BCC も、求めに応じて使うことができます。GAFF2/RESP を使うか、
`forcefield.general: gaff` で文書化された GAFF/AM1-BCC の組み合わせを使ってください。
各モデルの電荷・原子タイプ・結合パラメータは組にしたまま使います。RESP の HF/ESP 計算は
PySCF で行い、続けて AmberTools の `resp` を使うこともできます。ただし、バックエンドが同等だと
主張する前に、表面の格子点をそろえ、その出力を検証する必要があります。準備の経路は
`skills/md-flow/forcefield_setup.md` を参照してください。

別の構成が必要な場合：

- **CHARMM36m 力場**（膜・脂質・糖鎖の系）または
  **自由な OpenMM のスクリプト**：OpenMM を直接使ってください。
  OpenMM は AMBER の `parm7` と CHARMM の `psf` を同じ API で読むため、このパッケージの
  `a_top` の段の出力を入力として再利用できます（`md.engine: openmm` を指定すると、
  mdflow 自身の段を OpenMM で実行します）。
- **GROMACS で MD を行い、続けて MM/PBSA を行う場合**：その流れのために作られた
  [`gmx_MMPBSA`](https://pypi.org/project/gmx-MMPBSA/) を使ってください。

このパッケージの `a_top` の段（CIF/PDB → 溶媒和・中和した AMBER の
`parm7` + `rst7`）は、トポロジーの準備だけを使い、その後の MD は別のエンジンで行いたい場合に
最も再利用しやすい部分です。

```bash
mdflow run -c system.yaml --to prepare     # a_top/complex.parm7 + complex.rst7 only
mdflow run -c system.yaml --to equilibrate # also repNN/c_eq/md8.rst7 (last eq stage)
```

どちらも通常の AMBER のファイルなので、`parm7`/`rst7` を読む道具ならそのまま使うことができます。

## 実際の系での検証

現在の酵素での評価では、3 つの系を使い、系ごとに独立な 3 つのレプリカで、レプリカごとに
10 ns の拘束なしの本計算を行っています。完了した段、モデル、テスト、限界は
[benchmark.ja.md](benchmark.ja.md) を参照してください。
トリプシンの入力には 6 つのジスルフィド結合の注記があり、`prepare` はその注記に従って S–S 結合を作ります
（下の「既知の制限」を参照）。科学的な結論に使う実際の系、力場の組み合わせ、手順を検証してください。

### エンジンの選択

`equilibrate`、`rest_pr`、`pre_pr`、`production` は `equilibrate._engine()` を共有します。

| 条件 | 実行されるコマンド |
|---|---|
| `md.engine: sander` | `MDFLOW_MPI_NP` を設定し、`sander.MPI` と `mpirun` が PATH にあれば `mpirun -np $MDFLOW_MPI_NP sander.MPI`、なければ `sander` |
| `MDFLOW_FORCE_CPU` を設定し、`MDFLOW_MPI_NP` を設定し、`pmemd.MPI` と `mpirun` が PATH にある | `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` |
| `MDFLOW_FORCE_CPU` を設定し、それ以外 | `pmemd`（逐次。通常は望ましくありません） |
| それ以外 | `pmemd.cuda_SPFP`、なければ `pmemd.cuda` |

`md.engine: openmm` では、最小化を含むすべての段を `python -m mdflow.openmm_engine` で実行します。
これは pmemd のコマンドラインを受け取り、同じ `.in` / `disang.rst` ファイルを読み、pmemd と同じ形式の
`.out`、NetCDF のトラジェクトリ、`rst7` のリスタートファイルを書くため、再開、来歴、gate、解析は
変わりません。`md.openmm` で、プラットフォーム（`auto`：CUDA、次に OpenCL、次に CPU）、精度、
GPU、非結合相互作用の実装（`openmm` または NVIDIA の `cupotential`）を選びます。設定の対応、
pmemd との違い、cuPotential の要件は
[`skills/md-flow/engines.md`](skills/md-flow/engines.md) にあります。

実行ファイルが無い場合はエラーになります（pmemd の場合は入手先を示します）。
`minimize` は CPU で `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` を実行します（`md.engine: sander` では
`sander.MPI`、MPI が無ければ `sander`）。`ngpus: 0` のサイトプロファイルでは、投入スクリプトで
`MDFLOW_FORCE_CPU=1` を export します。

CUDA のビルドは、カーネルをコンパイルしたアーキテクチャでのみ動きます。CUDA 12.4 で
ビルドしたバイナリは `sm_120` を含まないため、Blackwell 世代（CC 12.0）のカードでは
`no kernel image is available` で異常終了します。CUDA 12.8 でビルドしたバイナリは `sm_120` を
含みますが、より新しい glibc と、専用の CUDA 12.8 の数値計算ライブラリを `LD_LIBRARY_PATH` に
必要とします。長い計算を投入する前に、`strings $(command -v pmemd.cuda_SPFP) | grep -o sm_[0-9]*`
の結果を対象ノードの `nvidia-smi --query-gpu=compute_cap` と比べ、`ldd` で解決できないライブラリが
無いことを確認してください。

## 既知の制限

実行を止めたり誤らせたりしうる点と、その対処です。

- **gate の合否は出力の間隔に左右されます。** 拘束の記録の検査では、平衡化のどの段も少なくとも `ntwx`
  ステップ実行する必要があります（最初の記録はステップ `ntwx` で書かれます）。また、既定の段階では
  `ntwx` が約 7000 を超えると 50 フレームの検査に通りません（5000 なら 80 フレームを保存します）。
  短いテストでは `md.gate.enabled: false` を設定します。
- **gate の判定は再開のたびにやり直されます。** 判定には `c_eq/md*.nc` と cpptraj を使うため、平衡化の
  トラジェクトリを削除した実行はそこで停止します（その再開では gate を無効にしてください）。
  最終温度は 1 点の値なので、数千原子の系では偶然に不合格となることがあります。溶質の CA RMSD
  （上限 2 Å）は、平衡化の最後の構造を最小化した構造と比べた値です。
- **拘束の `comment` だけを変えても** `disang.rst` が変わるため、完了した段は再開を拒否します。
- **ジスルフィド結合は、入力で宣言されている場合にのみ作られます**（PDB の `SSBOND`、mmCIF の
  `struct_conn` の `disulf`）。`prepare` はそれらの Cys を `CYX` に改名し、対ごとに tleap の `bond` を
  書きます。最終的なトポロジーで S–S 結合の数が対の数と一致しないか、2.5 Å を超える S–S 結合がある場合は停止します。
  ジスルフィド結合が宣言されていない 2 つの Cys は、遊離した Cys のままです。ほかの残基間の結合（PDB の
  `LINK`、mmCIF の `covale`、残基間の `CONECT`）は拒否されます。そうした入力には、別に準備して結合を
  検証した AMBER のトポロジーを使ってください。金属の LINK は明示的に解決する必要があります。
  mmCIF の金属配位の注記は共有結合として扱いません。
- **`--force` での再実行が中断した場合**（段、または `prepare`）は、再開する前に `--force` で
  やり直す必要があります。mdflow は出力を変える前に `.recompute_incomplete.json` を書き、
  その段の以前の生成物とログを `.previous/run-*/` に保管します。
  この印は、native の出力すべてと production の連結（ある場合）が検証に通るまで、`--from` より前の
  前提の段を含めて再利用を止めます。再利用する各セグメントでは、`run_record.jsonl` の最新の
  項目が現在のトポロジーと前の段のリスタートファイルのハッシュに一致する必要があります。
  証拠が無いか変わっている場合は、段に応じた強制再実行のコマンドを示して停止します。
  SIGKILL で停止した `prepare` は `a_top/.prepare.lock` を残します。次の実行は 2 時間待ち、
  その後ロックの path を報告します。
- 作業ディレクトリ、gmx の path、独自のファイル名に**空白やシェルの特殊文字**（`$(`）があると、
  投入スクリプト、cpptraj の入力、LEaP が壊れます。
- **`solvent.ion_pos` / `ion_neg` を Na⁺/Cl⁻ 以外にすると**、既定のイオンのようには
  名前の変更やマスクの処理を受けません。
- **`site: local` での `mdflow submit`** は、呼び出しの中で手順全体を実行し、最後に出力を表示します。
  UGE の `-pe` は `extra_pbs_directives` で渡します。`hpc.ncpus` を下げても、プロファイルの
  `mpi_np_minimize: 16` はそのまま残ります。
- **平衡化の各段は、最小化した構造ではなくその段の開始構造に位置を拘束します。**

## HPC への投入

同梱のサイトプロファイル（`local`、`pbs`、`torque`、`slurm`、`uge`）は
`src/mdflow/sites/` にあり、一般的なプレースホルダだけを含みます。クラスタ固有の値
（キュー名、AMBER の path、conda 環境、ノードの指定）は、このパッケージの外に置いたプロファイルに
必ず記入し、`system.yaml` から参照してください。

```yaml
hpc:
  site_file: ~/site_profiles/our_cluster.yaml
```

```bash
mdflow submit -c system.yaml --site pbs --jobname myrun --dry-run  # writes the script only
mdflow submit -c system.yaml --site pbs --jobname myrun            # writes + qsubs
```

`submit` はレプリカごとに 1 つのスクリプト（`submit_<jobname>_rNN.sh`。それぞれ
`mdflow run ... --replica N` を実行します）を書いて投入します。最初に始まったレプリカのジョブが
`a_top/` を作り、ほかのジョブはそれを待ちます。
`--site {local,pbs,torque,slurm,uge,<path>}`、`--jobname`、`--from <stage>`、`--to <stage>`、`--replica N`、
`--dry-run` に対応しています。walltime に達したジョブは、同じスクリプトを再投入すれば
再開します。投入後は、出力ファイルを tail するのではなく、キューを定期的に確認してください。

```bash
while qstat -u $USER | grep -q '<jobid>'; do sleep 60; done
```

## MCP

オプションの `mcp` extra をインストールし（`pip install -e '.[mcp]'`）、
stdio サーバを Claude Code に登録します。

```bash
claude mcp add mdflow -- mdflow-mcp
```

これで Claude Code から `prepare`、`run`、`render_submit_script`、`status`、
各段のツールを呼ぶことができます。ツールの一覧と入力スキーマは
[`skills/md-flow/mcp_usage.md`](skills/md-flow/mcp_usage.md) を参照してください。

## skill

`skills/` には `md-flow` と、それを補う `mdflow-parameters` の一式があります。
同じ Markdown の資料を Claude Code、Codex、Antigravity で使うことができます。パラメータの参照が
解決できるように、2 つの一式は一緒に置いてください。

Claude Code では、一式をコピーするか、このリポジトリをローカルのプラグインとして読み込みます。

```bash
cp -r skills/* ~/.claude/skills/
claude --plugin-dir /absolute/path/to/md-flow
```

Codex では、2 つの一式を `~/.agents/skills/` にコピーするか、リポジトリの
`.codex-plugin/plugin.json` を対応するプラグインの取り込み機能で取り込みます。Antigravity は
`.antigravity-plugin/plugin.json` を使い、`agy plugin validate --strict .` で検査できます。

`skills/md-flow/` に含まれるファイル：

| ファイル | 内容 |
| --- | --- |
| `SKILL.md` | 対象範囲、科学的な選択、実行、結果の解釈 |
| `prepare_system.md` | a_top：tleap + gmx、入力の要件 |
| `forcefield_setup.md` | GAFF2 + ABCG2 の既定／任意の RESP と AM1-BCC／HF–ESP のバックエンドの要件／コミュニティの準備用データベース |
| `run_md.md` | b_min から f_pr まで。rest_pr / pre_pr、レプリカ、再開、GPU の事前確認、検証 |
| `engines.md` | pmemd、sander、OpenMM、cuPotential：それぞれが実行するもの、入力の対応、違い、要件 |
| `distance_restraints.md` | NMR の `disang.rst` の生成、角度拘束 |
| `restraint_recipes.md` | 反応の型ごとに拘束するもの。NAC の基準は拘束の対象ではない |
| `run_mmpbsa.md` | GB または PB／分解／除去のマスク |
| `pitfalls.md` | ビルド、拘束、監査、cpptraj の解析での症状 → 原因 → 対処 |
| `mcp_usage.md` | MCP サーバのインストールとツールの一覧 |
| `analysis.md` | RMSD/RMSF/PCA/NAC、追加の測定、RMSD クラスタリング、NAC の統計、同時分布、誤差の見積もり、元のフレームの採取、来歴、報告書 |
| `methods_and_defaults.md` | モデルの一次文献、既定値とその根拠 |
| `assets/report-template.md` | 方法、結果、解釈、限界を書くための編集可能なテンプレート |
| `assets/report-template.html` | 生成される報告書と同じレイアウト、文字組み、表、ライト／ダークの配色を持つ単体の報告書テンプレート |

## トラジェクトリ解析と報告書

[解析の資料](skills/md-flow/analysis.md)を参照し、実際のトポロジーとトラジェクトリから
`analysis.yaml` を書いてください。フレームの区間と原子の選択は明示的に指定し、
どの系にも使える NAC の閾値はありません。RMSF の前に重ね合わせを行い、レプリカの比較には
共通の PCA の基底を 1 つ使います。基質の姿勢はタンパク質で重ね合わせた後に測り、NAC が
自然に現れる回数は拘束なしの本計算でのみ数えます。

`analysis.yaml` では、次の解析も指定できます。二面角、原子群の中心どうしの距離、複数の距離のうち
最短のもの、水素結合の占有率と水分子を介した橋、特定の部位のまわりの水分子の数、慣性半径、
表面積、接触、二次構造、原子の変位の相関、MD の出力にある温度・密度・エネルギーの時系列です。
平均値には、フレーム間の相関を考慮したレプリカ内の標準誤差と、レプリカ間の平均と標準誤差が付きます。

反応機構の解析に向けて、`analysis.yaml` ではフレームの RMSD クラスタリングと各クラスターの
代表フレーム、2 つの観測量の同時分布（NAC の基準を重ねて描きます）も指定できます。NAC については
主の定義に加えて別の定義でも該当するフレームを数えられ、全レプリカをまとめた割合に、時間ブロックを
再抽出するブートストラップによる区間、自由エネルギー −RT ln p、NAC に滞在した回数と時間が付きます。
`mdflow sample` では、クラスターの代表フレーム、選んだ観測量の値が広く散らばるフレーム、
各レプリカから決まった数のフレームを採取でき、各フレームで特定の部位に最も近い水分子を追加できます。

```bash
mdflow analyze -a analysis.yaml -o analysis
mdflow sample -a analysis -o snapshots --method uniform --count 5 --seed 17
mdflow sample -a analysis -o nac_snapshots --method cluster --count 5 --seed 17 --nac-only
mdflow report -a analysis -o report.html --snapshots snapshots
```

解析と採取には、cpptraj と、パッケージが依存する数値計算のライブラリを使います。
報告書の作成にはオプションの `report` extra が必要です。既存の結果を守るため、出力先の path は
まだ存在しない path にしてください。報告書は編集可能な Markdown 版と同じデータを使い、失敗した入力や
除外した入力を記録し、採取した各フレームの出所の情報を保持します。
MM/PBSA は別に `mdflow mmpbsa` で実行します。解析では、方法、分割、エントロピーの情報を明示すれば、
エネルギーの各項と残基ごとの分解を含めて、その既存の出力を取り込むことができます。

## 非標準のパラメータ

`skills/mdflow-parameters/` には、tleap が知らないリガンド、補因子、修飾残基のための
手順があります。

| ファイル | 内容 |
| --- | --- |
| `SKILL.md` | 出所を 1 つにする規則、手順、前提とする道具 |
| `references/single_provenance.md` | GAFF2 の網羅の確認、公開済みのパラメータ一式、捏造された一式の見分け方 |
| `references/seed.md` | プロトン化状態、配座、立体化学 |
| `references/geometry.md` | UMA + xTB ALPB による構造、電子温度による失敗 |
| `references/charges.md` | HF/6-31G(d) の Merz-Kollman ESP、2 段階の多配座 RESP |
| `references/bonded_terms.md` | ヘシアンの射影による結合項、欠けた項の補完 |
| `references/validation.md` | 配置したファイルの確認、候補の一式の比較、記録すべきもの |
| `references/pitfalls.md` | 症状 → 原因 → 対処 |

## 既定値（1 か所で定義）

MD と MM/PBSA の数値の既定値は `src/mdflow/defaults.py` にあります。既定値は
`system.yaml` で上書きし、生成された `.in` ファイルを手で編集しないでください。解析の区間、ブロックの
大きさ、PCA の成分の数、スナップショットの方法・数・種は明示的に入力する必要があります。
主な文献、正確な設定、検証の根拠の限界は
[方法と既定値の根拠](skills/md-flow/methods_and_defaults.md)を参照してください。
報告書では実際に使った方法を引用し、既定値を変えた場合はその値、単位、出典または実用上の理由を
示してください。

## ライセンス

このパッケージは MIT License の下で配布されます（`LICENSE` を参照）。
AMBER 自体には、AMBER consortium による別のライセンスが適用されます。
このパッケージは、正当に利用できる AMBER の実行ファイルを呼び出して動かすだけです。

## 引用

このパイプラインで得た結果を公表する場合は、少なくとも次を引用してください。

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
