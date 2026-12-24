# mdflow

[English](README.md) | 日本語

<img src="docs/figures/overview.ja.svg" alt="mdflow run は system.yaml と構造（CIF または PDB）、または別のツールで構築した parm7 と rst7 を読み込む。prepare が溶媒和と中和を行った系を a_top に 1 回だけ構築する。続いて、独立した 3 つのレプリカのそれぞれで、minimize、equilibrate、平衡化の判定（gate）、rest_pr（最大強度の拘束、50 ns）、pre_pr（拘束を段階的に解除、約 10 ns）、production（拘束なし、200 ns）、mmpbsa が実行される。rest_pr と pre_pr は拘束を設定した場合のみ実行され、MD エンジンは pmemd、sander、OpenMM のいずれか。mdflow analyze、mdflow sample、mdflow report が、production のトラジェクトリと analysis.yaml から解析結果、スナップショット、report.html を作る。">

**mdflow** は、酵素–基質複合体の **AMBER 力場による分子動力学（MD）** を、1 つの構造と 1 つの `system.yaml` から実行します。続けて、**MM/PBSA** による結合エネルギーの計算、トラジェクトリの解析、元フレームのスナップショットの採取、再現可能な報告書の作成までを行います。MD は pmemd、sander、OpenMM のいずれかで実行し、NVIDIA cuPotential による高速化も可能です。Python パッケージ、CLI、agent skill の名前は、いずれも `mdflow` です。

同梱の 1UBQ の例は `conda-env.yml` で導入する CPU 版 sander を使います。次のコマンドで本計算までの動作を確認できます。

```bash
cd examples/1ubq_protein && mdflow run -c system.yaml --to production
```

自分の系で本計算を行う場合は、推奨エンジンの pmemd を使います。

```bash
mdflow init mysys                 # writes mysys/system.yaml
cp my_complex.cif mysys/complex.cif  # drop your structure
mdflow run -c mysys/system.yaml --to production  # MD for every replica
mdflow status -c mysys/system.yaml
```

`mdflow run` は系を 1 回だけ構築し、独立した 3 つのレプリカのそれぞれで、下のステージを順に実行します。各ステージは前のステージの最終リスタートファイルから開始します。

**prepare → minimize → equilibrate → rest_pr → pre_pr → production → mmpbsa**

| ステージ | ディレクトリ | 内容 | デフォルトの長さ |
|---|---|---|---|
| `prepare` | `a_top/` | 複合体を溶媒和・中和する（tleap、`gmx genion`）。全レプリカで 1 回だけ | |
| `minimize` | `b_min/` | 2 段階のエネルギー最小化 | |
| `equilibrate` | `c_eq/` | 300 K への NVT 昇温、位置拘束を段階的に弱める NPT、平衡化の判定（gate） | 1 ns |
| `rest_pr` | `d_rest_pr/` | 設定した拘束を最大強度でかけた MD | 50 ns |
| `pre_pr` | `e_pre_pr/` | 拘束の段階的な解除：拘束の力の定数に 1 から 0.01 までの係数を掛ける | 約 10 ns |
| `production` | `f_pr/` | 拘束なしの MD | 200 ns |
| `mmpbsa` | `g_mmpbsa/` | MM/PBSA（GB または PB）と、残基ごと・残基ペアごとのエネルギー分解 | |

`rest_pr` と `pre_pr` は拘束を設定した場合のみ実行されます。

## 機能

- CIF または PDB の構造から開始できるほか、別のツールで構築した `parm7` と `rst7` からも開始できます（[別のツールで構築した系](docs/imported_systems.ja.md)）。
- 距離と角度の拘束を `rest_pr` まで最大強度で保ち、拘束なしの production の前に段階的に解除します（[設定](docs/configuration.ja.md)）。
- 平衡化の結果を判定基準（gate）で確認し、中断した実行は同じコマンドで再開できます（[パイプラインの実行](docs/running.ja.md)）。
- MD エンジンには pmemd、sander、OpenMM を選択でき、NVIDIA cuPotential も使えます（[エンジンと AMBER のビルド](docs/engines.ja.md)）。
- レプリカごとに 1 つのジョブを、local、PBS、TORQUE、Slurm、UGE に投入できます（[HPC への投入](docs/hpc.ja.md)）。
- 原子マスク、トラジェクトリ区間、化学種固有の基準を明示した `analysis.yaml` から、トラジェクトリの解析、元フレームの採取、HTML の報告書の作成を行います（[トラジェクトリ解析と報告書](docs/analysis.ja.md)）。
- 同梱の skill と MCP サーバを使って、AI エージェントにワークフローを実行させることができます（[agent skill](#agent-skill)）。

ドキュメントの全ページは [docs/index.ja.md](docs/index.ja.md) にあります。

## インストール

```bash
git clone https://github.com/BILAB/mdflow
cd mdflow
conda env create -n mdflow -f conda-env.yml   # AmberTools + GROMACS from conda-forge
conda activate mdflow
pip install -e '.[report]'  # plotting and HTML/Markdown reports; MCP is optional
```

`conda-env.yml` を使うと、AmberTools（tleap、antechamber、cpptraj、sander、MMPBSA.py）と GROMACS（`gmx`、`prepare` でのイオン配置に使用）がインストールされます。デフォルトの MD エンジンの pmemd は、<https://ambermd.org/GetAmber.php> から別にインストールします。pmemd、sander、OpenMM については[エンジンと AMBER のビルド](docs/engines.ja.md)を参照してください。

[`examples/`](examples/) には、インストール確認用の系（`1ubq_protein/`、ユビキチン、タンパク質のみ）と、タンパク質–リガンド系のワークフロー（`trypsin_benzamidine/`、GAFF2 + ABCG2 によるリガンド準備）があります。

## CLI のサブコマンド

| サブコマンド | 役割 |
|---|---|
| `init NAME` | `NAME/system.yaml` に雛形を書き出す |
| `run` | 全ステージ、または `--from` と `--to` で指定した範囲を実行する。再実行すると続きから再開する |
| `prepare`、`minimize`、`equilibrate`、`rest_pr`、`pre_pr`、`production`、`mmpbsa` | 1 つのステージを実行する |
| `status` | レプリカごとに、完了したステージと実行しなかったステージを表示する |
| `gate` | 完了した平衡化を判定基準で確認する |
| `submit` | レプリカごとにジョブスクリプトを書き出して投入する |
| `analyze`、`sample`、`report` | トラジェクトリの解析、元フレームの選択、報告書の作成 |

MD のサブコマンドには `-c system.yaml` を指定します。`analyze` には `-a analysis.yaml -o DIR` を指定し、`sample` と `report` はそのディレクトリを `-a` で読み込みます。オプションの一覧は `mdflow SUBCOMMAND --help` で表示できます。

## agent skill

`skills/` には、`mdflow` skill と、tleap が扱えないリガンド・補因子・修飾残基のための補助の `mdflow-parameters` があります。Claude Code では両方を `~/.claude/skills/` に、Codex では `~/.agents/skills/` にコピーします。構造予測とドッキングは別 skill の `pairzyme` が扱います。MCP サーバと各 skill のファイルは [agent skill と MCP](docs/agents.ja.md) を参照してください。

## ライセンス

本パッケージは [MIT License](LICENSE) の下で配布されます。AMBER 自体には AMBER consortium による別のライセンスが適用されます。本パッケージは正規に利用できる AMBER の実行ファイルを呼び出すのみです。

## 引用

このパイプラインで得た結果を公表する場合は、少なくとも以下を引用してください。

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
