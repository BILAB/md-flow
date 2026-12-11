# md-flow

[English](README.md) | 日本語

酵素–基質複合体を対象とした、AMBER 力場による分子動力学（MD）ツールです。MD は pmemd、sander、OpenMM のいずれかで実行でき、NVIDIA cuPotential による高速化も可能です。トラジェクトリ解析、MM/PBSA、元フレームからのスナップショット採取、再現可能な報告書の作成にも対応しています。公開している agent skill は **md-flow**、Python パッケージと CLI は `mdflow` です。構造予測とドッキングは別 skill の **enzy-rx-pair** が扱います。MD には `system.yaml` を、解析には原子マスク・トラジェクトリ区間・化学種固有の基準を明示した `analysis.yaml` を使います。

<img src="docs/figures/overview.ja.svg" alt="mdflow run は system.yaml と構造（CIF または PDB）、または別のツールで構築した parm7 と rst7 を読み込む。prepare が溶媒和と中和を行った系を a_top に 1 回だけ構築する。続いて、独立した 3 つのレプリカのそれぞれで、minimize、equilibrate、平衡化の判定（gate）、rest_pr（最大強度の拘束、50 ns）、pre_pr（拘束を段階的に解除、約 10 ns）、production（拘束なし、200 ns）、mmpbsa が実行される。rest_pr と pre_pr は拘束を設定した場合のみ実行され、MD エンジンは pmemd、sander、OpenMM のいずれか。mdflow analyze、mdflow sample、mdflow report が、production のトラジェクトリと analysis.yaml から解析結果、スナップショット、report.html を作る。">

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

OpenMM、MPI 版の AmberTools、AMBER バージョンの選び方は[エンジンと AMBER のビルド](docs/engines.ja.md)を参照してください。

## クイックスタート

```bash
mdflow init mysys                 # writes mysys/system.yaml
cp my_complex.cif mysys/complex.cif  # drop your structure
mdflow run -c mysys/system.yaml --to production  # MD for every replica
mdflow status -c mysys/system.yaml
```

デフォルトの実行手順は minimize → equilibrate → rest_pr（最大強度の拘束で 50 ns）→ pre_pr（拘束を段階的に解除、約 10 ns）→ production（200 ns、拘束なし）です。1 つのトポロジーから作成した独立な 3 レプリカで実行します。rest_pr と pre_pr は拘束を設定した場合のみ実行されます。各ステージは前ステージの最終リスタートファイルから開始します。

各ステージと出力ディレクトリ、平衡化の判定（gate）、再開、実行の監視は[パイプラインの実行](docs/running.ja.md)を参照してください。

すぐに使えるサンプルは [`examples/`](examples/) を参照してください。インストール確認用の系（`1ubq_protein/`、ユビキチン／タンパク質のみ）と、実践的なタンパク質–リガンド系のワークフロー（`trypsin_benzamidine/`、GAFF2 + ABCG2 によるリガンド準備）の両方をパッケージに同梱しています。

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

そのほかの設定は[設定](docs/configuration.ja.md)を参照してください。

## ドキュメント

| ページ | 内容 |
|---|---|
| [パイプラインの実行](docs/running.ja.md) | ステージと出力ディレクトリ、平衡化の判定（gate）、再開、実行の監視 |
| [設定](docs/configuration.ja.md) | 水モデル、入力構造、拘束、平衡化の設定、デフォルト値 |
| [別のツールで構築した系](docs/imported_systems.ja.md) | `input.parm7` と `input.rst7`、開始するステージ、速度の扱い |
| [エンジンと AMBER のビルド](docs/engines.ja.md) | OpenMM と cuPotential、MPI 版の AmberTools、AMBER のバージョン、エンジンの選択 |
| [HPC への投入](docs/hpc.ja.md) | サイトプロファイル、`mdflow submit` |
| [トラジェクトリ解析と報告書](docs/analysis.ja.md) | `analysis.yaml`、`mdflow analyze`、`mdflow sample`、`mdflow report` |
| [対象と既知の制限](docs/scope_and_limits.ja.md) | 対応する力場、別の構成の選択肢、実行の停止や意図しない挙動につながる点 |
| [agent skill と MCP](docs/agents.ja.md) | MCP サーバ、skill の `md-flow` と `mdflow-parameters` |
| [検証の範囲](benchmark.ja.md) | リリース時の検証に使った系、モデル、テスト |
| [検証記録](docs/validation.ja.md) | 検証に使ったエンジン、プラットフォーム、バージョンと、その結果 |

## ライセンス

本パッケージは [MIT License](LICENSE) の下で配布されます。AMBER 自体には AMBER consortium による別のライセンスが適用されます。本パッケージは正規に利用できる AMBER の実行ファイルを呼び出すのみです。

## 引用

このパイプラインで得た結果を公表する場合は、少なくとも以下を引用してください。

- Miller III, B. R.; McGee, T. D.; Swails, J. M.; Homeyer, N.; Gohlke, H.;
  Roitberg, A. E. *J. Chem. Theory Comput.* **2012**, *8*, 3314–3321.
  doi: 10.1021/ct300418h
- AMBER Reference Manual — <https://ambermd.org/Manuals.php>
