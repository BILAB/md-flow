# エンジンと AMBER のビルド

[English](engines.md) | 日本語

デフォルトの MD エンジンは pmemd で、`md.engine` に `sander` または `openmm` を指定すると切り替わります。pmemd の入手方法は [pmemd と sander](#pmemd-と-sander) を参照してください。

sander または pmemd で拘束付きのセグメントを始める前に、mdflow は周期境界で分かれた分子をつなぎ、拘束する原子を力の計算に使う周期像にそろえます。座標を移動した場合は、移動後のリスタートファイルのハッシュを `run_record.jsonl` に記録します。OpenMM は計算中に周期像を選びます。斜交周期箱でも、拘束力の計算と、拘束した距離や角度の記録には同じ規則を使います。

## pmemd と sander

MD の実行エンジンには pmemd、sander、OpenMM を選択できます。pmemd は非商用の利用なら無料、sander と OpenMM は無料のオープンソースです。デフォルトの MD エンジンの pmemd を利用する場合、<https://ambermd.org/GetAmber.php> からインストールして、その `amber.sh` を source してください。`md.engine` が未指定かつ pmemd が無い場合、mdflow はその旨を示して停止します。`md.engine: sander` を指定すると、代わりに AmberTools の `sander` を CPU で実行できますが、速度が遅いため、テストと小さな系以外には非推奨です。

## OpenMM のインストール

**OpenMM** でも、`md.engine: openmm` を指定して同じステージを実行できます（[エンジンの選択](#エンジンの選択)および `skills/mdflow/engines.md` を参照）。

```bash
conda install -c conda-forge openmm       # or: pip install -e '.[openmm]'
python -m openmm.testInstallation         # on the GPU node: is the CUDA platform usable?
pip install nv-openmm-plugin              # optional: NVIDIA cuPotential (Linux, Python 3.12, OpenMM 8.4)
```

## MPI 版の AmberTools

クラスタの環境のように、`MMPBSA.py.MPI` と `mpirun`、その MPI 用にビルドされた `mpi4py` がそろっていれば、MM/PBSA の計算に `MMPBSA.py.MPI` を使用します。conda-forge 版の AmberTools のようにどれかが欠けている場合は、逐次版の `MMPBSA.py` を使用し、その理由を表示します。

```bash
source /path/to/ambertools/amber.sh   # optional: AmberTools with MMPBSA.py.MPI
source /path/to/pmemd/amber.sh        # pmemd, pmemd.cuda_SPFP, pmemd.MPI
export GMX=/path/to/gromacs/bin/gmx   # optional: another gmx
```

## AMBER バージョンの選び方

- 利用可能な**最新の AmberTools と pmemd を使ってください。** pmemd は 2 年ごとにリリースされます（AmberTools 25 + pmemd 24、AmberTools 26 + pmemd 26 など）。クラスタに `pmemd 26` 以降があれば、それを使うのが最も簡単です。AmberTools 24 同梱の `parmed` は numpy 2.x では動作しませんが、AmberTools 25 では修正され、`<AMBERHOME>/miniconda/` 内に `mpi4py` が同梱されています。
- **Blackwell GPU（compute capability 12.0）** では、`sm_120` カーネルを含めてビルドした pmemd が必要です（CUDA ≥ 12.8。確認方法は後述の「エンジンの選択」を参照）。対応方法は以下の 3 つです。
  1. **利用可能な最新の pmemd を使う。** pmemd 26 以降は Blackwell 用カーネルを含みます。
  2. **pmemd をソースから再ビルドする。** クラスタ上の AMBER ソースツリー（または <https://ambermd.org/GetAmber.php>）から、CUDA ≥ 12.8 およびドライバ ≥ 565 の環境で `-DCMAKE_CUDA_ARCHITECTURES="80;86;89;90;120-real"` を指定してビルドします。論文用の数値として採用する前に、CPU で計算した短いトラジェクトリと比較して検証してください。pmemd は AMBER consortium のライセンスに基づく非フリーソフトウェアのため、再ビルドしたバイナリは再配布しないでください。
  3. **CC 8.x / 9.x の GPU（Ampere / Ada Lovelace / Hopper）で実行する。** 標準ビルドの pmemd をそのまま使用します（短いテストであれば `MDFLOW_FORCE_CPU=1` で CPU 実行も可能です）。

## エンジンの選択

`equilibrate`、`rest_pr`、`pre_pr`、`production` では、共通の `equilibrate._engine()` で実行コマンドが決まります。

| 条件 | 実行されるコマンド |
|---|---|
| `md.engine: sander` | `MDFLOW_MPI_NP` が設定されており、`sander.MPI` と `mpirun` が PATH にあれば `mpirun -np $MDFLOW_MPI_NP sander.MPI`、なければ `sander` |
| `MDFLOW_FORCE_CPU` と `MDFLOW_MPI_NP` が設定されており、`pmemd.MPI` と `mpirun` が PATH にある | `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` |
| `MDFLOW_FORCE_CPU` が設定されており、上記以外 | `pmemd`（逐次実行。通常は非推奨） |
| 上記以外 | `pmemd.cuda_SPFP`（なければ `pmemd.cuda`） |

`md.engine: openmm` を指定すると、最小化を含むすべてのステージを `python -m mdflow.openmm_engine` で実行します。このモジュールは pmemd と同じコマンドライン引数を受け取り、共通の `.in` / `disang.rst` ファイルを読み込んで、pmemd と同じ形式の `.out`、NetCDF トラジェクトリ、`rst7` リスタートファイルを出力するため、再開、来歴の記録、gate、解析の動作は変わりません。`md.openmm` では、プラットフォーム（`auto`：CUDA → OpenCL → CPU の優先順）、精度、GPU、および非結合相互作用の実装（`openmm` または NVIDIA の `cupotential`）を選択できます。設定の対応関係、pmemd との差異、cuPotential の要件は [`skills/mdflow/engines.md`](../skills/mdflow/engines.md) を参照してください。

実行ファイルが見つからない場合はエラーになります（pmemd の場合は入手先も表示されます）。`minimize` は CPU 上で `mpirun -np $MDFLOW_MPI_NP pmemd.MPI` を実行します（`md.engine: sander` の場合は `sander.MPI`、MPI が利用できなければ `sander`）。`ngpus: 0` のサイトプロファイルでは、投入スクリプト内で `MDFLOW_FORCE_CPU=1` を export します。

CUDA ビルドのバイナリは、カーネルがコンパイルされた対象のアーキテクチャでのみ動作します。CUDA 12.4 でビルドしたバイナリは `sm_120` を含まないため、Blackwell 世代（CC 12.0）の GPU では `no kernel image is available` となり異常終了します。一方、CUDA 12.8 でビルドしたバイナリは `sm_120` を含みますが、より新しい glibc に加え、対応する CUDA 12.8 の数値計算ライブラリが `LD_LIBRARY_PATH` 上に必要です。長時間の計算を投入する前に、`strings $(command -v pmemd.cuda_SPFP) | grep -o sm_[0-9]*` の結果を対象ノードの `nvidia-smi --query-gpu=compute_cap` の結果と照合し、`ldd` で未解決のライブラリがないことを確認してください。
