# β-トリプシン + ベンズアミジン（PDB 3PTB）：ジスルフィド結合を含むタンパク質–リガンドの例

[English](README.md) | 日本語

低分子の MMPBSA の標準的なベンチマークです。ウシ β-トリプシン（223 残基）に
ベンズアミジン（BEN、+1 のアミジニウム型の阻害剤）が結合しています。

このタンパク質には 6 本のジスルフィド結合があります。`prepare` は 6 つの `disulf`
の注記を読み、それらの Cys を `CYX` に改名して、tleap で各組を結合します。最終的な
トポロジーに 2.5 Å 以下の S–S 結合が 6 本そろっていなければ停止します。注記は
残してください。注記がなければ Cys は遊離のままです。

## ファイル

| ファイル | 出典 | 備考 |
| --- | --- | --- |
| `complex.cif` | RCSB PDB 3PTB | 登録されたままのデータ。すべての entity が auth chain A にある |
| `prepare_input.py` | 本 repo | gemmi のスクリプト：タンパク質と BEN を chain A / B に分け、Ca²⁺ と水を除く |
| `complex_2chain.cif` | `prepare_input.py` の出力 | タンパク質が chain A、BEN が chain B。`system.yaml` の入力 |
| `prepare_ligand.sh` | 本 repo | antechamber + parmchk2：BEN.pdb → BEN.prep + frcmod.BEN（GAFF2 + ABCG2、電荷 +1） |
| `system.yaml` | 本 repo | mdflow の設定 |

## 実行

```bash
# 0. activate the mdflow conda env (parmed/gemmi/biopython etc.)
conda activate mdflow

# 1. split BEN out of chain A
python prepare_input.py

# 2. parameterize BEN (requires AmberTools — antechamber, parmchk2)
source /path/to/ambertools/amber.sh
bash prepare_ligand.sh

# 3. prepare, then check the six S-S bonds in prepare_summary.json ("disulfides": 6)
mdflow run -c system.yaml --to prepare
mdflow run -c system.yaml
```

同梱の 3 ns/60 フレームの設定は、パイプライン全体を短く確認するためのもので、
収束した結合エネルギーを求めるためのものではありません。

## 設定の内容

- 独自のリガンド入力：tleap は標準の ff19SB / OPC / GAFF2 力場の後に
  `BEN.prep` + `frcmod.BEN` を読み込みます。続いて `prepare` が、2 鎖の複合体を
  0.15 M NaCl を含む OPC 水で溶媒和します。
- 既定は GAFF2 + ABCG2、代替は RESP と AM1-BCC：`skills/md-flow/forcefield_setup.md` §A–B を参照
- MMPBSA の受容体とリガンドの分割：`receptor_chains: [A]` + `ligand_chains: [B]`。

## 出典

Marquart, M.; Walter, J.; Deisenhofer, J.; Bode, W.; Huber, R. The geometry
of the reactive site and of the peptide groups in trypsin, trypsinogen and
its complexes with inhibitors. *Acta Crystallogr. B* **1983**, *39*, 480–490.
RCSB PDB: <https://www.rcsb.org/structure/3PTB>
