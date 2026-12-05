# β-トリプシン + ベンズアミジン（PDB 3PTB）：対応しない結合を含む入力の例

[English](README.md) | 日本語

低分子の MMPBSA の標準的なベンチマークです。ウシ β-トリプシン（223 残基）に
ベンズアミジン（BEN、+1 のアミジニウム型の阻害剤）が結合しています。

このタンパク質には 6 本のジスルフィド結合があります。準備の段は元の結合の
注記を保持し、mdflow が残基間の共有結合を構築しないため、この入力を拒否します。
これは拒否の例であり、検証済みの自動 MD の例ではありません。動かすために
結合の注記を削除してはいけません。

## ファイル

| ファイル | 出典 | 備考 |
| --- | --- | --- |
| `complex.cif` | RCSB PDB 3PTB | 登録されたままのデータ。すべての entity が auth chain A にある |
| `prepare_input.py` | 本 repo | gemmi のスクリプト：タンパク質と BEN を chain A / B に分け、Ca²⁺ と水を除く |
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

# 3. confirm that unsupported disulfides stop preparation
mdflow run -c system.yaml --to prepare  # expected nonzero exit with a bond diagnostic
```

同梱の 3 ns/60 フレームの設定は、構成の例です。正しく結合したトリプシンの
トポロジーを保証するものではなく、拒否を越えて先へ進むことを認めるものでも
ありません。別途準備し結合を検証した AMBER の系は、MD や MM/PBSA の前に
それ自体の検証が必要です。

## 設定の内容

- **独自のリガンド入力**：tleap は標準の ff19SB / OPC / GAFF2 力場の後に
  `BEN.prep` + `frcmod.BEN` を読み込み、2 鎖の複合体を
  0.15 M NaCl を含む OPC 水で溶媒和します
- **既定は GAFF2 + ABCG2、代替は RESP と AM1-BCC**：`skills/md-flow/forcefield_setup.md` §A–B を参照
- **MMPBSA の受容体とリガンドの分割**：`receptor_chains: [A]` + `ligand_chains: [B]`。
  設定だけでは検証済みの結合エネルギーの結果は得られません。

## 出典

Marquart, M.; Walter, J.; Deisenhofer, J.; Bode, W.; Huber, R. The geometry
of the reactive site and of the peptide groups in trypsin, trypsinogen and
its complexes with inhibitors. *Acta Crystallogr. B* **1983**, *39*, 480–490.
RCSB PDB: <https://www.rcsb.org/structure/3PTB>
