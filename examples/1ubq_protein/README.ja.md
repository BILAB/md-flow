# 1UBQ によるインストール確認の例

[English](README.md) | 日本語

ユビキチン（PDB 1UBQ、76 残基、単鎖）を使い、
`a_top → minimize → equilibrate → production` の一連の処理が手元の環境で
最後まで動くことを確認します。

## 実行

```bash
cd examples/1ubq_protein
mdflow run -c system.yaml --to production
```

ワークステーションの GPU 1 枚での所要時間の目安は合計 ~3-5 分です。

## mmpbsa 段がない理由

1UBQ には第 2 の鎖もリガンドもないため、`mdflow mmpbsa` は
`pdb.derive_mmpbsa_masks` から `Cannot derive ligand mask` を送出します。
実際のタンパク質–リガンド系の MMPBSA の実例は [`../trypsin_benzamidine/`](../trypsin_benzamidine/README.ja.md) を参照してください。

## 出典

Vijay-Kumar, S.; Bugg, C. E.; Cook, W. J. Structure of ubiquitin refined at
1.8 Å resolution. *J. Mol. Biol.* **1987**, *194*, 531–544.
RCSB PDB: <https://www.rcsb.org/structure/1UBQ>
