# 設定

[English](configuration.md) | 日本語

`system.yaml` には MD と MM/PBSA の設定を記述します。`mdflow init NAME` を実行すると、雛形が `NAME/system.yaml` に書き出されます。

真偽値は引用符を付けずに `true` または `false` と書きます。`replicas` など整数を求める項目には整数を指定します。小数を指定できる項目には整数も使えます。同じ設定ブロック内で各キーは 1 回だけ指定してください。

## 最小限の system.yaml

```yaml
input: { pdb: complex.cif }
forcefield: { protein: ff19SB, water: opc, general: gaff2 }
mmpbsa:
  receptor_chains: [A]
  ligand_chains: [B]
  method: gb             # or pb (Poisson-Boltzmann; settings under mmpbsa.pb)
hpc: { site: local }     # or pbs / torque / slurm / uge / path to your own profile YAML
```

PDB の登録構造の多くのように、リガンドの鎖 ID がタンパク質と同じ場合は、鎖の代わりに `ligand_mask` を指定します。`mmpbsa: { ligand_mask: ":LIG" }` はリガンドを残基名で選択し、それ以外をすべて受容体とします。
mmCIF 入力では、`receptor_chains` と `ligand_chains` に元の鎖 ID をそのまま指定します。
どのキーも指定しない場合は、2 番目の鎖をリガンドとします。ほかの分子もリガンドになりうる場合、つまり同じ配列の二量体の場合と、2 番目の鎖がペプチドか核酸で、複合体に低分子も含まれる場合は停止します。

次の 2 つの設定は、省略すると別の設定に従います。`mmpbsa.radii` は `mmpbsa.igb` に従い（8 は `mbondi3`、2 と 5 は `mbondi2`、1 は `mbondi`、7 は `bondi`）、`mmpbsa.saltcon` は `solvent.ion_concentration` に従います。

## OPC 以外の水モデル

`forcefield.water` に `opc` 以外を指定する場合は、`water_box`、`water_frcmod`、`ions_frcmod` の設定も必要です（TIP3P なら `TIP3PBOX`、`frcmod.tip3p`、`frcmod.ionsjc_tip3p`）。これらを省略すると水ボックスとイオンのパラメータが OPC のままになってしまうため、mdflow は設定の読み込み時に停止します。
`prepare` は `solvateBox` の箱を原子の範囲まで縮め、箱の面をはさんで重なる水を取り除きます。このため、最初の NPT は約 0.9 g/cm³ の密度から始まります。塩のイオン対の数は、平衡化で縮む箱の体積ではなく、水分子の数から決めます。`ion_concentration: 0.15` では、水 369 分子に 1 対です。このほかに、正味電荷を打ち消すイオンを加えます。

## `input.pdb` には溶質の構造を指定

`prepare` は `input.pdb` を `a_top/complex.cif` にコピーし、`equilibrate` ステージはこのファイルから位置拘束マスクを `:1-{n_solute_residues} & !@H=` と決定します。残基数は `pdb.solute_residue_count()` で算出され、水と塩イオン（`Na+`、`Cl-`、`K+`。残基名は `defaults.py` に定義）は除外されます。したがって、入力に含まれる結晶水は拘束**されません**が、Mg²⁺ などの他のイオンは溶質として数えられます。

なお、このマスクはトポロジー内で溶質残基が先頭に並んでいることを前提としています。tleap は水を溶質の後ろへ移動させますが、それ以外の順序は入力のまま維持します。そのため、入力構造でリガンドより前に塩イオン（`NA`、`CL`、`K`）があると、そのイオンがマスク範囲に入り、リガンドが範囲外へ押し出されてしまいます。この場合、`equilibrate` は該当残基を示すエラーを出して停止するため、塩イオンはリガンドの後ろへ移動するか削除してください。

mmCIF 入力では、`a_top/residue_map.json` に溶質の元の鎖 ID、残基番号、挿入コードと、LEaP と最終トポロジーでの残基の連番との対応を記録します。

系ごとに一度はマスクを確認してください。ステージが決定したマスクは実行時に表示され、実際に適用されたマスクは `c_eq/md1.in` に記録されます。また、平衡化の判定処理でもこの 2 つが比較されます。

```console
$ grep restraintmask rep01/c_eq/md1.in
  ntr=1, restraintmask=':1-234 & !@H=', restraint_wt=10.0,
```

## 拘束：2 原子なら距離、3 原子なら角度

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

距離の拘束では、どの数値も省略できます。デフォルトは `r1: 0`、`r2: 0.5`、`r3: 3.2`、`k: 2` で、`r4` は 8 Å です（`r3` が 5 Å を超える場合は `r3` + 3 Å）。角度の拘束では `r2`、`r3`、`k` が必須です。数値の順序が正しくない場合や、範囲の外で力が働かない場合は停止します。

いずれの形式の拘束も同じ `disang.rst` に書き込まれ、`minimize`、`equilibrate`、`rest_pr`、`pre_pr` で適用されます（`md.production.restraints: true` の場合は `production` でも適用されます）。

原子は `:INDEX@ATOM` の形で指定します。`INDEX` はトポロジーの残基の連番で、入力構造の残基番号ではありません。`AA:42@SG` のように鎖 ID を前に付けると、その残基が入力構造で別の鎖に属していた場合に停止します。mmCIF 入力では、元の残基番号と連番の対応が `a_top/residue_map.json` に記録されます。

**角度を 1–3 距離で代用しないでください。** 余弦定理による変換では角度を挟む 2 辺の長さを固定と仮定する必要があるため、サンプリングされる距離に応じて角度の範囲がずれます。たとえば r = 3.6 Å（C=O = 1.239 Å）で変換した 85–135° の範囲は、r = 3.40 Å では 94–156°、r = 3.76 Å では 78–123° に変化します。さらに拘束の抜け道も生じます。角度を 75° に保ったまま r を 3.83 Å まで伸ばしても 1–3 距離の下限は同様に満たされるため、代用の距離拘束を強めても角度は固定されず、かえって*距離*のほうが範囲外へ押し出されます。

## 知っておくとよい平衡化の設定

| キー（`md.equilibrate` 配下） | デフォルト値 | 変更する理由 |
|---|---|---|
| `keep_trajectories` | `true` | `false` にすると、ステージ終了後に `c_eq/md*.nc` を削除します。平衡化の状態を確認したり、拘束座標を後から再計測したりする場合は残してください。 |
| `ntwx` | 5000 | 1 フレームあたり 10 ps に相当し、デフォルトの 1 ns の平衡化で約 100 フレーム出力されます。 |
| `dumpfreq` | `ntwx` | 拘束の記録（`<segment>_dist.dat`）を出力するステップ間隔です。AMBER は `DUMPFREQ` の重み変更設定がある場合に**限り** `DUMPAVE` ファイルを出力するため、この設定によって拘束の記録が作られます。 |

## デフォルト値

MD と MM/PBSA の数値のデフォルト値は `src/mdflow/defaults.py` に集約されています。デフォルト値は `system.yaml` で上書きし、生成された `.in` ファイルは直接編集しないでください。一方、解析区間、ブロックサイズ、PCA の成分数、スナップショットの採取方法・数・乱数シードは明示的に指定する必要があります。主要な文献、正確な設定、および検証根拠の限界については、[方法とデフォルト値の根拠](../skills/mdflow/methods_and_defaults.md)を参照してください。報告書では実際に使用した方法を引用し、デフォルト値を変更した場合はその値、単位、および出典または実用上の理由を明記してください。
