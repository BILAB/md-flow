# 別のツールで構築した系

[English](imported_systems.md) | 日本語

mdflow は別のツールで構築した系の計算も実行することができます。その AMBER のトポロジーと座標を、`input.pdb` の代わりに `input.parm7` と `input.rst7` で指定します。

```yaml
input:
  parm7: built/system.parm7
  rst7: built/system.rst7     # or one file per replica: [a.rst7, b.rst7, c.rst7]
mmpbsa:
  ligand_mask: ":311"         # AMBER mask of the ligand residues; the rest of the solute is the receptor
```

AMBER 力場を使用し、溶媒和と中和が済んでいる系が必要です。たとえば、自作の tleap スクリプトで構築した系や、`prepare` では構築できない、ジスルフィド結合以外の残基間結合を含む系です（[既知の制限](scope_and_limits.ja.md#既知の制限)）。`prepare` はファイルを検査し、内容を変更せずに `a_top/complex.parm7` と `a_top/complex.rst7`（レプリカごとのファイルをリストで指定した場合は `a_top/complex.repNN.rst7`）へコピーします。以降のステージは、mdflow が構築した系の場合と同じように実行されます。検査では、CHARMM 形式（chamber）または AMOEBA 形式のトポロジー、原子数がトポロジーの原子数と異なる座標ファイル、周期境界のボックスの情報を含まない座標ファイル、絶対値が 0.001 e 以上の正味電荷のいずれかがあると停止します。`forcefield` と `solvent` は完成済みのトポロジーには作用しないため、どちらか一方でも `input.parm7` と併せて設定するとエラーになります。

`input.start` には渡した座標から開始するステージを指定します。mdflow は `prepare` の次にそのステージを実行します。その間のステージは実行されず、`mdflow status` には skipped と表示されます。

| `input.start` | 座標 | `prepare` の後に実行されるステージ |
|---|---|---|
| `minimize`（デフォルト） | 構築したままの系 | すべて |
| `equilibrate` | エネルギー最小化後の構造 | 平衡化以降。gate はこの座標を基準に溶質 CA RMSD を計算します |
| `rest_pr`、`pre_pr`、`production` | 平衡化済みの系のリスタートファイル（速度の有無は不問） | そのステージ以降。平衡化の判定（gate）は行いません |
| `mmpbsa` | `input.rst7` の代わりに `input.trajectory`（NetCDF） | そのトラジェクトリに対する MM/PBSA |

<img src="figures/start.ja.svg" alt="input.start の値ごとに 1 行で、どの行でも input.parm7 を渡す。prepare は常に実行され、ファイルを検査して a_top にコピーする。start: minimize（デフォルト）では input.rst7 に構築したままの系を渡し、すべてのステージが実行される。start: equilibrate ではエネルギー最小化後の構造を渡し、minimize は実行されない。start: rest_pr、pre_pr、production では平衡化済みの系のリスタートファイル（速度の有無は不問）を渡し、そのステージから開始する。それより前のステージは実行されず、平衡化の判定（gate）も行われない。start: mmpbsa では input.rst7 の代わりに input.trajectory（NetCDF）を渡し、mmpbsa だけが実行される。gate が行われるのは最初の 2 行だけ。">

位置拘束マスクが `:1-{n_solute_residues} & !@H=` であるため（[`input.pdb` には溶質の構造を指定](configuration.ja.md#inputpdb-には溶質の構造を指定)）、`minimize` と `equilibrate` では、トポロジー内で溶質残基が先頭に並んでいる必要があります。`n_solute_residues` は、水と 1 価の塩イオン（`Na+`、`Cl-`、`K+` など）を除いたトポロジーの全残基の数です。溶質残基より前に水や塩イオンがあると、`prepare` は停止します。

`rest_pr`、`pre_pr`、`production` では、リスタートファイルが速度を含む場合、その速度から計算を継続します。速度を含まないファイルの場合は、開始するステージの温度で、レプリカごとに新しい速度を割り当てます。`input.coordinates_only: true` を設定すると、速度を含むリスタートファイルも同じ扱いになり、座標とボックスだけが読み込まれます。AMBER で `ntx=1` と `irest=0` を指定した場合と同じです。

`input.rst7` と `input.trajectory` のリストには、レプリカの順に、レプリカごとのファイルを 1 つずつ指定します。リストの長さが最上位のキー `replicas` の値（デフォルトは 3）と一致しないと、mdflow は停止します。`input.rst7` にファイルを 1 つだけ指定すると、すべてのレプリカでそのファイルが使用されます。ただし、`rest_pr`、`pre_pr`、`production` で速度を含むリスタートファイルを 1 つだけ指定すると、すべてのレプリカが同じ座標と速度から開始することになるため、`replicas` が 2 以上の場合に mdflow は停止します。その場合はリストを指定するか、`input.coordinates_only: true` または `replicas: 1` を設定してください。トラジェクトリが 1 つの場合、`replicas` は未設定なら 1 になります。同じトラジェクトリを複数のレプリカに指定すると、mdflow は停止します。MM/PBSA はフレームを番号で選ぶため、トラジェクトリの時刻は使用しません。

parm7 には鎖 ID がありません。そのため、`receptor_chains` と `ligand_chains` の代わりに `mmpbsa.ligand_mask` を使用し、拘束の原子は鎖の接頭辞を付けずに（`":311@C1"`）、トポロジーの残基番号で指定します。`input.rst7` を指定した場合は `prepare` が `a_top/complex.pdb` も書き出すので、残基番号はこのファイルで調べることができます。
