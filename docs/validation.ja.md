# 検証記録

[English](validation.md) | 日本語

mdflow を確認するために何を、どこで、どの版で実行し、何が分かったかの記録。各項目には**確認していない**事項も挙げる。新しいエンジン、プラットフォーム、リリース候補ごとに項目を追加する。古い項目は事実の訂正を除いて編集しない。

## 2026-12-03 — Blackwell 世代の GPU（RTX 5080）での cuPotential

**範囲。** 2026-11-30 の項目で確かめられなかった（yayoi41 のジョブが開始されなかった）Blackwell 世代の GPU で、OpenMM エンジンと cuPotential が動くか。

**環境。** コードは 3f2c186、conda 環境は 2026-11-28 の項目と同じ。PBS ジョブ 35813 は yayoi38、NVIDIA GeForce RTX 5080（SM 12.0）、driver 595.84。

2026-11-28 の RTX 3090 の節と同じ確認：

- エネルギーと力の確認：数値は同じ（cuPotential の ΔE −0.103 kcal/mol、力の相対 RMS 1.2e-3。CUDA mixed は 2.2e-5）。
- 最小化の診断：最小化前の構造で同じ食い違い（−1,882 kJ/mol、予測は −527 kJ/mol）。
- 素の 10 ps NVT：648 ns/日（OpenMM の nonbonded）と 1,258 ns/日（cuPotential）、1.94 倍。
- cuPotential での 1UBQ の全段：99 s で終了コード 0。gate の温度は 304.01 K、ドリフト・電荷・拘束は PASS（frames は短い NVT 段のため想定どおり FAIL）。

### この項目で確かめていないこと

- R615 以降の driver（NVIDIA が GeForce に示す最低版）。
- Blackwell 世代の GPU での長時間計算。

## 2026-12-02 — 電荷のあるリガンド：trypsin＋benzamidinium、3 × 10 ns と PB 法の MM/PBSA

**範囲。** 下の 1UBQ の項目の EPtot の差を受けて、電荷のあるリガンドを持つタンパク質で、OpenMM の非結合力と cuPotential が同じ構造と結合エネルギーを与えるかを調べた。

**系。** ウシ β-trypsin（223 残基、disulfide 6 本）と benzamidinium（+1）、PDB 3PTB。Ca²⁺ と結晶水は除いた。benzamidinium は GAFF2 と ABCG2 電荷（追加の検証はしていない。両条件で同じパラメータを使う）。ff19SB、OPC、10 Å の余白、0.15 M NaCl で 33,609 原子。topology は S–S 結合 6 本を tleap に宣言して 1 回だけ作り、両条件でそのまま使った。disulfide 対応（#3）の `prepare` が作る topology と、S–S の対、原子・結合・角・二面角の数が一致する。

**環境。** コードは 3f2c186、conda 環境は 2026-11-28 の項目と同じ。NVIDIA GeForce RTX 3090、driver 610.57.04。ジョブ 35503（OpenMM の非結合力、yayoi28）、ジョブ 35504 と 35514（cuPotential、yayoi29）。

**手順。** 1UBQ の長時間計算の項目と同じ MD の設定（3 レプリカ × 10 ns、10 ps ごとのフレーム、最初の 1 ns を除く、同じ判定の基準）。MM/PBSA は `method: pb`（mbondi 半径、イオン強度 0.15 M）で、レプリカごとに 90 フレーム（1〜10 ns、100 ps ごと）。

| 観測量 | OpenMM：レプリカ平均 | cuPotential：レプリカ平均 | Δ（cup − omm） | Δ の 2σ | 一致 |
| --- | --- | --- | --- | --- | --- |
| T（K） | 300.56, 300.40, 300.45 | 300.46, 300.59, 300.41 | 0.01 | 0.14 | yes |
| EPtot（kcal/mol） | −104,697.6, −104,737.3, −104,726.2 | −104,728.0, −104,718.4, −104,713.8 | 0.27 | 25.12 | yes |
| 密度（g/cm³） | 1.0447, 1.0450, 1.0449 | 1.0449, 1.0450, 1.0450 | 0.0001 | 0.0002 | yes |
| Cα RMSD（Å） | 0.97, 0.92, 1.11 | 0.93, 1.06, 1.24 | 0.08 | 0.21 | yes |
| リガンドの重原子 RMSD（Å） | 0.81, 0.69, 0.69 | 0.97, 0.70, 0.96 | 0.14 | 0.20 | yes |
| Asp189 CG – amidine C（Å） | 3.92, 3.98, 3.99 | 4.26, 3.99, 3.98 | 0.12 | 0.19 | yes |
| ΔG PB（kcal/mol） | −22.73, −14.88, −17.61 | −12.31, −16.86, −17.41 | 2.88 | 5.62 | yes |

すべての観測量が一致した。benzamidinium は S1 ポケットにとどまり、Asp189 との塩橋（結晶では 3.89 Å）を保った。EPtot と ΔG のレプリカ間のばらつきが大きいので、この系では 1UBQ で見えた大きさの差（EPtot で −12 kcal/mol）は見分けられない。速度は OpenMM 430〜432 ns/日、cuPotential 517〜522 ns/日。

cuPotential の 1 区間（レプリカ 1 の 8 番目の 1 ns 区間、ジョブ 35504）が、開始時に segmentation fault で落ちた。同じ再開 file から流し直すと（ジョブ 35514）最後まで進み、再び落ちることはなかった。

### この項目で確認していないこと

- この系での、約 6 kcal/mol より小さい ΔG の差、約 25 kcal/mol より小さい EPtot の差。
- cuPotential の segmentation fault の引き金。

## 2026-11-30 — cuPotential の EPtot の差：各 6 レプリカと診断（1UBQ）

**範囲。** 下の長時間計算の項目の続き。cuPotential で EPtot が低くなる差が実在するか、どこから来るかを調べた。

**環境。** コードは 3f2c186、conda 環境は 2026-11-28 の項目と同じ。NVIDIA GeForce RTX 3090 で、ジョブ 34762・34793・34794・34796 は yayoi01（driver 595.84）、ジョブ 34758 は yayoi28（driver 610.57.04）。

### 1. 各条件 6 レプリカ（ジョブ 34794、34796）

レプリカ 4〜6 を長時間計算の項目のレプリカ 1〜3 と同じ設定（それぞれ固有の seed）で計算し、1〜3 と合わせた。判定の基準は同じで、n = 6 とした。

| 観測量 | OpenMM：レプリカ平均 | cuPotential：レプリカ平均 | Δ（cup − omm） | Δ の 2σ | 一致 |
| --- | --- | --- | --- | --- | --- |
| T（K） | 300.49, 300.51, 300.34, 300.53, 300.61, 300.48 | 300.51, 300.60, 300.49, 300.45, 300.46, 300.50 | 0.01 | 0.08 | yes |
| EPtot（kcal/mol） | −71,987.9, −71,982.5, −71,991.2, −71,986.3, −71,983.2, −71,979.3 | −71,995.6, −72,000.2, −71,995.8, −71,999.7, −71,992.1, −72,000.0 | −12.15 | 4.37 | **no** |
| 密度（g/cm³） | 1.0264, 1.0262, 1.0262, 1.0260, 1.0263, 1.0260 | 1.0265, 1.0263, 1.0262, 1.0266, 1.0264, 1.0266 | 0.0003 | 0.0002 | **no** |
| Cα RMSD（Å） | 1.53, 1.33, 1.35, 1.24, 1.23, 1.55 | 1.40, 1.23, 1.29, 1.21, 1.61, 1.49 | 0.00 | 0.17 | yes |
| K11 NZ–E34 CD（Å） | 3.73, 3.89, 4.31, 4.73, 4.54, 4.76 | 6.85, 5.24, 4.21, 6.68, 5.04, 3.82 | 0.98 | 1.08 | yes |

cuPotential のどのレプリカも、OpenMM のどのレプリカより EPtot が低いので、差は実在する。差は約 −12 kcal/mol（EPtot の 0.02 %）で、密度は 0.0003 g/cm³ 高い（許容の 0.002 g/cm³ の内）。温度、Cα RMSD、K11–E34 距離は一致した。

### 2. 差の場所（ジョブ 34758、34793）

- 最初の 3 レプリカの本計算の全 5,400 フレームを両方の力で評価した。同じフレームでの差（cup − omm）の平均は OpenMM のフレームで 0.02、cuPotential のフレームで −0.26（SD 2.0 kcal/mol）で、エネルギーとは相関せず、再重み付けではずれは予測されない。OpenMM で評価すると、トラジェクトリ間の差は直接空間の非結合エネルギーにある（−9.2 ± 2.7 kcal/mol。逆空間 +0.4 ± 0.2、結合項 −0.8 ± 2.8）。
- バロスタットの試行（ΔV/V = ±0.1 %）の ΔU は両方の力で同じ（差の平均 0.06、SD 0.37 kcal/mol）。
- cuPotential の力の誤差はほぼ水–水の組にある（RMS 0.044 kcal/mol/Å。タンパク質を含む組は 0.007）。力を一律に強める・弱める偏りはなく（ΔF の F に対する傾き 0 ± 2 × 10⁻⁵）、水を隣の分子へ引き寄せる偏りもない（正味の射影 0.0001 ± 0.0002 kcal/mol/Å）。水分子 1 個を隣の分子から 2.0〜5.0 Å の範囲で動かしても、力の差は誤差の内だった。
- トラジェクトリ間の差をタンパク質–タンパク質、タンパク質–溶媒、溶媒–溶媒のエネルギーに分けると誤差が 14〜31 kcal/mol になり、場所は特定できなかった。

### 3. 同じ大きさの力の誤差を OpenMM で与えた場合（ジョブ 34762）

OpenMM 自身の nonbonded の PME の許容を 1 × 10⁻³ に緩め（力の RMS 誤差 0.034 kcal/mol/Å、cuPotential とほぼ同じ）、3 × 10 ns を計算した。既定の許容と比べて EPtot は 13.1 kcal/mol **高く**、密度は 0.0016 g/cm³ 低かった。この大きさの力の誤差だけでは EPtot は下がらず、ずれの向きは誤差の種類で決まる。

### この項目で確認していないこと

- cuPotential が EPtot を下げる仕組み。
- 表に挙げた以外の性質（水の構造、リガンドの結合自由エネルギーなど）が変わるか。

## 2026-11-30 — リガンド複合体、MM/PBSA、別の driver（T4 lysozyme L99A + ベンゼン、RTX 4080）

**範囲。** 低分子リガンドを含む系での cuPotential、OpenMM のトラジェクトリに対する `mdflow mmpbsa`、595.84 以外の driver での cuPotential。

**環境。** コードは 3f2c186、conda 環境は 2026-11-28 の項目と同じ。PBS ジョブ 34708（OpenMM の nonbonded、yayoi01）と 34709（cuPotential、yayoi09）はどちらも RTX 3090、driver 595.84。ジョブ 34707 は yayoi42、NVIDIA GeForce RTX 4080（SM 8.9）、driver 610.57.04。RTX 5080 のノード（yayoi41）に投入したジョブは開始されず（開始の失敗が 21 回続き PBS が保留にした）、削除したため、Blackwell 世代の GPU は未検証である。

### 1. T4 lysozyme L99A + ベンゼン（PDB 181L）

タンパク質（162 残基）を chain A、ベンゼン（BNZ）を chain B とし、水、Cl⁻、HED は除いた。ベンゼンには環の水素 6 個を外向きの二等分線の方向に付け、GAFF2 と ABCG2 電荷（`antechamber -c abcg2 -nc 0`）で扱い、`parmchk2` は improper を 1 つ追加した。ff19SB、OPC、0.15 M NaCl、31,939 原子、正味の電荷 0。1UBQ の長時間計算の各段を距離の restraint なしで行い、続いて本計算 1 ns（2 セグメント、10 ps ごとにフレーム）と GB の MM/PBSA（`igb` 8、塩濃度 0.15 M、間隔 2 で 50 フレーム、残基ごとの分解）を行った。

| | OpenMM の nonbonded（ジョブ 34708） | cuPotential（ジョブ 34709） |
| --- | --- | --- |
| `mdflow run`（prepare → mmpbsa） | exit 0、807 s | exit 0、775 s |
| 本計算 md1 / md2 の ⟨T⟩（K） | 300.94 / 300.44 | 300.74 / 300.20 |
| 本計算 md1 / md2 の ⟨EPtot⟩（kcal/mol） | −102,582 / −102,590 | −102,578 / −102,565 |
| 本計算 md1 / md2 の密度（g/cm³） | 1.0370 / 1.0383 | 1.0376 / 1.0392 |
| ΔG(GB) ± SEM（kcal/mol） | −16.40 ± 0.20 | −16.25 ± 0.18 |
| ΔE(vdW)（kcal/mol） | −16.11 | −15.99 |
| 本計算の速度（ns/day、出力値） | 395–404 | 480–594 |

リガンドを含む系でも全段が完了し、結合エネルギーの差は 0.15 kcal/mol で、平均の標準誤差を合わせた値の 2 倍（0.54）に収まった。レプリカは各 1 本で、標準誤差は 50 フレームを独立とみなした値である。

### 2. RTX 4080、driver 610.57.04（ジョブ 34707）

2026-11-28 の RTX 3090 の節と同じ確認：

- エネルギーと力の確認：同じ値（cuPotential の ΔE −0.103 kcal/mol、力の相対 RMS 1.2e-3。CUDA mixed は 2.2e-5）。
- 最小化の診断：最小化前の構造で同じ食い違い（予測 −527 に対し −1,882 kJ/mol）。
- 素の 10 ps の NVT：552 ns/day（OpenMM の nonbonded）に対し 1,343 ns/day（cuPotential）、2.43 倍。
- cuPotential での 1UBQ の通し実行：exit 0、128 s。gate の温度 301.91 K、drift、電荷、restraint は PASS（短い NVT 段のため frames は想定どおり FAIL）。

### この項目で確認していない事項

- Blackwell 世代の GPU（RTX 5080）と R615 以降の driver。
- より長い計算や複数レプリカでのリガンド複合体、PB の MM/PBSA、電荷を持つリガンドや柔軟なリガンド。

## 2026-11-30 — 長時間計算：OpenMM の nonbonded と cuPotential の比較（1UBQ、各 3 × 10 ns）

**範囲。** `md.openmm.nonbonded: cupotential` による 10 ns の本計算（production）が、OpenMM 自身の nonbonded 力と同じ平均値を与えるか。計算機に pmemd が無いため、基準には同じエンジンと設定で nonbonded 力だけを替えた計算を用いた。

**環境。** PBS ジョブ 34427（OpenMM の nonbonded）と 34428（cuPotential）は yayoi08、NVIDIA GeForce RTX 3090、ドライバ 595.84 で実行した。ジョブ 34702（一点計算）は yayoi01、RTX 3090 で実行した。コードは 3f2c186、conda 環境は 2026-11-28 の項目と同じ（OpenMM 8.4.0、nv-openmm-plugin 0.3.5、CUDA 混合精度）。

**系。** 前の項目と同じ 1UBQ の系（22,479 原子、OPC 水、拘束段階では `11@NZ`–`34@CD` の restraint）、`replicas: 3`、前と同じ本計算前の段階を経て、レプリカごとに 10 ns の本計算（2 fs × 5,000,000 ステップを 10 セグメントに分割、エネルギーと構造は 10 ps ごとに出力）。2 条件の違いは `md.openmm.nonbonded` のみで、乱数の seed はレプリカと段階ごとに同じ。

### 1. 平均値

各レプリカの最初の 1 ns を捨て、残りの 9 ns を平均した。判定基準は計算の前に決めた。|m_cup − m_omm| < 2 √(se_omm² + se_cup²) のとき 2 条件は一致とする。ここで m は 3 レプリカの平均値の平均、se はその標準誤差である。温度と密度は、それぞれ 0.5 K と 0.002 g/cm³ 未満の差であることも要する。Cα RMSD の基準は本計算の最初の構造である。

| 観測量 | OpenMM：レプリカの平均 | cuPotential：レプリカの平均 | Δ (cup − omm) | Δ の 2σ | 一致 |
| --- | --- | --- | --- | --- | --- |
| T (K) | 300.49, 300.51, 300.34 | 300.51, 300.60, 300.49 | 0.09 | 0.13 | 一致 |
| EPtot (kcal/mol) | −71,987.9, −71,982.5, −71,991.2 | −71,995.6, −72,000.2, −71,995.8 | −9.97 | 5.87 | **不一致** |
| 密度 (g/cm³) | 1.0264, 1.0262, 1.0262 | 1.0265, 1.0263, 1.0262 | 0.0001 | 0.0002 | 一致 |
| Cα RMSD (Å) | 1.53, 1.33, 1.35 | 1.40, 1.23, 1.29 | −0.10 | 0.16 | 一致 |
| K11 NZ–E34 CD (Å) | 3.73, 3.89, 4.31 | 6.85, 5.24, 4.21 | 1.45 | 1.57 | 一致 |

出力された本計算の速度は 504–506 ns/day（OpenMM の nonbonded）と 711–717 ns/day（cuPotential）で、1.41× であった。30 ns の実時間は 1 h 33 min と 1 h 8 min。

### 2. 同じ構造での一点計算（ジョブ 34702）

両条件の全レプリカについて本計算の 100 構造ごとに 1 構造（計 60 構造）を取り、OpenMM の nonbonded 力（混合精度と倍精度）、長距離分散補正を除いた OpenMM の力、cuPotential で評価した。

- EPtot の差（cuPotential − OpenMM 混合精度）：平均 0.19、SD 1.96、範囲 −4.9 から 4.2 kcal/mol。2 つのエネルギー関数の間に系統的なずれは無い。
- 両者とも長距離分散補正を含む（OpenMM から除くとエネルギーは 380 kcal/mol ずれる）。
- OpenMM 倍精度に対する nonbonded 力の RMS 差：OpenMM 混合精度で 0.0002 kcal/mol/Å、cuPotential で 0.043。
- cuPotential の軌跡から取った構造は、どちらの関数で評価しても、OpenMM の軌跡から取った構造より EPtot が約 25 kcal/mol 低い。

したがって、1 節の EPtot の差はエネルギーの計算方法ではなく、各計算がサンプリングした構造に由来する。cuPotential の大きい力の誤差がアンサンブルをずらしたのか、3 レプリカでは分解できないレプリカ間のばらつきの範囲内なのかは決められなかった。

### この項目で確認していない事項

- pmemd とのアンサンブル平均の比較（計算機に無い）。
- EPtot の差を決着させるための、レプリカの追加、より長い計算、より厳しい PME 許容誤差（cuPotential 0.3.x は 5e-4 のみを受け付ける）。
- ユビキチンのより大きな構造変化。10 ns で扱えるのは局所的な揺らぎと熱力学的な平均値のみである。

## 2026-11-28 — CUDA 上の OpenMM エンジンと cuPotential（yayoi、RTX A4000 と RTX 3090）

**範囲。** CUDA プラットフォーム上および `md.openmm.nonbonded: cupotential` での `md.engine: openmm`。OpenMM のプラットフォーム自己テスト、単体テストと一致テスト、平衡化後の 1 構造でのエネルギーと力の比較、各 nonbonded 力での 1UBQ の段階の連鎖。

**環境。** PBS ジョブ 34165、34166、34167（キュー `default`、GPU 1 基、CPU 4 個）は yayoi07：NVIDIA RTX A4000（SM 8.6）、ドライバ 595.84（CUDA 13.2）で実行し、ジョブ 34169 は yayoi08：NVIDIA GeForce RTX 3090（SM 8.6）、ドライバ 595.84 で実行した（5 節）。conda 環境は mdflow の環境を複製し、conda-forge の OpenMM 8.4.0（`cuda-version` 12.6）、AmberTools 26.0、Python 3.12.16 を加えた。`pip install nv-openmm-plugin` で 0.3.5 が入った（CUDA 13.4 のランタイムの wheel を取り込む）。ブランチ `feature/openmm-engine` の c161cd8（ジョブ 34165、34166）と 3f2c186（ジョブ 34167）。

### 1. プラットフォームとテスト

- `python -m openmm.testInstallation`：Reference、CPU、CUDA、OpenCL のすべてで力を計算でき、Reference と CUDA の力の差の中央値は 6.8e-6。
- `tests/test_openmm_engine.py` と `tests/integration/test_openmm_parity.py` は GPU ノードで通る（プラグインが入っているため、プラグイン欠如のテストは skip される）。

### 2. 1 構造でのエネルギーと力（CUDA での本計算の最終構造）

22,479 原子、PME 許容誤差 5e-4 で、Reference プラットフォーム（倍精度）と比較した。

| | ΔE (kcal/mol) | 力の RMS 差 (kcal/mol/Å) | 相対 RMS | 最大 |
| --- | --- | --- | --- | --- |
| CUDA mixed | −0.017 | 8.4e-4 | 2.2e-5 | 0.021 |
| CUDA double | −0.023 | 8.6e-6 | 2.3e-7 | 7.6e-5 |
| cuPotential 0.3.5 (mixed) | −0.103 | 0.044 | 1.2e-3 | 0.157 |

全ポテンシャルエネルギーは −71,861.5 kcal/mol。cuPotential は OpenMM の PME と力で約 1e-3 まで一致し、許容誤差 5e-4 で予想される誤差の範囲内である。

### 3. CUDA での 1UBQ の連鎖

CPU の項目と同じ系と restraint で、段階を長くした。エネルギー最小化 500 + 500、NVT 20 ps + NPT 2 × 20 ps、rest_pr 20 ps（2 セグメント）、pre_pr 2 × 10 ps、本計算 100 ps を 2 セグメント、`ntwx` 1000。

| | 通常の OpenMM（ジョブ 34165） | cuPotential（ジョブ 34167） |
| --- | --- | --- |
| `mdflow run` の実時間 | 118 s (exit 0) | 104 s (exit 0) |
| min2 の最終エネルギー / GMAX | −8.64e4 / 14.5 | −8.85e4 / 6.8（OpenMM の nonbonded、下記参照） |
| c_eq md3 ⟨T⟩ / 密度 | 301.2 K / 1.003 | 299.9 K / 1.005 |
| 本計算 md2 ⟨T⟩ / ⟨EPtot⟩ / 密度 | 299.8 K / −71,940 / 1.023 | 300.5 K / −71,944 / 1.027 |
| 本計算の速度（ns/day、出力値） | 367–371 | 411–453 |

両条件とも、すべての段階が終了し、2 回目の `mdflow run` は全段階を再利用し、gate は温度、ドリフト、電荷、restraint で合格した（20 ps の NVT 段階では予想どおり frames が FAIL）。`mdflow analyze` は 50 構造の本計算の軌跡で完了した。

mdflow の出力処理を含まない素の 10 ps NVT ループ（ジョブ 34166）では、cuPotential は 621 ns/day、OpenMM の nonbonded 力は 426 ns/day であった（1.46×）。連鎖での値は軌跡の書き出しとエネルギーの出力を含む。

### 4. 見つかって修正した問題：cuPotential でのエネルギー最小化

エネルギー最小化にも cuPotential を使うと（ジョブ 34165）、`min1` は L-BFGS 2 反復、GMAX 4,514 kcal/mol/Å で停止し、続く NVT セグメントは `CUDA_ERROR_LAUNCH_FAILED` で落ちた。最小化前の初期構造（E ≈ 3.8e6 kJ/mol）では、力の方向に沿った cuPotential のエネルギー変化は −1,882 kJ/mol で、その力から予測される −527 と食い違う（OpenMM の力では −7,204 と −7,172）。そのため直線探索が失敗する。OpenMM で最小化した構造からの動力学は安定であった。3f2c186 以降、エンジンはエネルギー最小化（`imin=1`）に OpenMM の nonbonded 力を使い、cuPotential は MD のみに使う。`.out` のヘッダにその旨が出る。

### 5. RTX 3090（GeForce）、ジョブ 34169

同じ確認を yayoi08（NVIDIA GeForce RTX 3090、SM 8.6、ドライバ 595.84）、コード 3f2c186 で行った。ただし NVIDIA は GeForce のカードにドライバ R615+ を挙げている。

- エネルギーと力の確認：A4000 と同一の値（cuPotential の ΔE −0.103 kcal/mol、力の相対 RMS 1.2e-3、CUDA 混合精度 2.2e-5）。
- エネルギー最小化の診断：最小化前の構造で同じエネルギーと力の食い違い（−1,882 に対し予測 −527 kJ/mol）があり、ここでも OpenMM の nonbonded 力での最小化が必要である。
- 素の 10 ps NVT：583 ns/day（OpenMM の nonbonded）と 885 ns/day（cuPotential）、1.52×。
- cuPotential での全連鎖：92 s で exit 0。gate の温度 303.6 K、ドリフト、電荷、restraint は PASS。本計算の 2 セグメントで ⟨T⟩ 301.3 / 300.4 K、⟨EPtot⟩ −71,934 / −71,980 kcal/mol、密度 1.025。出力された速度は 557–600 ns/day。

### この項目で確認していない事項

- ほかのドライバ。両カードとも 595.84 で動かしたが、これは NVIDIA が GeForce のカードに示す R615 より古い。ほかのプラグインのリリースでも成り立つかは分からない。
- 長時間計算、pmemd とのアンサンブル平均の比較、OpenMM の軌跡での MM/PBSA。
- OPC の 4 サイト水は cuPotential でエラーなく動き、1 構造で OpenMM のエネルギーと一致した。仮想サイトの扱いはそれ以上確認していない。

## 2026-11-28 — OpenMM エンジン（CPU）、sander との一致

**範囲。** OpenMM の CPU プラットフォームでの `md.engine: openmm`。sander との一点計算と restraint エネルギーの一致、および 1UBQ の例での距離 restraint 付きの全段階の連鎖（再開、gate、本計算の結合、`mdflow analyze` を含む）。

**環境。** macOS 26.5.2、Apple M1。conda-forge の Python 3.12.16、OpenMM 8.4.0（プラットフォーム Reference、CPU、OpenCL）、AmberTools 26.0（sander、tleap、cpptraj）、GROMACS 2026.3、ParmEd 4.3.1、NumPy 2.5.5、SciPy 1.18.1。mdflow 0.2.0.dev0、ブランチ `feature/openmm-engine`。

### 1. 一点計算の一致（`tests/integration/test_openmm_parity.py`）

8 Å の OPC 箱に入れた ACE-ALA3-NME と Na⁺/Cl⁻（2464 原子）、ff19SB、カットオフ 9 Å、拘束なし（no constraints）。位置 restraint（5 kcal/mol/Å²、溶質 42 原子、参照構造を 0.3 Å ずらす）と、上側の線形部、下側の線形部、角度の放物線部に当たるよう選んだ 3 つの NMR restraint。

| 項（kcal/mol） | sander | OpenMM (Reference/CPU) |
| --- | --- | --- |
| RESTRAINT total | 134.8873 | 134.8873 |
| — NMR 距離 (2) | 46.660 | 46.660 (39.3665 + 7.2933) |
| — NMR 角度 | 69.328 | 69.3276 |
| — 位置 | 18.899（差から算出） | 18.9000 (= 42 × 5 × 0.3²) |
| 力場エネルギー (EAMBER) | −5746.7725 | −5747.0539 (PME tol 5e-4); −5747.4976 (1e-5) |

restraint エネルギーは出力された桁まで一致する。力場エネルギーの差は 0.28 kcal/mol（0.005 %）で、sander と OpenMM の PME 設定の違いから予想される範囲内である。テストは restraint に 1e-3 kcal/mol、力場エネルギーに 0.05 % の一致を求める。

### 2. 1UBQ での段階の連鎖（OpenMM、CPU プラットフォーム）

`examples/1ubq_protein/complex.cif`、レプリカ 1、OPC、22,479 原子。restraint は `11@NZ`–`34@CD`（r2 2.5、r3 4.5、r4 8.0 Å、k 2）。段階は意図的に短くした。エネルギー最小化 50 + 50 サイクル、NVT 400 ステップ + NPT 2 × 200、rest_pr 400 ステップを 2 セグメント、pre_pr 2 段 × 200（scale 1.0、0.1）、本計算 1000 ステップを 2 セグメント。`ntwx` 100、seed 1234、この計算では gate を無効にした。

```bash
mdflow run -c system.yaml -w run --to production      # exit 0, 66 s wall
mdflow run -c system.yaml -w run --to production      # every stage "already finished"
mdflow gate -c system.yaml -w run
mdflow analyze -a analysis.yaml -o analysis           # status: complete
```

出力から確認した事項：

- `mdflow status`：minimize、equilibrate、rest_pr、pre_pr、production がすべて true。
- min1（`ibelly`）：溶質の最大変位 0.0 Å、溶媒は最大 2.97 Å。`min_summary.json` は FINAL RESULTS のブロックを読んだ（50 サイクル、maxcyc で停止）。
- NVT の `TEMP0` の昇温 100 → 300 K が適用された（γ = 2 ps⁻¹ で 0.8 ps の間に瞬間温度 96.6 → 185.4 K）。
- restart の時刻は段階とセグメントをまたいで続く（c_eq 1.6 ps → rest_pr 2.4 → pre_pr 3.2 → 本計算 4.2、5.2 ps）。本計算のセグメントの確認（最終 NSTEP、restart の時刻、元の構造の時刻）は通り、結合した `f_pr/md.nc` は 10 構造で cpptraj が読めた。
- pre_pr の段は `rk2` 2 と 0.2 を使った。restraint の記録は restraint ごとに 1 列。gate は `.out`、記録、軌跡を読み取った（0.8 ps の段階では予想どおり温度と構造数が FAIL、ドリフト、電荷、restraint は PASS）。
- `run_record.jsonl` は各セグメントの OpenMM の argv（プラットフォーム、精度、nonbonded、PME 許容誤差）を記録する。
- `mdflow analyze` は OpenMM の本計算の軌跡で RMSD、RMSF、PCA、距離の観測量を計算し終えた。

### 3. sander での同じ連鎖（参照）

`md.engine: sander` とした同一の `system.yaml`（逐次版 sander、同じ CPU）もすべての段階を終えた（exit 0、実時間 338 s、OpenMM CPU は 66 s）。各エンジンが出力した平均値：

| | OpenMM | sander |
| --- | --- | --- |
| min1 / min2 の最終エネルギー（kcal/mol、各 50 サイクル） | −79524 / −83836 | −85703 / −86131 |
| c_eq md3 ⟨T⟩ (K) | 269.7 | 273.5 |
| rest_pr md2 ⟨T⟩ (K) | 293.4 | 295.0 |
| 本計算 md2 ⟨T⟩ (K) / ⟨EPtot⟩ (kcal/mol) | 302.2 / −71461 | 301.1 / −71181 |

計算は数ピコ秒と短く、異なる最小化構造から始まるため、両エンジンが連鎖を最後まで進めることを示すが、アンサンブルの一致は示さない。最小化エネルギーが異なるのは、L-BFGS 50 反復（OpenMM）と最急降下法 25 + 共役勾配法 25 サイクル（sander）で進み方が異なるためで、これ以上は調べていない。

### この項目で確認していない事項

- GPU（CUDA/OpenCL）上の OpenMM、長時間計算、平衡化後の計算での pmemd とのアンサンブル平均（密度、温度、RMSD 分布）の比較。
- cuPotential（`md.openmm.nonbonded: cupotential`）：設定の確認とプラグイン欠如のエラーのみをテストした。NVIDIA は RTX 3090 などの GeForce のカードにドライバ R615+ を求める。
- OpenMM の軌跡での MM/PBSA（1UBQ の例には配位子が無い）。
- 解析の YAML は、タンパク質のみの系でも `substrate_rmsd` のマスクを要する（仮の値 `:70-76&!@H=` を使った）。
