# agent skill と MCP

[English](agents.md) | 日本語

## MCP

オプションの `mcp` extra をインストールし（`pip install -e '.[mcp]'`）、stdio サーバを Claude Code に登録します。

```bash
claude mcp add mdflow -- mdflow-mcp
```

これで Claude Code から `prepare`、`run`、`render_submit_script`、`status`、および各ステージのツールを呼び出すことができます。ツール一覧と入力スキーマは [`skills/mdflow/mcp_usage.md`](../skills/mdflow/mcp_usage.md) を参照してください。

## skill

`skills/` には `mdflow` と、それを補完する `mdflow-parameters` の 2 つの skill があります。同じ Markdown 資料を Claude Code、Codex、Antigravity で共通して利用することができます。パラメータの参照を解決できるよう、2 つの skill は一緒に配置してください。

Claude Code では、skill をコピーするか、このリポジトリをローカルプラグインとして読み込みます。

```bash
cp -r skills/* ~/.claude/skills/
claude --plugin-dir /absolute/path/to/mdflow
```

Codex では、2 つの skill を `~/.agents/skills/` にコピーするか、対応するプラグイン読み込み機能でリポジトリの `.codex-plugin/plugin.json` を取り込みます。

Antigravity 用には、マニフェスト、skill、ライセンスを配布用ディレクトリにまとめます。リポジトリのルートで次のコマンドを実行し、配布用ディレクトリを厳格モードで検証します。

```bash
plugin_dir=$(mktemp -d)
cp -R .antigravity-plugin skills LICENSE "$plugin_dir/"
agy plugin validate --strict "$plugin_dir"
```

`skills/mdflow/` に含まれるファイル：

| ファイル | 内容 |
| --- | --- |
| `SKILL.md` | 対象範囲、科学的な選択、実行、結果の解釈 |
| `prepare_system.md` | a_top：tleap + gmx、入力要件、別のツールで構築した系 |
| `forcefield_setup.md` | デフォルトの GAFF2 + ABCG2／オプションの RESP と AM1-BCC／HF–ESP バックエンドの要件／コミュニティの準備用データベース |
| `run_md.md` | b_min〜f_pr、rest_pr / pre_pr、レプリカ、再開、GPU の事前確認、検証 |
| `engines.md` | pmemd、sander、OpenMM、cuPotential：各エンジンの実行対象、入力の対応、相違点、要件 |
| `distance_restraints.md` | NMR 形式 `disang.rst` の生成、角度拘束 |
| `restraint_recipes.md` | 反応の型ごとの拘束対象。NAC の基準は拘束の目標値ではない |
| `run_mmpbsa.md` | GB または PB／分解／除去マスク |
| `pitfalls.md` | ビルド、拘束、監査、cpptraj 解析での症状 → 原因 → 対処 |
| `mcp_usage.md` | MCP サーバのインストールとツール一覧 |
| `analysis.md` | RMSD/RMSF/PCA/NAC、追加の測定項目、RMSD クラスタリング、NAC 統計、同時分布、誤差の見積もり、元フレームの採取、来歴、報告書 |
| `methods_and_defaults.md` | モデルの一次文献、デフォルト値とその根拠 |
| `assets/report-template.md` | 方法、結果、解釈、限界を記述するための編集可能なテンプレート |
| `assets/report-template.html` | 生成される報告書と同じレイアウト、文字組み、表、ライト／ダーク配色を備えた単体の報告書テンプレート |

## 非標準のパラメータ

`skills/mdflow-parameters/` には、tleap に未登録のリガンド、補因子、修飾残基を扱うための手順が用意されています。

| ファイル | 内容 |
| --- | --- |
| `SKILL.md` | パラメータの出所の完全な記録、組み合わせたモデルの整合性、手順、前提ツール |
| `references/single_provenance.md` | GAFF2 の網羅範囲の確認、公開済みのパラメータ一式、捏造されたパラメータ一式の見分け方 |
| `references/seed.md` | プロトン化状態、配座、立体化学 |
| `references/geometry.md` | UMA + xTB ALPB による構造最適化、電子温度に起因する失敗 |
| `references/charges.md` | HF/6-31G(d) の Merz-Kollman ESP、2 段階の多配座 RESP |
| `references/bonded_terms.md` | ヘシアン射影による結合項、不足している項の補完 |
| `references/validation.md` | 配置したファイルの確認、候補パラメータ一式の比較、記録すべき項目 |
| `references/pitfalls.md` | 症状 → 原因 → 対処 |
