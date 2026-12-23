# ドキュメント

[English](index.md) | 日本語

ワークフローの図、インストール、最初の実行は [README](../README.ja.md) を参照してください。

| ページ | 内容 |
|---|---|
| [パイプラインの実行](running.ja.md) | ステージと出力ディレクトリ、平衡化の判定（gate）、再開、実行の監視 |
| [設定](configuration.ja.md) | 最小限の `system.yaml`、水モデル、入力構造、拘束、平衡化の設定、デフォルト値 |
| [別のツールで構築した系](imported_systems.ja.md) | `input.parm7` と `input.rst7`、開始するステージ、速度の扱い |
| [エンジンと AMBER のビルド](engines.ja.md) | pmemd と sander、OpenMM と cuPotential、MPI 版の AmberTools、AMBER のバージョン、エンジンの選択 |
| [HPC への投入](hpc.ja.md) | サイトプロファイル、`mdflow submit` |
| [トラジェクトリ解析と報告書](analysis.ja.md) | `analysis.yaml`、`mdflow analyze`、`mdflow sample`、`mdflow report` |
| [対象と既知の制限](scope_and_limits.ja.md) | 対応する力場、別の構成の選択肢、実行の停止や意図しない挙動につながる点 |
| [agent skill と MCP](agents.ja.md) | MCP サーバ、skill の `md-flow` と `mdflow-parameters` |
| [検証の範囲](../benchmark.ja.md) | リリース時の検証に使った系、モデル、テスト |
| [検証記録](validation.ja.md) | 検証に使ったエンジン、プラットフォーム、バージョンと、その結果 |
| [サンプル](../examples/) | `1ubq_protein/`（インストール確認）、`trypsin_benzamidine/`（タンパク質–リガンド系のワークフロー） |
