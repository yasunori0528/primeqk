# 構成と今後の予定

最終更新日 : 2026-12-28

## リポジトリ構成

すべて公開リポジトリにする。

| リポジトリ | 内容 |
| :-- | :-- |
| `yasunori0528.github.io` | HP、記事、大会ルール、大会結果のページ、ゲーム、ツール。全作品への入口 |
| `primeqk` | 素数・合成数の計算コア、探索プログラム、Web 用ビルド |
| `hachi_cup` | はち杯の運営アプリと大会データ（`app/data/` が原本） |
| `cpp_library` | 競プロ用ライブラリ |

`primeQK_ranking_tournament` は、必要なルールを HP に移してからアーカイブする。

新しく作るものの置き場所:

- ブラウザだけで動く小さなもの → HP のリポジトリに追加する
- サーバーや専用のビルドが必要なもの、長期で育てるもの → 新しいリポジトリを作り、HP からリンクする

## 開発環境

リポジトリと Claude Code は WSL の `~/GitHub/` に置く。Windows 側の `C:\Git` は移行元で、移行後は編集しない。

- Windows では、スマート アプリ コントロールが自作の `.exe` の実行を止める
- MSVC 標準の OpenMP は 2.0 相当と古い
- Windows の `unsigned long` は 32 ビットなので、GMP の `get_ui()` を使う `bigint_to_int` で上位が切り捨てられる

## 現在の状態

- `cpp_library` の `feature/refac_nakaken` ブランチから、55 コミットの履歴ごと切り出した
- `cpp_library` の未コミットだった変更（GMP を vcpkg で探す、ベンチマークを 10〜80 枚の段階式にする）も取り込んだ
- フォルダを整理し、Windows（MSVC）でビルドが通ることを確認した
- **プログラムの実行は未確認。** WSL（g++）でのビルドも未確認
- `expanded_program/` はビルド対象外で、コンパイルも未確認
- GitHub にはまだ上げていない

## 今後の手順

### 1. 動作確認

- [ ] WSL でビルドする
- [ ] `max_prime_list` に `test/data/max_prime_list.in` を入力し、246 件を期待値と照合する
- [ ] `test_max_prime.cpp` の `SKIP_SMALL_TEST` を 0 にして、総当たりと比較する
- [ ] `max_prime` が最大でない素数を返す可能性を調べる（コードを読んで見つけたもので、再現はしていない）。`max_prime_sequential` の結果を基準にする
- [ ] GitHub に `primeqk` リポジトリを作り、push する

### 2. 合成数の探索

- [ ] `search_composite` を動かすプログラムを `search/` に作る
- [ ] 進捗を定期的に保存し、途中から再開できるようにする
- [ ] 生データと途中経過は `work/`（Git 管理外）、厳選した結果だけを `results/` に置く
- [ ] PC で動かし続ける（スリープと Windows Update の再起動に注意）

### 3. HP

- [ ] Astro などの静的サイトジェネレーターで作り直し、記事を Markdown で書けるようにする
- [ ] 全作品の一覧を 1 つのデータファイルにまとめ、トップページに表示する
- [ ] 大会ルールを Word から Markdown に移す
- [ ] `hachi_cup` の `standings.csv` や `snapshot.json` から大会結果のページを作る
- [ ] 公開済みの `hachicup/hachicup.html` は、同じ URL で見られるようにするか転送する

`hachi_cup` の `app/data/2026-12-05_light` は、15 試合が約 4 分で終わっていて試し入力の可能性がある。結果ページを作る前に確認する。

### 4. Web ツール

- [ ] `core/` を Emscripten で WebAssembly にビルドする（`wasm/`）
- [ ] 素数大富豪の素数判定ツールとして HP で公開する

### 5. cpp_library の整理

- [ ] `library/primeqk`、`document/primeqk`、`library/z_old_lib/pqk` を削除し、README から `primeqk` にリンクする
- [ ] `z_old_lib` の残りと `a.out`、古いブランチを、中身を確認してから整理する
- [ ] 未追跡の `CLAUDE.md` を、残った内容に合わせて直す
