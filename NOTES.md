# FE-Project_web 構造メモ

FE-Project（不連続ガラーキン法 (DGM) のライブラリ FElib と、それを用いた大気モデル SCALE-DG）を紹介する Web サイトのソース。

- 公開 URL: https://ywkawai.github.io/FE-Project_web/
- 本体リポジトリ: https://github.com/ywkawai/FE-Project
- GitHub リモート: `ywkawai/FE-Project_web`（`master` ブランチ）

## 技術スタック

- 公開: GitHub Pages の標準ビルド（master ブランチを "pages build and deployment" が自動ビルド）。
  GitHub 側は `Gemfile` を使わず `github-pages` gem の固定環境（Jekyll 3.10 系）でビルドするため、
  ローカルの `Gemfile` も `github-pages` にして本番と同じ環境で確認できるようにしている。
- プラグイン: `jekyll-feed`、`jekyll-seo-tag`（`<title>`、description、OGP / Twitter card を `{% seo %}` で出力。
  共有時の画像は `_config.yml` の `defaults` で `FE-project_top.png`）。テーマは不使用（レイアウトはすべて自前）
- GitHub Pages は front matter のない `.md` も HTML 化して公開するため、公開したくないファイルは `_config.yml` の `exclude` に追加する
  （`NOTES.md` は除外済み。`exclude` は既定リストを置き換えるので既定分も列挙している）
- Markdown エンジン: kramdown（数式は MathJax v3）
- favicon: SCALE-DG ロゴの記号部分から作成（`assets/images/favicon-32.png`、`favicon-192.png`、iOS 用 `apple-touch-icon.png`）
- Ruby: 3.1.3（`.ruby-version`）
- `_config.yml` の `baseurl: "/FE-Project_web"`、`url: "https://ywkawai.github.io"`
  → 内部リンクは `relative_url` フィルタ、または `site.baseurl` を使う

### ローカルでの確認

```sh
bundle install
bundle exec jekyll serve   # http://localhost:4000/FE-Project_web/
```

`_site/`、`.jekyll-cache/` はビルド生成物（`.gitignore` 済み）。`_config.yml` を変更したときはサーバの再起動が必要。

## ディレクトリ構成

```
.
├── _config.yml          # サイト設定
├── Gemfile / Gemfile.lock
├── index.md             # トップページ（Overview 図、Contributors、Acknowledgements、Google Analytics タグ）
├── _data/               # 更新頻度の高いデータ（YAML）→ 各ページが Liquid で読み込む
│   ├── navis.yml          # ヘッダのナビゲーション項目
│   ├── currentversion.yml # 最新リリースのバージョンと更新日
│   ├── oldversions.yml    # 旧バージョン一覧（Download ページ）
│   ├── history.yml        # リリース履歴（Download ページの History）
│   ├── publications.yml   # 文献リスト（general / papers）
│   ├── i18n.yml           # _includes で使う英語・日本語の文言
│   ├── documents.yml      # Documents ページに載せるバージョン（英日共通）
│   └── gallery.yml        # YouTube 動画 ID、トップの highlights、Gallery 一覧の catalog
├── _layouts/
│   ├── default.html       # head + header + 本文 + footer + MathJax
│   └── page.html          # default にページタイトルを付けたもの（ほぼ全サブページが使用）
├── _includes/
│   ├── head.html / header.html / footer.html
│   ├── home-intro.html    # トップページ上部（ヒーロー、Key features、Simulation highlights、最新リリース）
│   ├── home-cite.html     # トップページの How to cite
│   ├── sim-card.html      # サムネイル付きシミュレーションカード（トップページ、Gallery）
│   ├── pub-card.html      # 論文カード（Publications）
│   ├── bibtex.html / bibtex-script.html  # BibTeX 表示とコピーボタン（script はページに 1 回）
│   ├── license.html       # ライセンス本文（License ページで include）
│   └── mathjax-v3.html
├── css/main.scss          # スタイルの入口。デザイントークン（CSS 変数、ライト/ダーク）を定義
├── _sass/                 # _base（要素の基本）、_layout（ヘッダ・フッタ）、_layout-scale（本文の見出し・動画）、_cards（共通カード）、_home（トップページ）、_syntax-highlighting
├── assets/images/         # 画像
├── ja/                    # 日本語ページ（英語ページと同じパスで配置）
├── license/index.md       # License
├── download/index.md      # Download（ソース tar.gz リンク、旧版、履歴）
├── documents/
│   ├── index.md           # Documents（Doxygen リファレンス、説明書・ユーザーガイド PDF へのリンク）
│   └── install.md         # インストール手順
├── scale-dg/index.md      # SCALE-DG の概要（特徴、力学コア、物理過程）
├── gallery/
│   ├── index.md           # 実験一覧（_data/gallery.yml の catalog から生成。未作成の実験は Coming soon 表示）
│   ├── simple/            # 簡単な例（1D/2D 線形移流、1D 移流拡散）: .f90 / .conf / Makefile / visualize.py 同梱
│   └── regional/          # SCALE-DG 領域実験（暖気泡、山岳波、PBL 乱流、傾圧波）
├── publications/index.md  # 文献一覧（_data/publications.yml からカード形式で生成、年ごとにグループ化）
└── links/index.md         # 関連リンク
```

## デザインの仕組み

- 色・フォント・角丸などは `css/main.scss` の `:root` に CSS 変数（`--c-*`, `--font-*` など）として定義。
  ダークモードは `@media (prefers-color-scheme: dark)` で同じ変数を上書きして OS の設定に追従する。
- 色を追加・変更するときは、各 SCSS に直接色を書かず、この変数を使う。
- ヘッダは上部に固定（sticky）。幅 960px 以下では CSS のみのハンバーガーメニュー（チェックボックス方式、JS なし）。
- 現在のページのナビ項目には `is-active` クラスが付く（`page.url` の先頭一致で判定）。
- ダークモードでは本文中の画像に白背景を敷く（図が白地前提のため）。

## トップページの仕組み

上から「ヒーロー → Key features → Simulation highlights → Latest release」は `_includes/home-intro.html`、
その下の Overview / Contributors は `index.md` 本体、続く How to cite は `_includes/home-cite.html`、最後に Acknowledgements（`index.md`）。

- ヒーローの説明文: `index.md` / `ja/index.md` の front matter `lead:`
- 「Download vX.Y.Z」ボタンと Latest release 欄: `_data/currentversion.yml` と `_data/history.yml` の先頭エントリから自動生成
  （FElib の変更 3 件 + モデルの変更 1 件）。`history.yml` 先頭の `ver` が `currentversion.yml` と一致しないと変更点リストは出ない。
- Key features の文言: `_data/i18n.yml` の `features:`（英日それぞれ）
- Simulation highlights: `_data/gallery.yml` の `highlights:`（`movie:` は同ファイルの動画 ID のキー名）。
  サムネイルは YouTube の `hq720.jpg` を正方形に切り抜いて表示。
- How to cite: `_data/publications.yml` の `general:`。`bibtex:` を書くと BibTeX 表示とコピーボタンが付く。

## 日本語ページの仕組み

SCALE の Web サイトと同じく、`ja/<英語ページと同じパス>` に置き、front matter に `lang: ja` を書く
（例: `documents/install.md` → `ja/documents/install.md`）。`lang` のないページは英語として扱う。

- ヘッダの「日本語 / English」リンクと `hreflang` は、英日両方のページがあるときだけ出力される（`_includes/lang-urls.html`）。
- ヘッダ・フッタ・トップページなど共通部分の文言は `_data/i18n.yml`、ナビの項目名は `navis.yml` の `name_ja`。
- Gallery の文言は `gallery.yml` の `*_ja`。カードは `/ja/` 側にページがあればそこへ、なければ「英語」の印を付けて英語ページへリンクする。
  `planned` を変更したら `planned_ja` も変更する。
- 見出しには英語ページと同じ ID を `{#history}` のように明示する。
- サイト内リンクは `/ja/...` を指定する。画像やソースファイルは複製せず英語側のものを使う。
- ライセンス条文、文献の書誌情報、リリース履歴の各項目は英語のまま。
- 英語ページの本文を変更したら、対応する `ja/` のページも更新する。
- Gallery の各実験ページ（simple 3 件、regional 4 件）は英語版のみとする（日本語版は一覧ページだけ）。

## ナビゲーションの仕組み

`_includes/header.html` が `_data/navis.yml` をループしてリンクを生成する。

- `top: true` → `site.baseurl`
- `path` 指定あり → `/<path>/`
- それ以外 → `/<name を小文字化>/`（例: `Documents` → `/documents/`）

新しいページを追加するときは、ディレクトリ `<name>/index.md`（`layout: page`）を作り、`navis.yml` に項目（`name_ja` も）を追加する。日本語ページは `ja/<name>/index.md` に作る。

## よくある更新作業

| 作業 | 編集するファイル |
|---|---|
| 新バージョンのリリース | `_data/currentversion.yml`（version, update）、前バージョンを `_data/oldversions.yml` の先頭へ追加、`_data/history.yml` の先頭に変更点を追加、`_data/documents.yml` の `versions`（いずれも英日共通） |
| 論文の追加 | `_data/publications.yml`（`general` または `papers`、年の新しい順。`lang: ja` のものは英語リストから除外） |
| 謝辞・貢献者の更新 | `index.md` と `ja/index.md` |
| Gallery の動画差し替え | `_data/gallery.yml`（YouTube 動画 ID） |
| Gallery に実験ページを追加 | ページを作成し、`_data/gallery.yml` の `catalog:` で該当セクションの `planned` から `items` へ移す（title, caption, page, movie。サムネイルが hq720 で取れない動画は `thumb: hqdefault`） |
| フッターの著作権年 | `_includes/footer.html` |

### データ形式の補足

- `history.yml` の各エントリ: `ver`, `prev`, `type`, および `item_felib` / `item_sample` / `item_model` / `item_others`（それぞれ箇条書き）
- Download のリンク先は `https://github.com/ywkawai/FE-Project/archive/refs/tags/` 配下（最新版は `v<ver>.tar.gz`、旧版は `<name>.tar.gz`）
- Documents のリンク先は `https://www.gfd-dennou.org/member/ykawai/work/SCALE-DG/doc/` 配下

## 現状メモ（2026-12 時点）

- 最新版: 1.2.0（2026/09/30）
- Gallery と regional の各ページは "under construction" で、未作成の項目が多い（`rising_warm_bubble` に "Please see XX." などのプレースホルダあり）
- 未追跡ファイル: `.ruby-version`、`FE-Project_web.code-workspace`（`.DS_Store` は `.gitignore` で除外済み）
- ローカルの feature ブランチ: `feature/install_doc`, `feature/sample`, `feature/update_contributors`, `feature/update_desc`（リモートには `feature/gallery` もあり）
