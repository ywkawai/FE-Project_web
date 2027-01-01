---
layout: page
title: ダウンロード
lang: ja
---

* [ソースコード](#source-code)
* [ドキュメント](#documents)



## ソースコード {#source-code}

### 最新バージョン {#latest-version}

{% assign dlsite = "https://github.com/ywkawai/FE-Project/archive/refs/tags" %}

{% assign ver = site.data.currentversion.version %}
バージョン: {{ ver }}

* 更新日: {{ site.data.currentversion.update }}
* ソースファイル: [FE-Project-{{ ver }}.tar.gz]({{ dlsite }}/v{{ ver }}.tar.gz)
  * [GitHub リポジトリ](https://github.com/ywkawai/FE-Project/releases/tag/v{{ ver }})

### 旧バージョン {#old-versions}

{% for ver in site.data.oldversions -%}
* [{{ ver.name }}.tar.gz]({{ dlsite }}/{{ ver.name }}.tar.gz){% if ver.oldname %} ({{ ver.oldname }}){% endif %}, {{ ver.date }}
{% endfor %}


### 変更履歴（英語） {#history}

{% include release-history.html %}


## ドキュメント {#documents}
FE-Project のドキュメントは、[ドキュメントのページ]({{ '/ja/documents/' | relative_url }})から入手できます。
