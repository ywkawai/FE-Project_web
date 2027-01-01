---
layout: page
title: ドキュメント
lang: ja
---

{% assign dlsite = "https://www.gfd-dennou.org/member/ykawai/work/SCALE-DG/doc/" %}

{% assign versions = site.data.documents.versions %}


## FE-Project ドキュメント {#fe-project-documents}

### リファレンスマニュアル（英語） {#reference-manual}

Doxygen により生成

{% for ver in versions %}
* [ver. {{ ver }}]({{ dlsite }}/{{ ver }}/)
{% endfor %}

### モデル解説文書（英語） {#description-document}
SCALE-DG の解説文書

{% for ver in versions %}
* [scale_dg_description-{{ ver }}.pdf]({{ dlsite }}/scale_dg_description_v{{ ver }}.pdf)
{% endfor %}

### ユーザーズガイド（英語） {#users-guide}
SCALE-DG のユーザーズガイド

{% for ver in versions %}
* [scale_dg_users_guide_En.v{{ ver }}.pdf]({{ dlsite }}/scale_dg_users_guide_ja_v{{ ver }}.pdf)
{% endfor %}

### インストール手順 {#install-document}
[インストール手順のページ](install.html)をご覧ください。


### 技術支援チャット {#technical-assistance-chat}
SCALE-DG のソースコードと技術資料をもとに作成した技術支援 GPT を試験的に提供しています。\\
回答が常に正しいとは限りませんので、注意してご利用ください。
* [SCALE-DG 技術支援チャット](https://chatgpt.com/g/g-6a28fbfb857081918d922bf39d259ef3-scale-dg-sahoto)
