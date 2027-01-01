---
layout: page
title: FE-Project の文献
lang: ja
---

{% comment %} Data: _data/publications.yml (entries with lang: ja are also shown here) {% endcomment %}

## 主要文献 {#general-references}

{{ site.data.i18n.ja.cite_request }}

<ul class="pub-list">
{% for paper in site.data.publications.general %}
  <li>{% include pub-card.html paper=paper %}</li>
{% endfor %}
</ul>

## 文献一覧 {#publications}

{% include pub-list.html papers=site.data.publications.papers %}

{% include bibtex-script.html %}
