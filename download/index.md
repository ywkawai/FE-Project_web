---
layout: page
title: Download
---

* [Source code](#source-code)
* [Documents](#documents)



## Source code

### Latest version

{% assign dlsite = "https://github.com/ywkawai/FE-Project/archive/refs/tags" %}

{% assign ver = site.data.currentversion.version %}
Version : {{ ver }}

* update: {{ site.data.currentversion.update }}
* source file: [FE-Project-{{ ver }}.tar.gz]({{ dlsite }}/v{{ ver }}.tar.gz)
  * [GitHub repository](https://github.com/ywkawai/FE-Project/releases/tag/v{{ site.data.currentversion.version }})

### Old versions

{% for ver in site.data.oldversions -%}
* [{{ ver.name }}.tar.gz]({{ dlsite }}/{{ ver.name }}.tar.gz){% if ver.oldname %} ({{ ver.oldname }}){% endif %}, {{ ver.date }}
{% endfor %}


### History

{% include release-history.html %}


## Documents
The documents for FE-Project are available at <a href="{{ '/documents/' | relative_url }}">FE-Project Document page</a>


