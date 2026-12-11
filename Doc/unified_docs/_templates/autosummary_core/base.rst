{% if referencefile %}
.. include:: {{ referencefile }}
{% endif %}

{{ objname }}
{{ underline }}

.. py:currentmodule:: {{ module }}

.. auto{{ objtype }}:: {{ objname }}
