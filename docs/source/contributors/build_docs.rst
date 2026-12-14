
.. _build-docs:

Building the docs locally
==========================

Official docs are published at `libhankel.github.io <https://libhankel.github.io/libhankel/index.html>`_
from the ``main`` branch and re-deployed automatically on merge. When working on a dev branch,
build the docs locally to check changes.

To build the docs locally, from the repository root:

.. code-block:: bash

   pip install -e .[docs]
   doxygen Doxyfile
   cd docs
   make html

