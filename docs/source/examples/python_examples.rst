
.. _python-examples:

Python examples
================

The following examples cover common ways to use the hankel_transform function through the :ref:`python-api`:

- :ref:`python-examples-builtin-f` — built-in form factor
- :ref:`python-examples-custom-f` — custom form factor
- :ref:`python-examples-tabulated-ff` — tabulated form factor
- :ref:`python-examples-fftlog` — FFTLog strategy
- :ref:`python-examples-G0` — computing G(0) via hankel_G0

If you are unsure which strategy to start with, **FFTLog** is a good default: it requires
no strategy parameters (just pass an empty dict), runs in O(N log N) time across the whole
output array, and is typically the most accurate option for smooth, slowly-varying form
factors on a wide dynamic range. Please check the :ref:`python-examples-fftlog`.
The adaptive strategies (``QWE_*``, ``Adaptive_DE_Ooura``)
are better when the form factor is complex or oscillatory and you need fine control over
the convergence tolerance.

In order to run these examples, please install LibHankel through
the instructions at :ref:`quickstart-python`.

Each example below shows the command to run it, followed by its source code.

If you also run the :ref:`c-examples`, please note that there may be slight differences
in precision with respect to the examples below, but that is expected.


.. _python-examples-builtin-f:

Built-in form factor
---------------------

.. code-block:: bash

   cd libhankel
   python examples/python/example_usage_g_dab.py

Text of the example:

.. literalinclude:: ../../../examples/python/example_usage_g_dab.py
   :language: python



.. _python-examples-custom-f:

Custom form factor
--------------------------------

.. code-block:: bash

   cd libhankel
   python examples/python/example_usage_custom_form_factor.py

Text of the example:

.. literalinclude:: ../../../examples/python/example_usage_custom_form_factor.py
   :language: python


.. _python-examples-tabulated-ff:

Tabulated form factor
------------------------------------

The form factor values are provided as arrays of q and f values rather than as an analytic function.

.. code-block:: bash

   cd libhankel
   python examples/python/example_usage_tabulated_ff.py

Text of the example:

.. literalinclude:: ../../../examples/python/example_usage_tabulated_ff.py
   :language: python


.. _python-examples-fftlog:

FFTLog
------

The following example runs the built-in ``gdab`` form factor through the FFTLog strategy.
Unlike the adaptive strategies, FFTLog requires no convergence parameters — pass an empty
dict ``{}`` and the library handles everything. It is also faster (O(N log N) across all
output points rather than per-point quadrature) and typically more accurate for smooth form
factors, making it the recommended starting point for most use cases.

.. code-block:: bash

   cd libhankel
   python examples/python/example_usage_fftlog.py

Text of the example:

.. literalinclude:: ../../../examples/python/example_usage_fftlog.py
   :language: python


.. _python-examples-G0:

hankel_G0
---------

The following example computes G(0), the Hankel transform evaluated at r = 0,
using the hankel_G0 function.

.. code-block:: bash

   cd libhankel
   python examples/python/example_usage_G0.py

Text of the example:

.. literalinclude:: ../../../examples/python/example_usage_G0.py
   :language: python
