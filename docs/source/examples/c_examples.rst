.. _c-examples:

C examples
===========

The following examples cover common ways to use the hankel_transform function through the :ref:`c-api`:

- :ref:`c-examples-builtin-f`
- :ref:`c-examples-custom-f`
- :ref:`c-examples-tabulated-f`
- :ref:`c-examples-fftlog` — recommended if you are unsure which strategy to use
- :ref:`c-examples-G0` — computing G(0) via :c:func:`hankel_G0`

If you are unsure which strategy to start with, **FFTLog** is a good default: it requires
no strategy parameters (pass a zero-initialised ``strategy_params`` struct), runs in
O(N log N) time across the whole output array, and is typically the most accurate option
for smooth, slowly-varying form factors on a wide dynamic range.

To run the following examples, please install LibHankel following the instructions
in :ref:`quickstart-c`. After that, you might need to refresh the system library cache with:

.. code-block:: bash

    sudo ldconfig

Each example below shows the command to run it, followed by its source code.

If you also run the :ref:`python-examples`, please note that there may be slight differences
in precision with respect to the examples below, but that is expected.


.. _c-examples-builtin-f:

Built-in form factor
---------------------

.. code-block:: bash

    cd libhankel
    gcc examples/c/example_usage_g_dab.c -llibhankel -o example_usage_g_dab -lm
    ./example_usage_g_dab

Text of the example:

.. literalinclude:: ../../../examples/c/example_usage_g_dab.c
   :language: c


.. _c-examples-custom-f:

Custom form factor
-------------------

.. code-block:: bash

    cd libhankel
    gcc examples/c/example_usage_custom_form_factor.c -llibhankel -o example_usage_custom_form_factor -lm
    ./example_usage_custom_form_factor

Text of the example:

.. literalinclude:: ../../../examples/c/example_usage_custom_form_factor.c
   :language: c


.. _c-examples-tabulated-f:

Tabulated form factor
----------------------

The following example transforms a form factor that is known only at a set of
points, by handing the table to :c:func:`tabulated_ff_create`.

The interpolation itself is only half the job. Because the strategies evaluate
the form factor far outside the tabulated range, the high-:math:`q` tail has to
be defined too -- and getting that wrong fails silently rather than loudly.
This example uses a fitted power law; the page :ref:`tabulated-form-factors` explains
the choice.


.. code-block:: bash

    cd libhankel
    gcc examples/c/example_usage_tabulated_form_factor.c -llibhankel -o example_usage_tabulated_form_factor -lm
    ./example_usage_tabulated_form_factor

Text of the example:

.. literalinclude:: ../../../examples/c/example_usage_tabulated_form_factor.c
   :language: c


.. _c-examples-fftlog:

FFTLog
------

The following example runs the same ``g_dab`` form factor through the FFTLog strategy.
Unlike the adaptive strategies, FFTLog requires no convergence parameters — pass a
zero-initialised ``strategy_params`` struct and the library handles everything. It is also
faster (O(N log N) across all output points) and typically more accurate for smooth form
factors, making it the recommended starting point for most use cases.

.. code-block:: bash

    cd libhankel
    gcc examples/c/example_usage_fftlog.c -llibhankel -o example_usage_fftlog -lm
    ./example_usage_fftlog

Text of the example:

.. literalinclude:: ../../../examples/c/example_usage_fftlog.c
   :language: c


.. _c-examples-G0:

hankel_G0
---------

The following example computes G(0), the Hankel transform evaluated at r = 0,
using the :c:func:`hankel_G0` function with the built-in ``g_dab`` form factor.

.. code-block:: bash

    cd libhankel
    gcc examples/c/example_usage_G0.c -llibhankel -o example_usage_G0 -lm
    ./example_usage_G0

Text of the example:

.. literalinclude:: ../../../examples/c/example_usage_G0.c
   :language: c
