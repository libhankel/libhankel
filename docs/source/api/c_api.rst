.. _c-api:

C API
===========

This page contains explanations of the main functions / structs
a user might need, when using the library from C.

Please refer to the :ref:`c-examples` for details on how to use the
hankel transform with either a built-in form factor, a custom input function 
or a tabulated form factor.

.. warning::

   libhankel has not been audited for concurrent use.  Do not call any
   libhankel function from multiple threads simultaneously.

.. _strategy_params_c_api:

Strategy parameters
------------------
.. doxygenstruct:: strategy_params
   :members:


.. _hankel_transform_c_api:

Hankel transform function
---------------------------

.. doxygenfunction:: hankel_transform


.. _hankel_G0_c_api:

G(0) function
---------------------------

.. doxygenfunction:: hankel_G0


.. _form_factors_c_api:

Form factors
----------------------
.. doxygentypedef:: form_factor_f
.. doxygenstruct:: form_factor_ctx
   :members:
.. doxygenfunction:: form_factor_g_dab
.. doxygenfunction:: form_factor_sphere
.. doxygenfunction:: form_factor_broad_peak


.. _tabulated_ff_c_api:

Tabulated form factors
----------------------------

These are form factors defined by data / a table of points rather than by a formula, 
ready to hand to :ref:`hankel_transform <hankel_transform_c_api>`. 
A tabulated form factor combines an interpolator of your choice with the rules 
for what happens outside the data range,
which needs to be accurate: the strategies sample over tens of
decades in :math:`q`, so every call goes outside the tabulated range.

:c:func:`tabulated_ff_eval` has the signature of a :c:type:`form_factor_f`,
and a handle is its own context, so it is passed straight through as the
``f_ctx`` argument with no adapter to write:

.. code-block:: c

    tabulated_ff_t *ff = NULL;
    int status = tabulated_ff_create(q, f, n, TABULATED_INTERP_CUBIC, TABULATED_TAIL_POWER_LAW, 0.0, &ff);
    if (status != 0) { /* see the status codes page */ }

    strategy_params params = {.max_iters = 250, .eps_rel = 1e-9};
    status = hankel_transform(0, tabulated_ff_eval, x, n_x, ff, result, "QWE_Key", params);

    tabulated_ff_destroy(ff);

As can be seen from the example, :c:func:`tabulated_ff_create` must be called first to build the handle;
:c:func:`tabulated_ff_eval` and :c:func:`tabulated_ff_destroy` both take that handle as their argument.

Passing ``0.0`` to :c:func:`tabulated_ff_create` as the exponent argument, as done in the example above, 
instructs the library to estimate the exponent from the data. See
:ref:`tabulated-form-factors` for how to choose the interpolator and tail, and
:ref:`c-examples-tabulated-f` for a complete example.

.. doxygenenum:: tabulated_interp_type_t
.. doxygenenum:: tabulated_tail_t
.. doxygentypedef:: tabulated_ff_t
.. doxygenfunction:: tabulated_ff_create
.. doxygenfunction:: tabulated_ff_eval
.. doxygenfunction:: tabulated_ff_destroy
