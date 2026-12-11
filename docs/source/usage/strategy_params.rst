.. _strategy-parameters:

Strategy Parameters
================================

The function ``hankel_transform`` takes both a ``strategy_name`` and a ``strategy_params`` argument.
``strategy_params`` is a dict (Python) or struct (C) holding the parameters required by
the chosen strategy. Strategies marked N/A in the table below require no parameters —
pass an empty dict or struct.


.. table:: Parameters needed by each strategy.

    +----------------------+--------------------------------------------+----------------------+
    | Strategy Name        | Field names needed in ``strategy_params``  | Index (as in SASfit) |
    +======================+============================================+======================+
    | Adaptive_DE_Ooura    | ``bessel_zero_idx``, ``eps_rel``           | 0                    |
    +----------------------+--------------------------------------------+----------------------+
    | Fixed_DE_Ogata       | ``n_nodes``, ``f_max``                     | 1                    |
    +----------------------+--------------------------------------------+----------------------+
    | all ``DHT_*``        | N/A                                        | 6 to 11              |
    | filters              |                                            |                      |
    +----------------------+--------------------------------------------+----------------------+
    | QWE_Key              | ``max_iters``, ``eps_rel``                 | 12                   |
    +----------------------+--------------------------------------------+----------------------+
    | QWE_Chave            | ``max_iters``, ``eps_rel``                 | 13                   |
    +----------------------+--------------------------------------------+----------------------+
    | FFTLog               | N/A                                        | 16                   |
    +----------------------+--------------------------------------------+----------------------+

See :ref:`strategy-selection` for the full list of ``DHT_*`` filter names.

The dict/struct has three separate fields; set only the one that matches the strategy you
are calling (leave the others unset).

Here is an explanation of each parameter:

.. doxygenstruct:: strategy_params
   :project: libhankel
   :members:


For the ``DHT_*`` filters and ``FFTLog``, you may supply an empty struct in C (or an empty dict
in Python) for ``strategy_params`` — they require no parameters at all.

``Fixed_DE_Ogata`` does require ``n_nodes`` and ``f_max``, but does not use ``eps_rel``.

Setting ``eps_rel`` for any of these three strategy families (``DHT_*``, ``Fixed_DE_Ogata``,
``FFTLog``) will produce a warning on ``stderr``, since ``eps_rel`` is only meaningful for the
adaptive strategies (``Adaptive_DE_Ooura``, ``QWE_Key``, ``QWE_Chave``).
