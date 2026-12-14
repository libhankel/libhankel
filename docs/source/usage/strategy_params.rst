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

The struct has five fields, listed below; set only those required by your chosen strategy
and leave the rest at their zero-initialised default.

.. doxygenstruct:: strategy_params
   :project: libhankel
   :members:

