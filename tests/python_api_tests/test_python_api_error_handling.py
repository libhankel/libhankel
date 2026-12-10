import math
import re

import libhankel
import numpy as np
import pytest

INPUT_X_ARR = np.array([
    15.0, 18.54166667, 22.08333333, 25.625, 29.16666667,
    32.70833333, 36.25, 39.79166667, 43.33333333, 46.875,
    50.41666667, 53.95833333, 57.5, 61.04166667, 64.58333333,
    68.125, 71.66666667, 75.20833333, 78.75, 82.29166667,
    85.83333333, 89.375, 92.91666667, 96.45833333, 100.0,
])

QWE_p_dict = {"max_iters": 250, "eps_rel": 1e-9}

QWE_p_dict_missing_epsrel = {
    "max_iters": 250,
}

QWE_p_dict_missing_max_iters = {"eps_rel": 1e-9}

DE_Ooura_p_dict = {"bessel_zero_idx": 150, "eps_rel": 1e-3}

DE_Ogata_p_dict = {"n_nodes": 250, "f_max": 1e-9}


def sf_poch(a, x):
    return math.gamma(a + x) / math.gamma(a)


def dab(q, params):
    """
    Example Debye-Anderson-Brumberger (DAB) model.
    """
    XI = params[0]
    H = params[1]
    ETA = params[2]

    factor1 = (2 * XI) ** 3
    factor2 = sf_poch(H, 1.5)

    numer = (factor1 * factor2 * ETA) ** 2 * (np.pi**3)
    denom = (1 + (q * XI) ** 2) ** (1.5 + H)

    return numer / denom


@pytest.mark.parametrize(
    "form_factor, x_arr, strategy_name, strategy_p_dict",
    [
        (dab, INPUT_X_ARR, "QWE_Chave", QWE_p_dict),
        (dab, INPUT_X_ARR, "DHT_Key_201", {}),
        ("gdab", INPUT_X_ARR, "QWE_Chave", QWE_p_dict),
        ("gdab", INPUT_X_ARR, "DHT_Key_201", {}),
    ],
)
def test_hankel_transform_returns_error_when_nu_wrong(
    form_factor,
    x_arr,
    strategy_name,
    strategy_p_dict,
):
    """
    Test that the Hankel transform function raises a ValueError
    when nu is wrong, i.e. neither 0 nor 1.
    """
    nu = 2
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_error = "nu needs to be 0 or 1 in order to use the selected strategy"

    with pytest.raises(ValueError, match=expected_error):
        libhankel.hankel_transform(
            nu,
            form_factor,
            x_arr,
            params_gdab,
            strategy_name,
            strategy_p_dict,
        )


@pytest.mark.parametrize(
    "form_factor, x_arr, strategy_name, strategy_p_dict",
    [
        (dab, INPUT_X_ARR, "QWE_Chave", QWE_p_dict_missing_epsrel),
        (dab, INPUT_X_ARR, "QWE_Key", QWE_p_dict_missing_epsrel),
        ("gdab", INPUT_X_ARR, "QWE_Chave", QWE_p_dict_missing_epsrel),
        ("gdab", INPUT_X_ARR, "QWE_Key", QWE_p_dict_missing_epsrel),
    ],
)
def test_hankel_transform_QWE_raises_error_when_eps_rel_missing(
    form_factor,
    x_arr,
    strategy_name,
    strategy_p_dict,
):
    """
    Test that the Hankel transform function raises a ValueError
    when eps_rel is missing from the strategy_params dict, but
    it is required by the strategy.
    """
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_error = "Error: eps_rel must be provided and cannot be zero"

    with pytest.raises(ValueError, match=expected_error):
        libhankel.hankel_transform(
            nu,
            form_factor,
            x_arr,
            params_gdab,
            strategy_name,
            strategy_p_dict,
        )


@pytest.mark.parametrize(
    "form_factor, x_arr, strategy_name, strategy_p_dict",
    [
        (dab, INPUT_X_ARR, "QWE_Chave", QWE_p_dict_missing_max_iters),
        (dab, INPUT_X_ARR, "QWE_Key", QWE_p_dict_missing_max_iters),
        ("gdab", INPUT_X_ARR, "QWE_Chave", QWE_p_dict_missing_max_iters),
        ("gdab", INPUT_X_ARR, "QWE_Key", QWE_p_dict_missing_max_iters),
    ],
)
def test_hankel_transform_QWE_raises_error_when_max_iters_missing(
    form_factor,
    x_arr,
    strategy_name,
    strategy_p_dict,
):
    """
    Test that the Hankel transform function raises a ValueError
    when max_iters is missing from the strategy_params dict, but
    it is required by the strategy.
    """
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_error = "Error: max_iters must be provided and cannot be zero"

    with pytest.raises(ValueError, match=expected_error):
        libhankel.hankel_transform(
            nu,
            form_factor,
            x_arr,
            params_gdab,
            strategy_name,
            strategy_p_dict,
        )


@pytest.mark.parametrize(
    "form_factor, x_arr",
    [
        (dab, INPUT_X_ARR),
        ("gdab", INPUT_X_ARR),
    ],
)
def test_hankel_transform_DE_Ogata_raises_error_when_fmax_missing(
    form_factor,
    x_arr,
):
    """
    Test that the Hankel transform function raises a ValueError
    when f_max is missing from the strategy_params dict, but
    it is required by the strategy.
    """
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_error = "Error: f_max must be provided and cannot be zero"

    with pytest.raises(ValueError, match=expected_error):
        libhankel.hankel_transform(
            nu,
            form_factor,
            x_arr,
            params_gdab,
            "Fixed_DE_Ogata",
            {"n_nodes": 250},
        )


@pytest.mark.parametrize(
    "bad_x_arr",
    [
        np.array([0.0, 15.0, 22.08333333]),
        np.array([15.0, -22.08333333, 29.16666667]),
        np.array([15.0, 22.08333333, np.nan]),
    ],
    ids=["zero", "negative", "nan"],
)
@pytest.mark.parametrize(
    "strategy_name, strategy_p_dict",
    [
        ("DHT_Guptasarma", {}),
        ("DHT_Guptasarma_Fast", {}),
        ("DHT_Key_51", {}),
        ("DHT_Key_101", {}),
        ("DHT_Key_201", {}),
        ("DHT_Anderson_801", {}),
        ("Adaptive_DE_Ooura", DE_Ooura_p_dict),
        ("Fixed_DE_Ogata", DE_Ogata_p_dict),
        ("QWE_Key", QWE_p_dict),
        ("QWE_Chave", QWE_p_dict),
    ],
)
@pytest.mark.parametrize("form_factor", [dab, "gdab"], ids=["callable", "builtin"])
def test_hankel_transform_raises_error_when_x_not_greater_than_zero(
    form_factor,
    strategy_name,
    strategy_p_dict,
    bad_x_arr,
):
    """
    Test that every strategy raises a ValueError when the x array holds a
    value that is not finite and greater than zero. They all place their
    quadrature nodes at some constant divided by x, so such a value would
    otherwise propagate silently as Inf, NaN or a wrong finite number
    instead of failing.
    """
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_error = "Error: x must be finite and greater than zero"

    with pytest.raises(ValueError, match=expected_error):
        libhankel.hankel_transform(
            nu,
            form_factor,
            bad_x_arr,
            params_gdab,
            strategy_name,
            strategy_p_dict,
        )


@pytest.mark.parametrize(
    "strategy_name, strategy_p_dict",
    [
        ("QWE_Chave", {"max_iters": 250, "eps_rel": 1e-9, "n_nodes": 0.01}),
        ("QWE_Chave", {"max_iters": 0.01, "eps_rel": 1e-9}),
        ("Fixed_DE_Ogata", {"n_nodes": 0.01, "f_max": 1e-9}),
        ("Adaptive_DE_Ooura", {"bessel_zero_idx": 0.01, "eps_rel": 1e-3}),
    ],
    ids=["QWE_Chave_n_nodes_float", "QWE_Chave_max_iters_float",
         "Fixed_DE_Ogata_n_nodes_float", "Adaptive_DE_Ooura_bessel_zero_idx_float"],
)
def test_hankel_transform_raises_error_when_int_param_is_non_integer(
    strategy_name,
    strategy_p_dict,
):
    """
    Test that passing a non-integer float for integer parameters raises a ValueError.
    Values like 0.01 must not be silently truncated to 0, which would bypass
    subsequent "must be provided" checks.
    """
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])

    with pytest.raises(ValueError, match="must be a positive integer"):
        libhankel.hankel_transform(
            nu,
            "gdab",
            INPUT_X_ARR,
            params_gdab,
            strategy_name,
            strategy_p_dict,
        )


@pytest.mark.parametrize(
    "form_factor, x_arr",
    [
        (dab, INPUT_X_ARR),
        ("gdab", INPUT_X_ARR),
    ],
)
def test_hankel_transform_warns_and_returns_estimate_when_not_converged(
    form_factor,
    x_arr,
):
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_warning = "QWE did not converge; a best estimate has been returned"

    with pytest.warns(RuntimeWarning, match=expected_warning) as warning_info:
        result = libhankel.hankel_transform(
            nu,
            form_factor,
            x_arr,
            params_gdab,
            "QWE_Chave",
            {"max_iters": 4, "eps_rel": 1e-9},
        )

    assert len(warning_info) == 1
    assert result is not None
    assert len(result) == len(x_arr)


@pytest.mark.parametrize(
    "form_factor, x_arr",
    [
        (dab, INPUT_X_ARR),
        ("gdab", INPUT_X_ARR),
    ],
)
def test_hankel_transform_raises_correct_error_when_invalid_strategy_name(
    form_factor,
    x_arr,
):
    nu = 0
    params_gdab = np.array([10.0, 0.5, 1e-4])
    expected_error = (
        "Error: invalid strategy name, must be one of : 'DHT_Guptasarma', "
        "'DHT_Guptasarma_Fast', 'DHT_Key_51', 'DHT_Key_101', 'DHT_Key_201', "
        "'DHT_Anderson_801', 'Fixed_DE_Ogata', 'Adaptive_DE_Ooura', 'QWE_Chave', "
        "'QWE_Key', 'FFTLog'."
    )

    with pytest.raises(ValueError, match=re.escape(expected_error)):
        libhankel.hankel_transform(
            nu,
            form_factor,
            x_arr,
            params_gdab,
            "DHT_1",
            {"max_iters": 250, "eps_rel": 1e-9},
        )
