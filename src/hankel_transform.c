#include "libhankel.h"
#include <stddef.h>
#include <stdio.h>
#include <string.h>


int validate_eps_rel(strategy_params strategy_params) {
    if (strategy_params.eps_rel == 0) {
        fprintf(stderr, "Error: eps_rel must be provided and cannot be zero\n");
        return -9;
    }
    return 0;
}

static void warn_unused_params(strategy_params sp, const char *strategy_name) {
    int uses_bessel_zero_idx = strcmp(strategy_name, "Adaptive_DE_Ooura") == 0;
    int uses_n_nodes         = strcmp(strategy_name, "Fixed_DE_Ogata") == 0;
    int uses_max_iters       = strcmp(strategy_name, "QWE_Key") == 0 ||
                               strcmp(strategy_name, "QWE_Chave") == 0;
    int uses_eps_rel         = strcmp(strategy_name, "Adaptive_DE_Ooura") == 0 ||
                               strcmp(strategy_name, "QWE_Key") == 0 ||
                               strcmp(strategy_name, "QWE_Chave") == 0;
    int uses_f_max           = strcmp(strategy_name, "Fixed_DE_Ogata") == 0;

    if (!uses_bessel_zero_idx && sp.bessel_zero_idx != 0) {
        fprintf(stderr, "Warning: bessel_zero_idx is set but has no effect for strategy '%s'.\n",
                strategy_name);
    }
    if (!uses_n_nodes && sp.n_nodes != 0) {
        fprintf(stderr, "Warning: n_nodes is set but has no effect for strategy '%s'.\n",
                strategy_name);
    }
    if (!uses_max_iters && sp.max_iters != 0) {
        fprintf(stderr, "Warning: max_iters is set but has no effect for strategy '%s'.\n",
                strategy_name);
    }
    if (!uses_eps_rel && sp.eps_rel != 0.0) {
        fprintf(stderr, "Warning: eps_rel is set but has no effect for strategy '%s'.\n",
                strategy_name);
    }
    if (!uses_f_max && sp.f_max != 0.0) {
        fprintf(stderr, "Warning: f_max is set but has no effect for strategy '%s'.\n",
                strategy_name);
    }
}

int validate_f_max(strategy_params strategy_params) {
    if (strategy_params.f_max == 0) {
        fprintf(stderr, "Error: f_max must be provided and cannot be zero\n");
        return -10;
    }
    return 0;
}

/* ------------------------------------------------------------------------- *
 * Strategy names
 *
 * A name is FAMILY[_Author][_ntaps], optionally prefixed with Fixed_ or
 * Adaptive_ where the family alone does not settle how the nodes are chosen:
 *
 *   DHT_*   digital linear filters - always fixed-node, named after the published
 *           filter they implement ("DHT_Key_101" is Key's 101-point filter, not a
 *           refinement of "DHT_Key_51"; the three authors are independent designs
 *           and accuracy is NOT monotonic in the tap count).  The Guptasarma pair
 *           carries no tap count because theirs depends on the order: 120 taps for
 *           J0 but 140 for J1 (61 / 47 for the fast variant).
 *   QWE_*   quadrature with extrapolation - always adaptive.
 *   *_DE_*  double-exponential.  This family contains BOTH a fixed-node method
 *           (Fixed_DE_Ogata) and an adaptive one (Adaptive_DE_Ooura), and that
 *           distinction governs how the strategy can be used, so here - and only
 *           here - the qualifier leads the name.
 * ------------------------------------------------------------------------- */

/* The names accepted by hankel_transform() live in libhankel.h as
 * LIBHANKEL_ALL_STRATEGIES, so the error message below and the Python one in
 * py_interface.c are built from a single literal and cannot drift apart. */

/* Map a DHT strategy name to the internal filter index used by
 * hankel_transform_DHT().  These indices are the ones SASfit
 * uses.  Returns 0 if the name is not a DHT strategy. */
static int dht_strategy_index(const char *strategy_name) {
    if (strcmp(strategy_name, "DHT_Guptasarma") == 0) {
        return 6;
    }
    if (strcmp(strategy_name, "DHT_Guptasarma_Fast") == 0) {
        return 7;
    }
    if (strcmp(strategy_name, "DHT_Key_51") == 0) {
        return 8;
    }
    if (strcmp(strategy_name, "DHT_Key_101") == 0) {
        return 9;
    }
    if (strcmp(strategy_name, "DHT_Key_201") == 0) {
        return 10;
    }
    if (strcmp(strategy_name, "DHT_Anderson_801") == 0) {
        return 11;
    }
    return 0;
}

/**
 * @brief Computes Hankel transform using the method specified by the user.
 *        @p strategy_name can be any of
 *        `"DHT_Guptasarma"`, `"DHT_Guptasarma_Fast"`, `"DHT_Key_51"`, `"DHT_Key_101"`,
 *        `"DHT_Key_201"`, `"DHT_Anderson_801"`, `"Fixed_DE_Ogata"`, `"Adaptive_DE_Ooura"`,
 *        `"QWE_Chave"`, `"QWE_Key"`, `"FFTLog"`.
 *        The digital filters are named after the filter they implement —
 *        the three authors are independent designs, and accuracy is not
 *        monotonic in the tap count.
 *
 * @warning Thread safety: libhankel has not been audited for concurrent use.
 *          Do not call any libhankel function from multiple threads simultaneously.
 *
 * @note To evaluate the transform at r = 0, use @ref hankel_G0 instead.
 *       Passing x = 0 to this function is not supported and will return an error.
 *
 * @param nu               order of bessel function - must be 0 or 1
 * @param f                pointer to function to transform (see @ref form_factor_f).
 * @param x                pointer to array of x at which to compute the transform
 * @param len_x            number of entries in @p x and @p output
 * @param f_ctx            pointer to struct containing inputs for f
 * @param output           pointer to array containing output from transform
 * @param strategy_name    str corresponding to the strategy name
 * @param strategy_params  struct containing params for the specific strategy.
 *                         See @ref strategy_params for all elements this struct
 *                         can contain and the page
 *                         <a href="../usage/strategy_params.html">Strategy Parameters</a>
 *                         to check the params required by each strategy.
 *
 * @return 0 on success, or a negative status code (see the
 *         <a href="../usage/status_codes.html">Status Codes</a> page). Every
 *         entry of @p x must be finite and greater than zero.
 */
int hankel_transform(int nu, form_factor_f f, double *x, size_t len_x, void *f_ctx, double *output,
                     const char *strategy_name, strategy_params strategy_params) {
    int status;

    if (!(nu == 0 || nu == 1)) {
        fprintf(stderr, "nu needs to be 0 or 1 in order to use the selected strategy\n");
        return -1;
    }

    const int dht_index = dht_strategy_index(strategy_name);
    if (dht_index != 0) {
        warn_unused_params(strategy_params, strategy_name);
        for (size_t j = 0; j < len_x; j++) {
            status = hankel_transform_DHT(nu, f, x[j], f_ctx, &output[j], dht_index);
            if (status != 0) {
                return status;
            }
        }
        return 0;
    }

    if (strcmp(strategy_name, "Adaptive_DE_Ooura") == 0) {

        warn_unused_params(strategy_params, strategy_name);
        if (strategy_params.bessel_zero_idx == 0) {
            fprintf(stderr, "Error: bessel_zero_idx must be provided and cannot be zero\n");
            return -8;
        }
        status = validate_eps_rel(strategy_params);
        if (status != 0) {
            return status;
        }

        /* Whole array in one call: the node tables depend only on eps_rel, so
         * they are built once instead of once per point. */
        status = hankel_transform_DE_Ooura(nu, f, x, len_x, f_ctx, output,
                                           strategy_params.bessel_zero_idx,
                                           strategy_params.eps_rel);
        if (status != 0) {
            return status;
        }

    } else if (strcmp(strategy_name, "Fixed_DE_Ogata") == 0) {
        warn_unused_params(strategy_params, strategy_name);
        if (strategy_params.n_nodes == 0) {
            fprintf(stderr, "Error: n_nodes must be provided and cannot be zero\n");
            return -15;
        }
        status = validate_f_max(strategy_params);
        if (status != 0) {
            return status;
        }

        /* Whole array in one call: the node table depends only on nu and
         * f_max, so it is built once instead of once per point. */
        status = hankel_transform_DE_Ogata(nu, f, x, len_x, f_ctx, output,
                                           strategy_params.n_nodes,
                                           strategy_params.f_max);
        if (status != 0) {
            return status;
        }

    } else if (strcmp(strategy_name, "QWE_Chave") == 0) {

        warn_unused_params(strategy_params, strategy_name);
        if (strategy_params.max_iters == 0) {
            fprintf(stderr, "Error: max_iters must be provided and cannot be zero\n");
            return -16;
        }
        status = validate_eps_rel(strategy_params);
        if (status != 0) {
            return status;
        }

        for (size_t j = 0; j < len_x; j++) {
            status = hankel_transform_QWE_Chave(nu, f, x[j], f_ctx, &output[j],
                                                strategy_params.max_iters, strategy_params.eps_rel);

            if (status != 0) {
                return status;
            }
        }

    } else if (strcmp(strategy_name, "QWE_Key") == 0) {

        warn_unused_params(strategy_params, strategy_name);
        if (strategy_params.max_iters < 4) {
            fprintf(stderr, "Error: max_iters must be provided and must be at least 4 for QWE_Key\n");
            return -16;
        }
        status = validate_eps_rel(strategy_params);
        if (status != 0) {
            return status;
        }

        for (size_t j = 0; j < len_x; j++) {
            status = hankel_transform_QWE_Key(nu, f, x[j], f_ctx, &output[j],
                                              strategy_params.max_iters, strategy_params.eps_rel);

            if (status != 0) {
                return status;
            }
        }

    } else if (strcmp(strategy_name, "FFTLog") == 0) {
        warn_unused_params(strategy_params, strategy_name);
        status = hankel_transform_fftlog(nu, f, x, len_x, f_ctx, output);
        if (status != 0) {
            return status;
        }

    } else {
        fprintf(stderr, "Invalid strategy name '%s', must be one of : %s.\n", strategy_name,
                LIBHANKEL_ALL_STRATEGIES);
        return -11;
    }

    return 0;
}
