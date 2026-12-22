"""Shared pieces of the species-set budgets (soot_utilities/class_flux.py, ropa_by_class.py).

A set of species weighed by g_i (MW, carbon, volume, 1, ... zero outside the set) changes, through reaction r, by
d_r * q_r with d_r = sum_i nu_ir g_i (nu = products - reactants, q_r the net rate). Every budget of such a set is
then the rate matrix of the reactions with d_r != 0 times d, averaged or integrated over a window of the abscissa.
"""

import numpy as np

from .reaction_classes_utilities.reaction_classes_groups import ReadReactionsGroups


def stoichiometric_matrices(km):
    """(R, P): reactant and product stoichiometric matrices of the kinetic map `km`, CSR (reactions x species).
    Fetching them from C++ is the slow part: get them once and pass them around."""
    return km.stoichiometricMatrixReactants().tocsr(), km.stoichiometricMatrixProducts().tocsr()


def stoichiometric_weights(nu, g):
    """d_r = sum_i nu_ir * g_i for every reaction (nu = P - R, net stoichiometric matrix; g: one weight per
    species). Subtracting the coefficients before the product keeps d exact for reactions whose reactant and
    product sides nearly cancel (e.g. BIN growth)."""
    return np.asarray(nu @ np.asarray(g, dtype=float)).ravel()


def reactions_involving(R, P, species_indices):
    """Indices of the reactions with any of `species_indices` among reactants or products."""
    involved = np.zeros(R.shape[1])
    involved[np.asarray(species_indices, dtype=int)] = 1.0
    return np.flatnonzero((abs(R) @ involved) + (abs(P) @ involved) > 0)


def trapezoid_weights(x):
    """w such that w @ y is the trapezoidal integral of y over x (no temporaries the size of y)."""
    w = np.zeros(len(x))
    dx = np.diff(x)
    w[:-1] += dx / 2
    w[1:] += dx / 2
    return w


def ropa_window(x, ropa_type, local_value=0.0, lower_value=0.0, upper_value=0.0):
    """Point indices of the ROPA window, picked as ROPA::RunROPA does: (index, None) for local,
    (index_min, index_max) for global/region."""
    n = len(x)
    if ropa_type == "local":
        hits = np.flatnonzero(x >= local_value)
        if len(hits):
            return int(hits[0]), None
        return 0, None
    if ropa_type == "global":
        return 0, n - 1
    if ropa_type != "region":
        raise ValueError("ropa_type must be 'local', 'global' or 'region'")
    hits = np.flatnonzero(x >= lower_value)
    i_min = int(hits[0]) if len(hits) else 0
    hits = np.flatnonzero(x[i_min:] >= upper_value)
    i_max = i_min + int(hits[0]) if len(hits) else n - 1
    if i_min == i_max:
        if i_max == n - 1:
            i_min = i_max - 1
        else:
            i_max = i_min + 1
    return i_min, i_max


def ropa_average_weights(x, i_min, i_max):
    """w (one per point) such that w @ y is the global/region ROPA average of y over [x[i_min], x[i_max]], as
    ROPA::RunROPA computes it (C++ TrapezoidWeight): trapezoidal integral over the window / window width."""
    w = np.zeros(len(x))
    w[i_min:i_max + 1] = trapezoid_weights(x[i_min:i_max + 1]) / (x[i_max] - x[i_min])
    return w


def subclass_to_class(classes, subclasses, unmatched):
    """Class of each SubClass label: `classes` is either a class-groups file (``classtype`` blocks listing
    reaction types, exact match, as script_utils.get_sortedrxns uses it) or a dict class name -> tuple of
    subclass-name prefixes (first match wins). Labels matching nothing get `unmatched`.

    Returns (mapping subclass -> class, class names in display order, `unmatched` last)."""
    if isinstance(classes, str):
        groups, sub_dct = ReadReactionsGroups(classes)
        mapping = {s: sub_dct.get(s, unmatched) for s in set(subclasses)}
        order = list(groups)
    else:
        mapping = {s: next((c for c, pre in classes.items() if s.startswith(tuple(pre))), unmatched)
                   for s in set(subclasses)}
        order = list(classes)
    return mapping, [c for c in order if c != unmatched] + [unmatched]
