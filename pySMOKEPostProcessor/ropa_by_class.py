"""ROPA of a *species class*, grouped by *reaction class* (gas kinetics).

Question answered: "which reaction classes produce / consume the species class X the most?" (e.g. X =
``SOOT-LIQUID-LIKE-PARTICLES``), with the standard local / global / region ROPA definitions.

How it is computed
------------------
The ROPA coefficient of species i for reaction r is ``nu_ir * q_r`` (net stoichiometric coefficient times net rate,
kmol/m3/s; times MW_i on the mass basis), and global/region ROPA is its average over the window. Coefficients are
absolute, so the class coefficient of reaction r is the sum over the members, ``d_r * q_r`` with
``d_r = sum_{i in class} nu_ir * MW_i`` (MW_i = 1 on the mole basis). Intra-class reactions (reactants and products
both in the class, e.g. BIN growth) cancel inside d_r exactly.

* ``local``: one RateOfProductionAnalysis per member at the chosen point (one kinetics evaluation each), summed.
* ``global`` / ``region``: d_r times the window average of q_r, from one ``GetReactionRates`` call over the
  reactions with d_r != 0, with the same window and weights as the C++ ROPA (``ROPA::RunROPA``): trapezoidal
  integral over the window / window width. Same numbers as summing one global ROPA per member, at the cost of a
  single one.

The class coefficients then go through ``FluxByClass`` (forward/backward and duplicate reactions merged onto one
representative, as ``script_utils.process_classes`` does) and are grouped by reaction class (``classtype``,
``reactiontype``, ``speciestype``, ``bimoltype`` columns of the class-groups file) into the dictionary format
``plot_bars`` reads.

Choices that matter (all exposed as arguments):

* **Mass basis** (default): reactions conserve mass, not moles of lumped BINs (coalescence 2 BIN -> 1 BIN would
  show up as a mole *consumption*). ``basis="mole"`` gives the sum of the species moles instead.
* **Net vs split.** ``mode="net"``: one signed bar per reaction class (production - consumption of the class).
  ``mode="split"``: production and consumption of each reaction class as two bars, sign-split *per reaction*
  before grouping, so a reaction class that feeds the class through some reactions and drains it through others
  is not hidden by its net.
* Reactions missing from the class-groups file are labelled ``UNSORTED`` and **kept** by default (so the
  unclassified share is visible); ``drop_unsorted=True`` removes them.
"""

import contextlib
import io

import numpy as np
import pandas as pd

from . import script_utils
from .reaction_classes import FluxByClass
from .species_budget import ropa_average_weights, ropa_window, stoichiometric_matrices, stoichiometric_weights

GROUPING_COLUMNS = ("classtype", "speciestype", "reactiontype", "bimoltype")


def class_members(pp, class_name: str) -> list:
    """Names of the species in ``class_name`` (from the ``<SpeciesClasses>`` block of kinetics.xml)."""
    if not pp.km.hasSpeciesClasses():
        raise ValueError("The mechanism has no <SpeciesClasses> block")
    names = list(pp.km.speciesClassNames())
    if class_name not in names:
        raise ValueError("'{}' is not a species class; available: {}".format(class_name, ", ".join(names)))
    species = list(pp.km.speciesNames())
    return [species[i] for i in pp.km.speciesClassMembers()[names.index(class_name)]]


def classify_reactions(pp, rxn_classes_file: str):
    """Reaction-class assignment of every reaction (``script_utils.get_sortedrxns``).

    The per-reactiontype "not found in class groups" warnings (hundreds when the groups file only covers
    soot) are swallowed; their reaction types are returned instead.

    Returns:
        (rxns_sorted, unlisted): the sorted-reactions object and the list of reaction types that are not in
        the groups file (their reactions get ``classtype == "UNSORTED"``).
    """
    captured = io.StringIO()
    with contextlib.redirect_stdout(captured):
        rxns_sorted = script_utils.get_sortedrxns(pp, rxn_classes_file)
    unlisted = [
        line.split("reactiontype ")[1].split(" not found")[0]
        for line in captured.getvalue().splitlines()
        if "reactiontype" in line and "not found in class groups" in line
    ]
    return rxns_sorted, unlisted


def class_ropa_coefficients(pp, members, ropa_type, basis="mass", local_value=0.0, lower_value=0.0,
                            upper_value=0.0):
    """Signed contribution of every reaction to the formation of the species set ``members``
    (sum of their ROPA coefficients), [kg/m3/s] (basis="mass") or [kmol/m3/s] (basis="mole").

    Returns (reaction_indices, coefficients), 0-based reaction indices; reactions with no net effect on the
    set (d_r == 0) are left out for global/region."""
    km = pp.km
    if ropa_type == "local":
        indices, coefficients = [], []
        for sp in members:
            res = pp.RateOfProductionAnalysis(sp, "local", local_value=local_value,
                                              number_of_reactions=km.numberOfReactions(),
                                              mass_ropa=(basis == "mass"), include_names=False)
            indices.extend(res["reaction_indices"])
            coefficients.extend(res["coefficients"])
        return np.asarray(indices, dtype=int), np.asarray(coefficients, dtype=float)

    x = np.asarray(pp.getIndependentVariableProfile())
    i_min, i_max = ropa_window(x, ropa_type, local_value, lower_value, upper_value)
    g = np.zeros(km.numberOfSpecies())
    for sp in members:
        i = km.speciesIndexFromName(sp)
        g[i] = 1.0
        if basis == "mass":
            g[i] = km.mw(i)
    R, P = stoichiometric_matrices(km)
    d = stoichiometric_weights(P - R, g)
    rx = np.flatnonzero(d != 0.0)
    if len(rx) == 0:
        return rx, np.zeros(0)
    q = pp.GetReactionRates(reaction_index=rx)                          # reactions x points
    return rx, d[rx] * (q @ ropa_average_weights(x, i_min, i_max))


def ropa_by_class(
    pp,
    class_name: str,
    ropa_type: str = "global",
    rxn_classes_file: str = None,
    rxns_sorted=None,
    group_by: tuple = ("classtype",),
    mode: str = "net",
    basis: str = "mass",
    n_bars: int = 15,
    local_value: float = 0.0,
    lower_value: float = 0.0,
    upper_value: float = 0.0,
    drop_unsorted: bool = False,
    normalize: bool = False,
    normalize_by_initial: str = None,
    rate_unit: str = "1/s",
    min_relative: float = 1e-6,
) -> dict:
    """See PostProcessor.ROPAByClass."""
    if normalize and normalize_by_initial:
        raise ValueError("normalize and normalize_by_initial are mutually exclusive")
    if mode not in ("net", "split"):
        raise ValueError("mode must be 'net' or 'split'")
    if basis not in ("mass", "mole"):
        raise ValueError("basis must be 'mass' or 'mole'")
    if rate_unit not in ("1/s", "%/ms"):
        raise ValueError("rate_unit must be '1/s' or '%/ms'")
    group_by = tuple(group_by)
    if not all(c in GROUPING_COLUMNS for c in group_by):
        raise ValueError("group_by columns must be among {}".format(GROUPING_COLUMNS))

    unlisted = []
    if rxns_sorted is None:
        if rxn_classes_file is None:
            raise ValueError("pass rxn_classes_file or rxns_sorted")
        rxns_sorted, unlisted = classify_reactions(pp, rxn_classes_file)

    members = class_members(pp, class_name)
    indices, coefficients = class_ropa_coefficients(pp, members, ropa_type, basis, local_value, lower_value,
                                                    upper_value)

    # forward/backward and duplicate reactions merged onto one representative, then grouped by class
    flux_by_class = FluxByClass(rxns_sorted, verbose=False)
    flux_by_class.process_flux([{class_name: ["class"]}],
                               {"class": {"reaction_indices": indices.tolist(),
                                          "coefficients": coefficients.tolist()}})
    df = flux_by_class.flux_sorted.rxn_class_df
    flux = df["flux_{}".format(class_name)].astype(np.float64)

    labels = df[list(group_by)].astype(str).agg(" | ".join, axis=1)
    unsorted = labels.str.contains("UNSORTED")
    unsorted_fraction = flux[unsorted].abs().sum() / max(flux.abs().sum(), np.finfo(float).tiny)
    if drop_unsorted:
        flux, labels = flux[~unsorted], labels[~unsorted]

    production = flux.clip(lower=0).groupby(labels).sum()
    consumption = flux.clip(upper=0).groupby(labels).sum()
    table = pd.DataFrame({"net": production + consumption, "production": production, "consumption": consumption})
    total_production = float(flux.clip(lower=0).sum())
    total_consumption = float(flux.clip(upper=0).sum())

    scale = 1.0
    unit = {"mass": "kg/m3/s", "mole": "kmol/m3/s"}[basis]
    if normalize:
        scale = 1.0 / max(total_production, np.finfo(float).tiny)
        unit = "fraction of total production"
    if normalize_by_initial:
        _, rho = pp.getDensityProfile()
        y0 = pp.getSpeciesProfile(normalize_by_initial, "mass")[1][0]
        if y0 <= 0:
            raise ValueError("{} has zero initial mass fraction".format(normalize_by_initial))
        reference = rho[0] * y0  # kg/m3
        if basis == "mole":
            reference /= pp.km.mw(pp.km.speciesIndexFromName(normalize_by_initial))  # kmol/m3
        scale = 1.0 / reference
        unit = "1/s  (fraction of initial {} per s)".format(normalize_by_initial)
        if rate_unit == "%/ms":
            scale *= 0.1
            unit = "% of initial {} mass per ms".format(normalize_by_initial)

    if mode == "net":
        bars = table["net"]
    else:
        bars = pd.concat([table["production"], table["consumption"]])  # a label can appear twice (+ and -)
        bars = bars[bars != 0]
    if len(bars):
        bars = bars[bars.abs() >= min_relative * bars.abs().max()]
    bars = bars.iloc[np.argsort(-bars.abs().values, kind="stable")][:n_bars] * scale

    return {
        "coefficients": list(bars.values),
        "reaction_names": list(bars.index),
        "reaction_indices": None,
        "table": table.loc[table["net"].abs().sort_values(ascending=False).index] * scale,
        "unit": unit,
        "class_name": class_name,
        "ropa_type": ropa_type,
        "basis": basis,
        "mode": mode,
        "n_species": len(members),
        "total_production": total_production * scale,
        "total_consumption": total_consumption * scale,
        "unsorted_fraction": float(unsorted_fraction),
        "unlisted_reactiontypes": unlisted,
    }


def class_mass_balance(pp, class_name: str, local_value: float) -> dict:
    """Consistency check of the superposition at one point (mass basis, closed batch reactor).

    The sum over all reactions of the class ROPA must equal ``rho * dY_class/dt`` (closed batch: the class
    mass changes only by reaction). ``dY/dt`` is a centered finite difference of the summed species mass
    fractions on the output grid, so a relative error of a few percent is the finite-difference accuracy.
    The identity also needs the output to be self-consistent with the kinetics evaluation (e.g. it does not
    close on NonIsothermal-UserDefinedVolume runs with @PressureProfile, where the stored density departs from
    P*MW/(R*T)).

    Returns:
        dict(sum_reactions, rho_dYdt, rel_error) in kg/m3/s.
    """
    members = class_members(pp, class_name)
    _, coefficients = class_ropa_coefficients(pp, members, "local", "mass", local_value)
    total = float(np.sum(coefficients))

    t = np.asarray(pp.getIndependentVariableProfile())
    index, _ = ropa_window(t, "local", local_value)  # same point choice as the ROPA widget
    y_class = sum(pp.getSpeciesProfile(sp, "mass")[1] for sp in members)
    _, rho = pp.getDensityProfile()
    rho_dydt = float(rho[index] * np.gradient(y_class, t)[index])
    return {"sum_reactions": total, "rho_dYdt": rho_dydt,
            "rel_error": abs(total - rho_dydt) / max(abs(rho_dydt), np.finfo(float).tiny)}
