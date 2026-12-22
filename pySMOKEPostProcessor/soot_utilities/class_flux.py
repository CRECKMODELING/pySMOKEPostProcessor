"""
Soot budgets by reaction class.
BinProperties in the kinetics.xml file are required.

Basis:
    mass   g = MW              [kg/m3/s]
    C      g = 12.011 * nC     [kgC/m3/s]
    fv     g = MW / rho_BIN    [1/s]
"""
import re

import numpy as np
import pandas as pd

from ..pySMOKEPostProcessor import ReactionClass
from ..species_budget import (
    reactions_involving, stoichiometric_matrices, stoichiometric_weights, subclass_to_class, trapezoid_weights,
)

# class name -> subclass-name prefixes (checked in this order). CRECK soot mechanisms (2023+).
DEFAULT_SOOT_CLASSES = {
    "LARGE_PAH_REACTIVITY": ("LARGE_PAH_REACTIVITY",),
    "INCEPTION_CONDENSED_PHASE": ("INCEPTION_CONDENSED_PHASE",),
    "HACA": ("HACA_",),
    "SurfaceGrowth": ("SurfaceGrowth_",),
    "Ox": ("Ox-", "Ox_"),
}
OTHERS = "Others"
DEFAULT_PAH_CLASS = "LARGE_PAH_REACTIVITY"
UNITS = {"mass": "kg/m3/s", "C": "kgC/m3/s", "fv": "1/s", "mass_PAH": "kg/m3/s", "C_PAH": "kgC/m3/s"}
MW_C = 12.011
# abscissa unit -> (factor to SI, SI unit)
_SI = {"cm": (1e-2, "m"), "mm": (1e-3, "m"), "ms": (1e-3, "s")}


class SootClassFlux:
    """Per-reaction condensed-phase budgets of one simulation (see the module docstring).
    Built by ``PostProcessor.SootFluxByClass``.

    Attributes:
        x, x_name   abscissa as in Output.xml and its name (e.g. "axial-coordinate [cm]")
        x_unit      SI unit of the integration variable ("m", "s", ...)
        reactions   DataFrame indexed by reaction index: name, key, subclass, class
        rates       net rates q, ndarray (points x reactions, columns in the order of ``reactions``)
        weights     {budget: ndarray (reactions)}: d, the budget change per unit rate of each reaction
        in_total    {budget: bool ndarray (reactions)}: reactions summed in the budget's total
        W           {budget: Series (reactions)}: budget integrated over the abscissa
        check       {budget: (integrated production, outlet - inlet convective flux)}, only when the
                    output has a constant mass-flow-rate (premixed flame)
        class_order classes in display order (Others last), pah_class the class on the heavy-PAH budget
    """

    def __init__(self, x, x_name, x_unit, reactions, rates, weights, in_total, check, class_order,
                 pah_class):
        self.x, self.x_name, self.x_unit = x, x_name, x_unit
        self.reactions, self.rates, self.weights, self.in_total = reactions, rates, weights, in_total
        self.check, self.class_order, self.pah_class = check, class_order, pah_class
        integral = trapezoid_weights(x * _SI.get(_unit(x_name), (1.0,))[0]) @ rates
        self.W = {k: pd.Series(integral * d, index=reactions.index) for k, d in weights.items()}
        self._codes = {}
        self._cache = {}

    @property
    def budgets(self):
        return list(self.weights)

    def w(self, budget):
        """Local contribution of every reaction, DataFrame (points x reactions) [UNITS[budget]].
        Built on request (a dense points x reactions matrix): prefer profile()/profiles()."""
        return pd.DataFrame(self.rates * self.weights[budget], index=self.x, columns=self.reactions.index)

    def mask(self, col=None, val=None):
        """bool ndarray over the reactions: col == val (val a list/tuple/set: col in val); all if col is None."""
        if col is None:
            return np.ones(len(self.reactions), bool)
        c = self.reactions[col]
        return (c.isin(val) if isinstance(val, (list, tuple, set)) else c == val).to_numpy()

    def _factorized(self, by):
        if by not in self._codes:
            self._codes[by] = pd.factorize(self.reactions[by])
        return self._codes[by]

    def grouped(self, budget, by, col=None, val=None):
        """Integrated budget summed by `by` (class / subclass / key / name), within rows where col == val."""
        k = (budget, by, col, tuple(val) if isinstance(val, (list, tuple, set)) else val)
        if k not in self._cache:
            codes, uniques = self._factorized(by)
            m = self.mask(col, val)
            s = np.bincount(codes[m], weights=self.W[budget].to_numpy()[m], minlength=len(uniques))
            present = np.bincount(codes[m], minlength=len(uniques)) > 0
            self._cache[k] = pd.Series(s[present], index=pd.Index(uniques[present], name=by))
        return self._cache[k]

    def profiles(self, budget, by, values, col=None, val=None):
        """w(x) summed over the reactions with reactions[by] == v (and col == val), for each v of `values`:
        ndarray (points x len(values)); a value matching no reaction gives zeros."""
        codes, uniques = self._factorized(by)
        pos = {u: i for i, u in enumerate(uniques)}
        group = np.full(len(uniques), -1)
        for j, v in enumerate(values):
            if v in pos:
                group[pos[v]] = j
        col_of = group[codes]                                   # output column of each reaction, -1 = none
        used = np.flatnonzero(self.mask(col, val) & (col_of >= 0))
        sel = np.zeros((len(used), len(values)))
        sel[np.arange(len(used)), col_of[used]] = self.weights[budget][used]
        if len(used) > len(self.reactions) // 4:
            # most columns: one pass over the whole matrix beats gathering them
            full = np.zeros((len(self.reactions), len(values)))
            full[used] = sel
            return self.rates @ full
        return self.rates[:, used] @ sel

    def profile(self, budget, by, value, col=None, val=None):
        """w(x) of one group, see profiles()."""
        return self.profiles(budget, by, [value], col, val)[:, 0]

    def total_classes(self, budget, exclude=()):
        """Classes summed in the total of `budget`: all for the heavy-PAH budgets, all but pah_class otherwise."""
        out = () if budget.endswith("_PAH") else (self.pah_class,)
        return [c for c in self.class_order if c not in out and c not in exclude]


def _unit(x_name):
    m = re.search(r"\[(.*)\]", x_name)
    if m:
        return m.group(1)
    return ""


def _reaction_keys(R, P, names):
    """'sorted reactants=>sorted products' of every row of the CSR stoichiometric matrices R, P."""
    def side(M, row):
        a, b = M.indptr[row], M.indptr[row + 1]
        return "+".join(sorted(names[i] if v == 1 else f"{v:g}{names[i]}"
                               for i, v in zip(M.indices[a:b].tolist(), M.data[a:b].tolist())))
    return [side(R, j) + "=>" + side(P, j) for j in range(R.shape[0])]


def soot_class_flux(pp, classes=None, min_section=5, region=None, pah_class=DEFAULT_PAH_CLASS):
    """Builds the SootClassFlux of one simulation; see PostProcessor.SootFluxByClass."""
    pp._require_kinetics("SootFluxByClass")
    pp._require_output("SootFluxByClass")
    if classes is None:
        classes = DEFAULT_SOOT_CLASSES
    km, soot = pp.km, pp.soot
    if not soot.sootAvailable():
        raise ValueError("SootFluxByClass: the mechanism has no <SootProperties> block")
    ns = km.numberOfSpecies()
    bins = np.array(soot.index())
    cond = np.zeros(ns, bool)
    cond[bins[np.array(soot.section()) >= min_section]] = True
    heavy = np.zeros(ns, bool)
    heavy[bins] = True
    heavy &= ~cond

    # per-species weights (zero outside the BINs)
    g = {k: np.zeros(ns) for k in ("mass", "C", "fv")}
    mw, rho = np.array(soot.mw()), np.array(soot.density())
    g["mass"][bins], g["C"][bins] = mw, MW_C * np.array(soot.nc())
    if np.all(rho > 0):
        g["fv"][bins] = mw / rho
    else:
        del g["fv"]

    # reactions involving BINs, their keys and classes
    R_all, P_all = stoichiometric_matrices(km)
    rx = reactions_involving(R_all, P_all, bins)
    R, P = R_all[rx], P_all[rx]
    nu = P - R
    rc = ReactionClass()
    rc.setResults(pp.db)
    sub = np.array(rc.subClass(), dtype=object)[rx]
    # unmatched subclasses: "UNSORTED" with a class-groups file (as ROPAByClass labels them), else "Others"
    unmatched = OTHERS
    if isinstance(classes, str):
        unmatched = "UNSORTED"
    cls_of, order = subclass_to_class(classes, sub, unmatched)
    reactions = pd.DataFrame({"name": [km.reactionNameFromIndex(int(r)) for r in rx],
                              "key": _reaction_keys(R, P, km.speciesNames()),
                              "subclass": sub, "class": [cls_of[s] for s in sub]}, index=rx)
    reactions.index.name = "reaction_index"
    is_pah = (reactions["class"] == pah_class).to_numpy()

    # abscissa and rates, restricted to the region
    x, x_name = np.asarray(pp.getIndependentVariableProfile()), pp.db.independentVariableName()
    keep = np.ones(len(x), bool) if region is None else (x >= region[0]) & (x <= region[1])
    if not keep.any():
        raise ValueError(f"SootFluxByClass: no output point in region {region}")
    q = pp.GetReactionRates(reaction_index=rx).T          # points x reactions, C-contiguous view
    if not keep.all():
        q = np.ascontiguousarray(q[keep])                 # copy: frees the full-domain matrix
    x = x[keep]

    # d vectors: change of the budget per unit rate of each reaction
    weights, in_total, targets = {}, {}, {}
    for k, gk in g.items():
        on_heavy = stoichiometric_weights(nu, gk * heavy)
        weights[k] = np.where(is_pah, on_heavy, stoichiometric_weights(nu, gk * cond))
        in_total[k], targets[k] = ~is_pah, gk * cond
        if k in ("mass", "C"):
            weights[k + "_PAH"] = on_heavy
            in_total[k + "_PAH"], targets[k + "_PAH"] = np.ones(len(rx), bool), gk * heavy
    weights = {k: weights[k] for k in UNITS if k in weights}    # mass, C, fv, mass_PAH, C_PAH

    res = SootClassFlux(x, x_name, _SI.get(_unit(x_name), (1.0, _unit(x_name)))[1], reactions, q, weights,
                        in_total, {}, order, pah_class)

    # premixed flame (constant mass flow rate): integrated production = outlet - inlet convective flux
    try:
        mdot = np.asarray(pp.db.additionalProfile("mass-flow-rate"))[keep]
        premixed = np.ptp(mdot) < 1e-6 * abs(mdot[0])
    except Exception:
        premixed = False
    if premixed:
        omega = np.zeros((len(x), ns))
        names = km.speciesNames()
        for i in bins:
            omega[:, i] = np.asarray(pp.getSpeciesProfile(names[i])[1])[keep]
        for k, target in targets.items():
            flux = mdot * (omega @ target)
            res.check[k] = (res.W[k][in_total[k]].sum(), flux[-1] - flux[0])
    return res


# ----------------------------------------------------------------------------- tables and reports
def _total_name(budget):
    return "TOTAL (BIN1-4)" if budget.endswith("_PAH") else "TOTAL (condensed)"


def top(results, budget, by, n, col=None, val=None):
    """Union of each run's top-n groups by |integrated budget|, ranked by the max over runs. Groups whose budget
    is exactly zero (e.g. condensed-phase reactions in the BIN1-4 budget) are left out."""
    score = {}
    for r in results:
        g = r.grouped(budget, by, col, val).abs()
        for k, v in g[g > 0].nlargest(n).items():
            score[k] = max(score.get(k, 0.0), v)
    return sorted(score, key=score.get, reverse=True)


def budget_table(results, labels, budget="mass", percent=False):
    """Integrated budget per class (rows) and run (columns) + the total over total_classes(budget).
    percent=True: each class as % of the total (NaN for a class not in the total)."""
    order, tot_cls = results[0].class_order, results[0].total_classes(budget)
    df = pd.DataFrame({l: r.grouped(budget, "class") for l, r in zip(labels, results)})
    df = df.reindex(order).fillna(0.0)
    tot = df.loc[tot_cls].sum()
    if percent:
        df = 100 * df / tot
        df.loc[~df.index.isin(tot_cls)] = np.nan
    df.loc[_total_name(budget)] = 100.0 if percent else tot
    return df


def first_field(results, key, col, val, field="name", maxlen=60):
    """`field` of reaction `key` (within col == val) in the first run that has it, cut to maxlen."""
    for r in results:
        m = (r.reactions["key"] == key).to_numpy() & r.mask(col, val)
        if m.any():
            s = r.reactions.loc[m, field].iloc[0]
            if len(s) <= maxlen:
                return s
            return s[:maxlen - 1] + "…"
    return key


def report(results, labels, budget="mass", n_sub=3, n_rxn=3, n_all=5, exclude=("INCEPTION_CONDENSED_PHASE",)):
    """Text report: budget per class (and %), mass-flow checks, overall top-n_all reactions (all classes of the
    total, and without `exclude`), top subclasses and reactions per class."""
    r0 = results[0]
    u = f"{UNITS[budget]}·{r0.x_unit}"
    if budget.endswith("_PAH"):
        scope = "BIN1-4 species, every reaction"
    elif r0.pah_class in r0.class_order:
        scope = f"condensed phase; {r0.pah_class} on the BIN1-4 budget (not in the total)"
    else:
        scope = "condensed phase"
    tab = budget_table(results, labels, budget).map("{:.4e}".format)
    pct = budget_table(results, labels, budget, percent=True).map("({:.1f}%)".format)
    lines = [f"Integrated {budget} budget [{u}]: {scope}\n", (tab + " " + pct).to_string(), ""]
    for l, r in zip(labels, results):
        if budget in r.check:
            lines.append("check {}: integrated production {:.4e}, outlet - inlet convective flux {:.4e}".format(
                l, *r.check[budget]))
    exclude = tuple(c for c in (exclude or ()) if c in r0.class_order)
    for ex in ((), exclude) if exclude else ((),):
        cs = r0.total_classes(budget, ex)
        lines.append(f"\n=== Overall top {n_all} reactions" + (f", without {', '.join(ex)}" if ex else ""))
        lines.append("     " + " ".join(f"{l[:11]:>11s}" for l in labels))
        for k in top(results, budget, "key", n_all, "class", cs):
            v = [r.grouped(budget, "key", "class", cs).get(k, np.nan) for r in results]
            lines.append("     " + " ".join(f"{x:11.3e}" for x in v)
                         + f"   [{first_field(results, k, 'class', cs, 'subclass')}] "
                         + first_field(results, k, "class", cs, maxlen=200))
    for c in r0.class_order:
        lines.append(f"\n=== {c}")
        for s in top(results, budget, "subclass", n_sub, "class", c):
            lines.append(f"  -- {s}: " + ", ".join(
                f"{l} {r.grouped(budget, 'subclass', 'class', c).get(s, 0):.3e}" for l, r in zip(labels, results)))
            for k in top(results, budget, "key", n_rxn, "subclass", s):
                v = [r.grouped(budget, "key", "subclass", s).get(k, np.nan) for r in results]
                lines.append("     " + " ".join(f"{x:11.3e}" for x in v)
                             + f"   {first_field(results, k, 'subclass', s, maxlen=200)}")
    return "\n".join(lines)


def summary(results, labels, subclass_pattern="coalesc|aggreg"):
    """Side-by-side mass / C / fv integrated budgets per class, plus the subclasses matching
    `subclass_pattern` (regex, case-insensitive; None for none)."""
    qs = [q for q in ("mass", "C", "fv") if all(q in r.W for r in results)]
    out = []
    for l, r in zip(labels, results):
        subs = []
        if subclass_pattern:
            subs = sorted(s for s in set(r.reactions["subclass"]) if re.search(subclass_pattern, s, re.I))
        df = pd.DataFrame({q: pd.concat([r.grouped(q, "class").reindex(r.class_order),
                                         r.grouped(q, "subclass").reindex(subs).rename(lambda s: "  sub: " + s)])
                           for q in qs}).dropna(how="all")
        df.loc["TOTAL (condensed)"] = [budget_table([r], [l], q).loc["TOTAL (condensed)", l] for q in qs]
        out.append(f"== {l}\n{df.to_string(float_format='{:.4e}'.format)}")
    return "\n\n".join(out)
