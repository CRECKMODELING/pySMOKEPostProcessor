"""Plots of PostProcessor.SootFluxByClass results (soot_utilities/class_flux.py), one or more runs side by side.

Every function takes ``results`` (list of SootClassFlux) and ``labels`` (one per run); runs may come from
different mechanisms (reactions are matched by key within a subclass). ``save_outputs`` writes every figure
and text report of every budget in one go.
"""
import os
import re

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

from ..soot_utilities.class_flux import UNITS, budget_table, first_field, report, summary, top

# output sub-folder of each budget in save_outputs
SUBFOLDER = {"mass": "", "C": "carbon", "fv": "fv", "mass_PAH": "pah_mass", "C_PAH": "pah_carbon"}


def _grid(nrow, ncol, w=5.2, h=3.2, **kw):
    return plt.subplots(nrow, ncol, figsize=(w * ncol, h * nrow), squeeze=False, **kw)


def _finish(fig, axs, results, xlim):
    for ax in axs.flat:
        ax.axhline(0, color="0.6", lw=0.7)
        if xlim:
            ax.set_xlim(*xlim)
    x_name = results[0].x_name
    if results[0].x_unit == "s" and re.search(r"\[s\]", x_name):
        # time abscissa in s: show ticks in ms (data, integrals and xlim stay in s)
        x_name = re.sub(r"\[s\]", "[ms]", x_name)
        for ax in axs.flat:
            ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v * 1e3:g}"))
    for ax in axs[-1]:
        ax.set_xlabel(x_name)
    fig.tight_layout()
    return fig, axs


def _ylabel(results, c, budget):
    suffix = ""
    if c == results[0].pah_class:
        suffix = " (BIN1-4)"
    return f"{c}{suffix}\n[{UNITS[budget]}]"


def _present_classes(results):
    return [c for c in results[0].class_order if any((r.reactions["class"] == c).any() for r in results)]


def plot_budget(results, labels, budget="mass"):
    """Bar chart of budget_table (one bar per run and class)."""
    fig, ax = plt.subplots(figsize=(7, 4))
    budget_table(results, labels, budget).iloc[::-1].plot.barh(ax=ax)
    ax.axvline(0, color="0.6", lw=0.7)
    ax.set_xlabel(f"integrated {budget} budget [{UNITS[budget]}·{results[0].x_unit}]")
    if budget.endswith("_PAH"):
        title = "BIN1-4 species, every reaction"
    elif results[0].pah_class in results[0].class_order:
        title = f"{results[0].pah_class}: BIN1-4 budget, not in the total"
    else:
        title = "condensed phase"
    ax.set_title(title, fontsize=8, loc="left")
    fig.tight_layout()
    return fig, ax


def plot_classes(results, labels, budget="mass", xlim=None):
    """w(x) per class, one panel per run (pah_class dashed)."""
    fig, axs = _grid(1, len(results), sharey=True)
    order = results[0].class_order
    for ax, r, l in zip(axs[0], results, labels):
        cs = [c for c in order if (r.reactions["class"] == c).any()]
        w = r.profiles(budget, "class", cs)
        for j, c in enumerate(cs):
            ls = "-"
            if c == r.pah_class:
                ls = "--"
            ax.plot(r.x, w[:, j], f"C{order.index(c)}", ls=ls, label=c)
        ax.set_title(l, loc="left")
    axs[0, 0].set_ylabel(f"net {budget} production [{UNITS[budget]}]")
    axs[0, -1].legend(fontsize=7)
    return _finish(fig, axs, results, xlim)


def plot_compare(results, labels, budget="mass", xlim=None):
    """w(x) per class, one panel per class, one line per run."""
    cs = _present_classes(results)
    ncol = min(3, len(cs))
    fig, axs = _grid(-(-len(cs) // ncol), ncol, w=5.0, sharex=True)
    w = [r.profiles(budget, "class", cs) for r in results]
    for j, (ax, c) in enumerate(zip(axs.flat, cs)):
        for r, wr, l in zip(results, w, labels):
            ax.plot(r.x, wr[:, j], label=l)
        ax.set_ylabel(_ylabel(results, c, budget), fontsize=8)
    for ax in axs.flat[len(cs):]:
        ax.axis("off")
    axs.flat[0].legend(fontsize=7)
    return _finish(fig, axs, results, xlim)


def plot_subclasses(results, labels, budget="mass", n=3, xlim=None):
    """w(x) of the top-n subclasses of each class: rows = classes, columns = runs."""
    rows = [(c, top(results, budget, "subclass", n, "class", c)) for c in results[0].class_order]
    rows = [(c, s) for c, s in rows if s]
    fig, axs = _grid(len(rows), len(results), h=2.7, sharex=True)
    for (c, subs), ax_row in zip(rows, axs):
        for ax, r in zip(ax_row, results):
            w = r.profiles(budget, "subclass", subs)
            for j, s in enumerate(subs):
                ax.plot(r.x, w[:, j], label=s)
        ax_row[0].set_ylabel(_ylabel(results, c, budget), fontsize=8)
        ax_row[-1].legend(fontsize=6.5)
    for ax, l in zip(axs[0], labels):
        ax.set_title(l, loc="left")
    return _finish(fig, axs, results, xlim)


def plot_top_reactions(results, labels, budget="mass", n=5, exclude=(), xlim=None):
    """w(x) of the overall top-n reactions over the classes of the total, minus `exclude`; one panel per run."""
    cs = results[0].total_classes(budget, exclude)
    keys = top(results, budget, "key", n, "class", cs)
    fig, axs = _grid(1, len(results), w=5.6, h=3.6, sharey=True)
    labs = [f"[{first_field(results, k, 'class', cs, 'subclass')}] {first_field(results, k, 'class', cs, maxlen=140)}"
            for k in keys]
    for ax, r, l in zip(axs[0], results, labels):
        w = r.profiles(budget, "key", keys, "class", cs)
        for j, lab in enumerate(labs):
            ax.plot(r.x, w[:, j], f"C{j}", label=lab)
        ax.set_title(l, loc="left")
    axs[0, 0].set_ylabel(f"[{UNITS[budget]}]")
    fig.suptitle(f"Overall top {n} reactions - {budget}" + (f" (without {', '.join(exclude)})" if exclude else ""),
                 x=0.01, ha="left")
    _finish(fig, axs, results, xlim)
    fig.set_figheight(fig.get_figheight() + 0.22 * len(keys))
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="lower left", fontsize=7, frameon=False)
    fig.tight_layout(rect=(0, 0.22 * len(keys) / fig.get_figheight() + 0.02, 1, 1))
    return fig, axs


def plot_reactions(results, labels, cls, budget="mass", n_sub=3, n_rxn=3, xlim=None):
    """w(x) of the top-n_rxn reactions in each of the top-n_sub subclasses of `cls`.
    None if no run has reactions in `cls`."""
    subs = top(results, budget, "subclass", n_sub, "class", cls)
    if not subs:
        return None
    fig, axs = _grid(len(subs), len(results), w=5.6, h=2.8, sharex=True)
    for s, ax_row in zip(subs, axs):
        keys = top(results, budget, "key", n_rxn, "subclass", s)
        labs = [first_field(results, k, "subclass", s) for k in keys]
        for ax, r in zip(ax_row, results):
            w = r.profiles(budget, "key", keys, "subclass", s)
            for j, lab in enumerate(labs):
                ax.plot(r.x, w[:, j], f"C{j}", label=lab)
        ax_row[0].set_ylabel(f"{s}\n[{UNITS[budget]}]", fontsize=8)
        if keys:
            ax_row[-1].legend(fontsize=6)
    for ax, l in zip(axs[0], labels):
        ax.set_title(l, loc="left")
    fig.suptitle(f"{cls} - {budget}", x=0.01, ha="left")
    return _finish(fig, axs, results, xlim)


def _save_budget(results, labels, q, out, top_sub, top_rxn, top_all, top_exclude, xlim, dpi):
    """Figures and flux_report.txt of one budget (see save_outputs)."""
    d = os.path.join(out, SUBFOLDER[q])
    os.makedirs(d, exist_ok=True)
    figs = {"budget": lambda: plot_budget(results, labels, q),
            "class_rates": lambda: plot_classes(results, labels, q, xlim),
            "subclass_rates": lambda: plot_subclasses(results, labels, q, top_sub, xlim),
            "top_reactions": lambda: plot_top_reactions(results, labels, q, top_all, (), xlim)}
    if top_exclude:
        figs["top_reactions_without_" + "_".join(top_exclude)] = lambda: plot_top_reactions(
            results, labels, q, top_all, top_exclude, xlim)
    if len(results) > 1:
        figs["compare_all"] = lambda: plot_compare(results, labels, q, xlim)
    for c in _present_classes(results):
        figs[f"reactions_{c}"] = lambda c=c: plot_reactions(results, labels, c, q, top_sub, top_rxn, xlim)
    for name, make in figs.items():
        fa = make()              # one figure open at a time
        if fa is None:
            continue
        fa[0].savefig(os.path.join(d, name + ".png"), dpi=dpi)
        plt.close(fa[0])
    with open(os.path.join(d, "flux_report.txt"), "w") as f:
        f.write(report(results, labels, q, top_sub, top_rxn, top_all, top_exclude))


def save_outputs(results, labels, out="flux_out", top_sub=3, top_rxn=3, top_all=5,
                 top_exclude=("INCEPTION_CONDENSED_PHASE",), xlim=None, dpi=140, budgets=None,
                 subclass_pattern="coalesc|aggreg"):
    """Write every figure and report for each budget into `out`.

    budgets: the budgets to write (default: every budget all runs have). One sub-folder per budget (SUBFOLDER:
    mass at the top level, carbon/, fv/, pah_mass/, pah_carbon/), each with budget / class_rates /
    subclass_rates / top_reactions(_without_...) / compare_all (>1 run) / reactions_<class> PNGs and
    flux_report.txt; plus summary_mass_C_fv.txt at the top. Returns the summary text.
    """
    os.makedirs(out, exist_ok=True)
    top_exclude = tuple(c for c in (top_exclude or ()) if c in results[0].class_order)
    if budgets is None:
        budgets = [q for q in UNITS if all(q in r.W for r in results)]
    for q in budgets:
        _save_budget(results, labels, q, out, top_sub, top_rxn, top_all, top_exclude, xlim, dpi)
    text = summary(results, labels, subclass_pattern)
    with open(os.path.join(out, "summary_mass_C_fv.txt"), "w") as f:
        f.write(text)
    return text
