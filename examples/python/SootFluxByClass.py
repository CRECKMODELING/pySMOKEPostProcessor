# Condensed-phase (soot) budgets by reaction class: what each class of reactions adds to / removes from
# the soot mass, carbon and volume fraction along the flame, and which reactions dominate.
import os

import matplotlib.pyplot as plt

from pySMOKEPostProcessor import PostProcessor
from pySMOKEPostProcessor.plotting_utilities import (
    plot_budget, plot_classes, plot_reactions, plot_subclasses, plot_top_reactions, save_outputs,
)
from pySMOKEPostProcessor.soot_utilities import budget_table, report

kineticFolder = os.path.join("..", "data", "Soot-01", "kinetics")
resultsFolder = os.path.join("..", "data", "Soot-01", "Output")

# Reaction classes are built from the SubClass labels of <ReactionClasses>: class name -> subclass prefixes,
# checked in order, the rest goes to "Others". The default (DEFAULT_SOOT_CLASSES) is for the current CRECK
# soot mechanisms; this older mechanism labels its soot reactions differently.
classes = {
    "INCEPTION": ("INCEPTION_",),
    "GROWTH": ("GROWTH_",),
    "OXIDATION": ("OXIDATION_", "OXIDFRAGM_"),
    "H-ABSTRACTION": ("HABSTRACTION_",),
    "COALESCENCE/AGGREGATION": ("COALESCENCE_", "AGGREGATION_"),
    "DEHYDRO/METHYL": ("DEHYDROGENATION_", "DEMETHYLATION_", "METHYLATION_", "CHFISSION_"),
}

pp = PostProcessor(kineticFolder, resultsFolder)
# classes can also be a class-groups file (the same one ROPAByClass uses, exact subclass match), e.g.
# pp.SootFluxByClass(classes=os.path.join("..", "data", "Soot-01", "rxn_class_groups-soot.txt"), pah_class=None)
# pah_class=None: no class is moved to the BIN1-4 budget (default: LARGE_PAH_REACTIVITY).
# region=(lower, upper) restricts profiles and integrals to part of the abscissa.
res = pp.SootFluxByClass(classes=classes, min_section=5, pah_class=None)

print(res.reactions.head())                     # reaction index -> name, key, subclass, class
print(res.budgets)                              # mass, C, fv, mass_PAH, C_PAH

# Every function below takes a list of results (one per run, also from different mechanisms) + labels
results, labels = [res], ["Soot-01"]

# Integrated budget per class [kg/m2/s for a flame], and as % of the condensed-phase total
print(budget_table(results, labels, "mass"))
print(budget_table(results, labels, "mass", percent=True))

# Local contributions along the flame
plot_budget(results, labels, "mass")
plot_classes(results, labels, "C", xlim=(0, 0.4))
plot_subclasses(results, labels, "mass", n=3, xlim=(0, 0.4))
plot_top_reactions(results, labels, "mass", n=5, exclude=("INCEPTION",), xlim=(0, 0.4))
plot_reactions(results, labels, "GROWTH", "mass", n_sub=2, n_rxn=3, xlim=(0, 0.4))

# Direct access: one group's profile, or the integrals per subclass
x, growth = res.x, res.profile("mass", "class", "GROWTH")
print(res.grouped("mass", "subclass", "class", "OXIDATION").sort_values())

# Text report (budget table, top reactions, top subclasses/reactions per class)
print(report(results, labels, "mass", exclude=("INCEPTION",)))

# Everything at once (all budgets, figures + reports) into a folder
# save_outputs(results, labels, out="soot_flux_out", top_exclude=("INCEPTION",), xlim=(0, 0.4))

plt.show()
