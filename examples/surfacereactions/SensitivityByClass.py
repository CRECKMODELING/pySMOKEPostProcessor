"""Sensitivity analysis by reaction class (rate rule) on a surface run.

Each bar is the sensitivity of the target to scaling *every* reaction of a class by one common factor (sum of the
members' normalised profiles, reduced afterwards). Classes are the MainClass | SubClass labels of the mechanism's
<ReactionClasses> block, e.g. "CSP-M | BONDFISSION_CH". See pySMOKEPostProcessor/sensitivity_by_class.py.

Data: examples/data/Surface_Data (run from this folder: the paths are relative).
"""
import os

import matplotlib.pyplot as plt
import numpy as np

from pySMOKEPostProcessor import PostProcessor
from pySMOKEPostProcessor.plotting_utilities.bar_plot import plot_bars

kinetic_folder = os.path.join("..", "data", "Surface_Data", "kinetics")
output_folder = os.path.join("..", "data", "Surface_Data", "Output")

target = "C(B)"  # gas species, site species, bulk species, "Gamma-<phase>" or "massGas"
sensitivity_type = "global"  # local | global | region
ordering_type = "area"  # peak-values | area | absolute-area
normalization_type = "max-value"  # local | max-value
group_by = ("speciestype", "reactiontype")  # MainClass | SubClass; ("reactiontype",) for the reaction type only
unsorted = "single"  # unclassified reactions: "single" (own bar) | "group" (one UNSORTED bar) | "drop"

pp = PostProcessor(kinetic_folder, output_folder)

by_class = pp.SensitivityAnalysisByClass(target, sensitivity_type, ordering_type, normalization_type,
                                         heterogeneous_sensitivity=True, group_by=group_by, unsorted=unsorted,
                                         n_bars=10, n_members=3)

print("Sensitivity of {} by reaction class ({}, {}, {})".format(target, sensitivity_type, ordering_type,
                                                                 normalization_type))
for name, coef, n, members in zip(by_class["reaction_names"], by_class["coefficients"], by_class["n_reactions"],
                                  by_class["top_members"]):
    print("{:+.3e}  {} ({} reactions)".format(coef, name, n))
    for reaction, value in members:
        print("              {:+.3e}  {}".format(value, reaction))

# the same analysis by single reaction, for comparison
by_reaction = pp.SensitivityAnalysis(target, sensitivity_type, ordering_type, normalization_type,
                                     number_of_reactions=10, heterogeneous_sensitivity=True)

fig_1, ax_1 = plot_bars(by_class)
ax_1.set_title("{}: sensitivity by reaction class".format(target))
fig_2, ax_2 = plot_bars(by_reaction)
ax_2.set_title("{}: sensitivity by reaction".format(target))

# normalised profiles of the top classes along the run
fig_3, ax_3 = plt.subplots()
for name, profile in list(zip(by_class["reaction_names"], by_class["profiles"]))[:5]:
    ax_3.plot(by_class["x"], profile, label=name)
ax_3.set_xlabel(pp.db.independentVariableName())
ax_3.set_ylabel("normalised sensitivity of {}".format(target))
ax_3.legend(fontsize="small")

plt.show()
