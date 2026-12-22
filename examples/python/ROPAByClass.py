# ROPA of a species class (<SpeciesClasses> of kinetics.xml) grouped by reaction class (class-groups file):
# which reaction classes produce / consume e.g. the soot liquid-like particles, and how much.
import os

import matplotlib.pyplot as plt
import numpy as np

from pySMOKEPostProcessor import PostProcessor, plot_bars_multiSimulation, plot_ropa_by_class
from pySMOKEPostProcessor.ropa_by_class import class_members, classify_reactions

kineticFolder = os.path.join("..", "data", "Soot-01", "kinetics")
resultsFolder = os.path.join("..", "data", "Soot-01", "Output")
groupsFile = os.path.join("..", "data", "Soot-01", "rxn_class_groups-soot.txt")

pp = PostProcessor(kineticFolder, resultsFolder)
x = pp.getIndependentVariableProfile()
print(list(pp.km.speciesClassNames()))
print(class_members(pp, "SOOT-PRIMARY-PARTICLES"))

# Classify the reactions once (reaction types missing from the groups file become UNSORTED) and reuse it
rxns_sorted, unlisted = classify_reactions(pp, groupsFile)
print("reaction types not in the groups file:", unlisted)

# Global ROPA of the class, one signed bar per reaction class (mass basis, kg/m3/s)
net = pp.ROPAByClass("SOOT-PRIMARY-PARTICLES", "global", rxns_sorted=rxns_sorted)
print(net["table"])                        # every group: net / production / consumption
print("unclassified share of the flux:", net["unsorted_fraction"])
plot_ropa_by_class(net)

# Production and consumption of each reaction class as separate bars, grouped by the finest label
split = pp.ROPAByClass("SOOT-PRIMARY-PARTICLES", "global", rxns_sorted=rxns_sorted,
                       group_by=("reactiontype",), mode="split", n_bars=12)
plot_ropa_by_class(split)

# Region of the flame, and the local ROPA at one point, side by side
region = pp.ROPAByClass("SOOT-LIQUID-LIKE-PARTICLES", "region", rxns_sorted=rxns_sorted,
                        lower_value=0.1, upper_value=0.4, mode="split")
local = pp.ROPAByClass("SOOT-LIQUID-LIKE-PARTICLES", "local", rxns_sorted=rxns_sorted,
                       local_value=0.2, mode="split")
plot_bars_multiSimulation([region, local])

# normalize=True: bars as fractions of the class's total production
frac = pp.ROPAByClass("SOOT-AGGREGATES-I", "global", rxns_sorted=rxns_sorted, normalize=True)
print(np.round(frac["table"]["net"], 3))

plt.show()
