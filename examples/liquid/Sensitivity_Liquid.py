# Sensitivity analysis on liquid-phase reactions. Coefficients refer to m_i/m0 of the
# target (liquid or gas species: here the evolved C2H4 and the liquid NC30H60(L)).
import os

import matplotlib.pyplot as plt
from pySMOKEPostProcessor.postprocessor import PostProcessor
from pySMOKEPostProcessor.plotting_utilities.bar_plot import plot_bars

kineticFolder = os.path.join("..", "data", "Liquid_Droplet", "kinetics")
resultsFolder = os.path.join("..", "data", "Liquid_Droplet", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)

for target in ["C2H4", "NC30H60(L)"]:
    sens = pp.SensitivityAnalysis(target=target,
                                  sensitivity_type="global",
                                  number_of_reactions=6,
                                  ordering_type="peak-values",
                                  normalization_type="max-value",
                                  heterogeneous_sensitivity=True)
    fig, ax = plot_bars(sens)
    fig.suptitle(target, fontweight="bold")
    fig.set_size_inches(12, 5)
    fig.tight_layout()

plt.show()
