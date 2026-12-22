# Sensitivity analysis on solid-phase reactions (BioSMOKE TGA run).
# Coefficients refer to m_i/m0 of the target species (solid or gas).
import os

import matplotlib.pyplot as plt
from pySMOKEPostProcessor.postprocessor import PostProcessor
from pySMOKEPostProcessor.plotting_utilities.bar_plot import plot_bars

kineticFolder = os.path.join("..", "data", "Solid_BioSMOKE", "kinetics")
resultsFolder = os.path.join("..", "data", "Solid_BioSMOKE", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)

for target in ["CELL", "CO"]:
    sens = pp.SensitivityAnalysis(target=target,
                                  sensitivity_type="global",
                                  number_of_reactions=10,
                                  ordering_type="peak-values",
                                  normalization_type="max-value",
                                  heterogeneous_sensitivity=True)
    fig, ax = plot_bars(sens)
    fig.suptitle(target, fontweight="bold")
    fig.set_size_inches(12, 6)
    fig.tight_layout()

plt.show()
