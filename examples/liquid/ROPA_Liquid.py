# Rate of Production Analysis on liquid-phase reactions (MicrogravityDroplet / TGA run).
# The Output.xml lists gas + liquid species; liquid columns are liquid mass fractions.
import os

import matplotlib.pyplot as plt
from pySMOKEPostProcessor.postprocessor import PostProcessor
from pySMOKEPostProcessor.plotting_utilities.bar_plot import plot_bars

kineticFolder = os.path.join("..", "data", "Liquid_Droplet", "kinetics")
resultsFolder = os.path.join("..", "data", "Liquid_Droplet", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)

target_species = "NC30H60(L)"

# Liquid reactions are selected with heterogeneous_reactions=True
ropa = pp.RateOfProductionAnalysis(species=target_species,
                                   ropa_type="global",
                                   number_of_reactions=8,
                                   heterogeneous_reactions=True)
fig, ax = plot_bars(ropa)
fig.suptitle(target_species, fontweight="bold")
fig.set_size_inches(12, 6)
fig.tight_layout()

plt.show()
