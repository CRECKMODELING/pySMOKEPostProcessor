# Reaction / formation rates of the liquid kinetics and mass profiles.
import os

import matplotlib.pyplot as plt
from pySMOKEPostProcessor.postprocessor import PostProcessor

kineticFolder = os.path.join("..", "data", "Liquid_Droplet", "kinetics")
resultsFolder = os.path.join("..", "data", "Liquid_Droplet", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)
km = pp.kmhet  # KineticMapReader_Liquid
print("Material:", km.materialName(), "| liquid species:", km.condensedSpeciesNames())

t = pp.getIndependentVariableProfile()
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

# m_i / m0 (gas species included)
for sp in km.condensedSpeciesNames() + ["C2H4", "C3H6"]:
    ax1.plot(t / 60, pp.getMassProfile(sp)[1], label=sp)
ax1.set_xlabel("time [min]"); ax1.set_ylabel("m / m0"); ax1.legend()

# Net formation rate of a liquid species [kg/m3/s] and two reaction rates [kmol/m3/s]
rates = pp.GetReactionRates(reaction_index=[1, 3], heterogeneous_reactions=True)
for idx, r in zip([1, 3], rates):
    ax2.plot(t / 60, r, label=km.formattedReactionNameFromIndex(idx)[:40])
ax2.set_xlabel("time [min]"); ax2.set_ylabel("r [kmol/m3/s]"); ax2.legend()

fig.tight_layout()
plt.show()
