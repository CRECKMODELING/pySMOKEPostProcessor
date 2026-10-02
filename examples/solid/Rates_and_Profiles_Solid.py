# Mass profiles, reaction rates and formation rates for the solid kinetics.
# NB: ROPA is not available for solid kinetics (OpenSMOKEpp has no solid ROPA primitive);
# reaction names are rebuilt from the stoichiometry (no reaction-names file for solid).
import os

import matplotlib.pyplot as plt
from pySMOKEPostProcessor.postprocessor import PostProcessor

kineticFolder = os.path.join("..", "data", "Solid_BioSMOKE", "kinetics")
resultsFolder = os.path.join("..", "data", "Solid_BioSMOKE", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)
km = pp.kmhet  # KineticMapReader_Solid
print("Material:", km.materialName(), "| solid species:", km.numberOfCondensedSpecies())

T = pp.getTemperatureProfile()[1]
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(17, 5))

for sp in ["CELL", "CELLA", "CHAR", "LVG", "H2O"]:   # m_i / m0
    ax1.plot(T, pp.getMassProfile(sp)[1], label=sp)
ax1.set_xlabel("T [K]"); ax1.set_ylabel("m / m0"); ax1.legend()

idx = [0, 3]
for i, r in zip(idx, pp.GetReactionRates(reaction_index=idx, heterogeneous_reactions=True)):
    ax2.plot(T, r, label=km.formattedReactionNameFromIndex(i)[:40])
ax2.set_xlabel("T [K]"); ax2.set_ylabel("r [kmol/m3/s]"); ax2.legend()

for sp in ["CO", "CO2", "CH4"]:
    ax3.plot(T, pp.GetFormationRates("net", sp, units="mass", heterogeneous_reactions=True), label=sp)
ax3.set_xlabel("T [K]"); ax3.set_ylabel("net formation rate [kg/m3/s]"); ax3.legend()

fig.tight_layout()
plt.show()
