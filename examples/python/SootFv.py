import os

import matplotlib.pyplot as plt

from pySMOKEPostProcessor import PostProcessor

kineticFolder = os.path.join("..", "data", "Soot-01", "kinetics")
resultsFolder = os.path.join("..", "data", "Soot-01", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)

# ---------------------------------------------------------------------------
# Soot volume fraction fv [-] along the abscissa: getFvSootProfile() sums, at
# every abscissa point, (1/rho_BIN) * mass_BIN.
# This is the same as OpenSMOKE; the definition is VSoot/VTot
# ---------------------------------------------------------------------------
x, fv = pp.getFvSootProfile(min_section=5)

fig, ax = plt.subplots(figsize=(7.2, 5.0))
ax.plot(x, fv, "-")
ax.set_xlabel("axial coordinate [cm]")
ax.set_ylabel(r"$f_v$ [-]")
ax.set_yscale("log")
ax.set_title("Soot volume fraction")
fig.tight_layout()

# ---------------------------------------------------------------------------
# The same fv split by soot species class (needs <SpeciesClasses> in kinetics.xml):
# one column per class (SOOT-LIQUID-LIKE-PARTICLES, SOOT-PRIMARY-PARTICLES, ...), which
# add up to the total above. as_dataframe=False gives (x, fv[class, point], class_names).
# ---------------------------------------------------------------------------
df = pp.getFvProfileByClass(as_dataframe=True, min_section=5)
x_name = df.columns[0]          # independent variable, named as in the Output

fig2, ax2 = plt.subplots(figsize=(7.2, 5.0))
for class_name in df.columns[1:]:
    ax2.plot(df[x_name], df[class_name], label=class_name)
ax2.plot(x, fv, "k--", label="total")
ax2.set_xlabel(x_name)
ax2.set_ylabel(r"$f_v$ [-]")
ax2.set_yscale("log")
ax2.set_title("Soot volume fraction by class")
ax2.legend()
fig2.tight_layout()
plt.show()
