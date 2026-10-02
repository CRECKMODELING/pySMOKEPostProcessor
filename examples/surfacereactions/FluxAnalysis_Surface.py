import os
from pySMOKEPostProcessor import PostProcessor

kineticFolder = os.path.join("..", "data", "Surface_Data", "kinetics")
resultsFolder = os.path.join("..", "data", "Surface_Data", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)

# Surface reactions only: heterogeneous_reactions=True (same convention as the surface ROPA)
G = pp.FluxAnalysis(species="C(B)",
                    element="C",
                    flux_analysis_type="production",
                    thickness="relative",
                    thickness_log_scale=True,
                    label_type="relative",
                    depth=2,
                    width=4,
                    threshold=0.01,
                    local_value=0.001,
                    heterogeneous_reactions=True)
G.render("flux_surface", format="png", cleanup=True)
print(G.source)
