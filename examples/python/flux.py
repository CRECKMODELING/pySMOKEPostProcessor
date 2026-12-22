import sys
from pySMOKEPostProcessor import PostProcessor
from IPython.display import Image, display
import networkx as nx
import os

kineticFolder = os.path.join("..", "data", "ROPA", "kinetics")
resultsFolder = os.path.join("..", "data", "ROPA", "Output")

pp = PostProcessor(kineticFolder, resultsFolder)

# net_flux=False (default): the standard OpenSMOKE++ graph, which can show both a->b and b->a.
# net_flux=True: one arrow per pair of species, with the net flux F(a->b) - F(b->a).
net_flux = False

G = pp.FluxAnalysis(species = "H2", 
                    element = "H", 
                    flux_analysis_type = "destruction", 
                    thickness = "relative", 
                    thickness_log_scale = True, 
                    label_type = "relative", 
                    depth = 1, 
                    width = 3, 
                    threshold = 0.01, 
                    local_value = 0.001,
                    net_flux = net_flux)

display(G)
