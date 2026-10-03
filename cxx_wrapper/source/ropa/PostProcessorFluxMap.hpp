/*-----------------------------------------------------------------------*\
|    ___                   ____  __  __  ___  _  _______                  |
|   / _ \ _ __   ___ _ __ / ___||  \/  |/ _ \| |/ / ____| _     _         |
|  | | | | '_ \ / _ \ '_ \\___ \| |\/| | | | | ' /|  _| _| |_ _| |_       |
|  | |_| | |_) |  __/ | | |___) | |  | | |_| | . \| |__|_   _|_   _|      |
|   \___/| .__/ \___|_| |_|____/|_|  |_|\___/|_|\_\_____||_|   |_|        |
|        |_|                                                              |
|                                                                         |
|   Authors: Timoteo Dinelli <timoteo.dinelli@polimi.it>                  |
|            Edoardo Ramalli <edoardo.ramalli@polimi.it>                  |
|   CRECK Modeling Group <www.creckmodeling.polimi.it>                    |
|   Department of Chemistry, Materials and Chemical Engineering           |
|   Politecnico di Milano                                                 |
|   P.zza Leonardo da Vinci 32, 20133 Milano                              |
|                                                                         |
|-------------------------------------------------------------------------|
|                                                                         |
|   This file is part of OpenSMOKE++ framework.                           |
|                                                                         |
| License                                                                 |
|                                                                         |
|   Copyright(C) 2016-2012  Alberto Cuoci                                 |
|   OpenSMOKE++ is free software: you can redistribute it and/or modify   |
|   it under the terms of the GNU General Public License as published by  |
|   the Free Software Foundation, either version 3 of the License, or     |
|   (at your option) any later version.                                   |
|                                                                         |
|   OpenSMOKE++ is distributed in the hope that it will be useful,        |
|   but WITHOUT ANY WARRANTY; without even the implied warranty of        |
|   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         |
|   GNU General Public License for more details.                          |
|                                                                         |
|   You should have received a copy of the GNU General Public License     |
|   along with OpenSMOKE++. If not, see <http://www.gnu.org/licenses/>.   |
|                                                                         |
\*-----------------------------------------------------------------------*/

namespace pySMOKEPostProcessor {
// F(a -> b) and F(b -> a) come from different reactions, so both can show up in the
// graph. OpenSMOKE only keeps each node's own top edges (its width/threshold pruning), 
// so the opposite flux is asked again for the other node with the pruning switched off. 
// Both directions carry the same n_a*n_b weighting, so subtracting them is consistent. 
// The percentage stays relative to the node's own gross total, as in OpenSMOKE.
template <class FluxMapBase>
void PostProcessorFluxMapT<FluxMapBase>::NetFluxes() {
  if (this->list_of_analyzed_species_.empty()) return;

  std::map<unsigned int, std::map<unsigned int, double> >
      gross;                                   // node -> partner -> flux
  std::map<unsigned int, double> gross_total;  // node -> sum over partners
  const int saved_width = this->max_width_;
  const double saved_threshold = this->min_percentage_threshold_;
  this->max_width_ = std::numeric_limits<int>::max();
  // 0 would stop at the first edge (the loop looks for the first entry below it)
  this->min_percentage_threshold_ = std::numeric_limits<double>::min();

  const std::vector<unsigned int> analyzed = this->list_of_analyzed_species_;
  std::map<unsigned int, std::vector<unsigned int> > kept_indices;
  std::map<unsigned int, std::vector<double> > kept_fluxes;

  for (unsigned int a = 0; a < analyzed.size(); a++) {
    const unsigned int node = analyzed[a];
    std::vector<unsigned int> indices;
    std::vector<double> normal_fluxes;
    std::vector<double> fluxes;
    this->AnalyzeNetFluxes(node, indices, normal_fluxes, fluxes);
    double total = 0.;
    for (unsigned int k = 0; k < indices.size(); k++) {
      gross[node][indices[k]] = fluxes[k];
      total += fluxes[k];
    }
    gross_total[node] = total;
  }

  for (unsigned int a = 0; a < analyzed.size(); a++) {
    const unsigned int node = analyzed[a];
    for (unsigned int e = 0; e < this->global_important_indices_[node].size(); e++) {
      const unsigned int other = this->global_important_indices_[node][e];
      const double own = this->global_important_fluxes_[node][e];
      if (gross.find(other) == gross.end()) {
        std::vector<unsigned int> indices;
        std::vector<double> normal_fluxes;
        std::vector<double> fluxes;
        this->AnalyzeNetFluxes(other, indices, normal_fluxes, fluxes);
        for (unsigned int k = 0; k < indices.size(); k++)
          gross[other][indices[k]] = fluxes[k];
      }
      double opposite = 0.;
      std::map<unsigned int, double>::const_iterator it = gross[other].find(node);
      if (it != gross[other].end()) opposite = it->second;
      const double net = own - opposite;
      if (net > 1.e-12 * own) {
        kept_indices[node].push_back(other);
        kept_fluxes[node].push_back(net);
      }
    }
  }
  this->max_width_ = saved_width;
  this->min_percentage_threshold_ = saved_threshold;

  // Keep only what is still reached from the seed through net edges
  std::set<unsigned int> reached;
  std::queue<unsigned int> frontier;
  reached.insert(analyzed[0]);
  frontier.push(analyzed[0]);
  while (!frontier.empty()) {
    const unsigned int node = frontier.front();
    frontier.pop();
    const std::vector<unsigned int>& next = kept_indices[node];
    for (unsigned int k = 0; k < next.size(); k++) {
      if (reached.insert(next[k]).second) frontier.push(next[k]);
    }
  }

  std::vector<unsigned int> new_list;
  for (unsigned int a = 0; a < analyzed.size(); a++) {
    const unsigned int node = analyzed[a];
    this->global_important_indices_[node].clear();
    this->global_important_normal_fluxes_[node].clear();
    this->global_important_fluxes_[node].clear();
    if (reached.find(node) == reached.end()) continue;
    new_list.push_back(node);
    this->global_important_indices_[node] = kept_indices[node];
    this->global_important_fluxes_[node] = kept_fluxes[node];
    for (unsigned int e = 0; e < kept_fluxes[node].size(); e++)
      this->global_important_normal_fluxes_[node].push_back(kept_fluxes[node][e] /
                                                            gross_total[node] * 100.);
  }
  this->list_of_analyzed_species_ = new_list;
}

template <class FluxMapBase>
void PostProcessorFluxMapT<FluxMapBase>::ComputeFluxAnalysis() {
  for (unsigned int j = 0; j < this->list_of_analyzed_species_.size(); j++) {
    const unsigned int index_j = this->list_of_analyzed_species_[j];
    ComputeValues(index_j, this->global_important_indices_[index_j], this->global_relative_thickness_[index_j],
                  this->global_important_normal_fluxes_[index_j], this->global_important_fluxes_[index_j]);

    for (unsigned int k = 0; k < this->global_important_indices_[index_j].size(); k++) {
      IndexFirstName.push_back(index_j);
      IndexSecondName.push_back(this->global_important_indices_[index_j][k]);
    }
  }
  /* TO BE REMOVED (Testing only)
    std::cout << IndexFirstName.size() << std::endl;
    std::cout << IndexSecondName.size() << std::endl;
    std::cout << ComputedLabelValue.size() << std::endl;
    std::cout << ComputedThicknessValue.size() << std::endl;
    for (unsigned int i=0;i<ComputedThicknessValue.size();i++)
    {
      std::cout << ComputedThicknessValue[i] << std::endl;
    }
  */
}

template <class FluxMapBase>
void PostProcessorFluxMapT<FluxMapBase>::ComputeValues(const unsigned int index_j,
                                                       std::vector<unsigned int>& local_indices,
                                                       std::vector<double>& local_thickness,
                                                       std::vector<double>& local_normal_fluxes,
                                                       std::vector<double>& local_fluxes) {
  for (unsigned int j = 0; j < local_indices.size(); j++) {
    if (this->normal_tags_ == true) {
      if (local_normal_fluxes[j] > 10.)
        std::setprecision(1);
      else if (local_normal_fluxes[j] > 1.)
        std::setprecision(2);
      else if (local_normal_fluxes[j] > 0.1)
        std::setprecision(3);
      else
        std::setprecision(3);

      ComputedLabelValue.push_back(local_normal_fluxes[j]);
    } else {
      std::setprecision(2);
      ComputedLabelValue.push_back(local_fluxes[j]);
    }
    // Thickness
    double thickness;
    if (this->logarithmic_thickness_ == false)
      thickness = 0.5 + 15. * local_thickness[j];
    else
      thickness = 0.5 + 5. * std::max(0., 3. + log10(local_thickness[j]));
    ComputedThicknessValue.push_back(thickness);
  }
}
}  // namespace pySMOKEPostProcessor
