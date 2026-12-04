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
|   CRECK Modeling Group <http://creckmodeling.chem.polimi.it>            |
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

#include <algorithm>

#include "PostProcessorFluxMap.h"
#include "math/OpenSMOKEUtilities.h"

ROPA::ROPA() {
  ropaType_ = "global";
  species_ = "";
  net_flux_ = false;

  localValue_ = 0;
  upperBound_ = 0;
  lowerBound_ = 0;
}

void ROPA::SetROPAType(const std::string ropaType) {
  if (ropaType != "global" && ropaType != "local" && ropaType != "region")
    throw std::invalid_argument("Available ROPA types are: global | local | region");
  ropaType_ = ropaType;
}

void ROPA::SetSpecies(const std::string species) { species_ = species; }

void ROPA::SetLocalValue(double localValue) { localValue_ = localValue; }

void ROPA::SetLowerBound(double lowerBound) { lowerBound_ = lowerBound; }

void ROPA::SetUpperBound(double upperBound) { upperBound_ = upperBound; }

void ROPA::SetResults(PostProcessorCore* data) {
  if (!data->HasKinetics()) {
    throw std::invalid_argument("ROPA::SetResults: no kinetics mechanism loaded on this PostProcessorCore");
  }
  if (!data->HasOutput()) {
    throw std::invalid_argument("ROPA::SetResults: no simulation output loaded on this PostProcessorCore");
  }
  data_ = data;
}

void ROPA::SetElement(const std::string element) { element_ = element; }

void ROPA::SetThickness(const std::string thickness) {
  if (thickness != "absolute" && thickness != "relative")
    throw std::invalid_argument("Available thickness types are: absolute | relative(%)");
  thickness_ = thickness;
}

void ROPA::SetFluxAnalysisType(const std::string type) {
  if (type != "production" && type != "destruction")
    throw std::invalid_argument("Available flux analysis types are: production | destruction");
  flux_type_ = type;
}

void ROPA::SetWidth(const int width) { width_ = width; }

void ROPA::SetDepth(const int depth) { depth_ = depth; }

void ROPA::SetThreshold(const double threshold) { threshold_ = threshold; }

void ROPA::SetThicknessLogScale(bool thicknesslogscale) { thicknesslogscale_ = thicknesslogscale; }

void ROPA::SetNetFlux(bool net_flux) { net_flux_ = net_flux; }

void ROPA::SetLabelType(std::string type) {
  if (type != "absolute" && type != "relative")
    throw std::invalid_argument("Available label types are: absolute | relative(%)");
  label_type_ = type;
}

// Shared calculator for all ROPA types (local / global / region) of every phase. `evaluate(point, ropa)`
// sets the state of the phase's kinetics at one output point and fills `ropa` (a OpenSMOKE::ROPA_Data).
// Everything else (e.g. getting ROPA location, eventual integration for region/global, merging fw/bw)
//  is phase independent. Fills reactions_/coefficients_.
template <class EvaluatePoint>
void ROPA::RunROPA(const unsigned int number_of_reactions, const unsigned int index_of_species,
                   EvaluatePoint&& evaluate) {
  std::vector<int> reaction_indices;
  std::vector<double> reaction_coefficients;

  if (ropaType_ == "local") {
    unsigned int index = 0;
    for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
      if (data_->additional[0][j] >= localValue_) {
        index = j;
        break;
      }
    }

    OpenSMOKE::ROPA_Data ropa;
    evaluate(index, ropa);

    MergePositiveAndNegativeBars(ropa.production_reaction_indices[index_of_species],
                                 ropa.destruction_reaction_indices[index_of_species],
                                 ropa.production_coefficients[index_of_species],
                                 ropa.destruction_coefficients[index_of_species],
                                 reaction_indices, reaction_coefficients);
  } else {  // Global | Region
    unsigned int index_min = 0;
    unsigned int index_max = data_->number_of_abscissas_ - 1;
    if (ropaType_ == "region") {
      for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
        if (data_->additional[0][j] >= lowerBound_) {
          index_min = j;
          break;
        }
      }
      for (unsigned int j = index_min; j < data_->number_of_abscissas_; j++) {
        if (data_->additional[0][j] >= upperBound_) {
          index_max = j;
          break;
        }
      }
      if (index_min == index_max) {
        if (index_max == data_->number_of_abscissas_ - 1)
          index_min = index_max - 1;
        else
          index_max = index_min + 1;
      }
    }

    std::vector<double> global_production_coefficients;
    std::vector<double> global_destruction_coefficients;
    std::vector<unsigned int> global_production_reaction_indices;
    std::vector<unsigned int> global_destruction_reaction_indices;

    for (unsigned int j = index_min; j <= index_max; j++) {
      OpenSMOKE::ROPA_Data ropa;
      evaluate(j, ropa);

      if (ropa.production_coefficients[index_of_species].size() !=
              ropa.production_reaction_indices[index_of_species].size() ||
          ropa.destruction_coefficients[index_of_species].size() !=
              ropa.destruction_reaction_indices[index_of_species].size()) {
        throw std::invalid_argument("SSS");
      }

      if (j == index_min) {
        global_production_coefficients.resize(
            ropa.production_coefficients[index_of_species].size());
        global_destruction_coefficients.resize(
            ropa.destruction_coefficients[index_of_species].size());
        global_production_reaction_indices = ropa.production_reaction_indices[index_of_species];
        global_destruction_reaction_indices = ropa.destruction_reaction_indices[index_of_species];
      }

      // the lists are accumulated by position: they must be the same at every point
      if (ropa.production_reaction_indices[index_of_species] !=
              global_production_reaction_indices ||
          ropa.destruction_reaction_indices[index_of_species] !=
              global_destruction_reaction_indices) {
        throw std::runtime_error(
            "ROPA: the reactions producing/consuming the species differ between output "
            "points");
      }

      const double dt = TrapezoidWeight(data_->additional[0], j, index_min, index_max);
      for (unsigned int k = 0; k < ropa.production_coefficients[index_of_species].size(); k++)
        global_production_coefficients[k] += dt * ropa.production_coefficients[index_of_species][k];
      for (unsigned int k = 0; k < ropa.destruction_coefficients[index_of_species].size(); k++)
        global_destruction_coefficients[k] +=
            dt * ropa.destruction_coefficients[index_of_species][k];
    }

    MergePositiveAndNegativeBars(global_production_reaction_indices,
                                 global_destruction_reaction_indices,
                                 global_production_coefficients, global_destruction_coefficients,
                                 reaction_indices, reaction_coefficients);
  }

  const unsigned int n = std::min<unsigned int>(number_of_reactions, reaction_coefficients.size());
  coefficients_.resize(n);
  reactions_.resize(n);
  for (unsigned int i = 0; i < n; i++) {
    coefficients_[i] = reaction_coefficients[i];
    reactions_[i] = reaction_indices[i];
  }
}

void ROPA::RateOfProductionAnalysis(const unsigned int number_of_reactions,
                                    const bool heterogeneous_reactions) {
  if (heterogeneous_reactions) {
    if (data_->phase2Kind() == Phase2Kind::Surface) {
      RateOfProductionAnalysis_Surface(number_of_reactions);
    } else if (data_->phase2Kind() == Phase2Kind::Liquid ||
               data_->phase2Kind() == Phase2Kind::Solid) {
      RateOfProductionAnalysis_Liquid(number_of_reactions);  // throws a clear error for solid
    } else {
      throw std::invalid_argument(
          "ROPA::RateOfProductionAnalysis: heterogeneous_reactions=true requires a "
          "PostProcessorCore with surface, liquid or solid kinetics loaded");
    }
    return;
  }
  // heterogeneous_reactions = false

  // Select y variables among the species
  if (std::find(data_->string_list_massfractions_sorted.begin(),
                data_->string_list_massfractions_sorted.end(),
                species_) != data_->string_list_massfractions_sorted.end()) {
    speciesIsSelected = true;
  } else {
    throw std::invalid_argument("Please select one of the available species!");
  }

  unsigned int index_of_species;
  for (unsigned int j = 0; j < data_->thermodynamicsMapXML->NumberOfSpecies(); j++) {
    if (speciesIsSelected == true) {
      if (species_ == data_->string_list_massfractions_sorted[j]) {
        index_of_species = data_->sorted_index[j];
        break;
      }
    }
  }

  OpenSMOKE::OpenSMOKEVectorDouble x(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble omega(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble c(data_->thermodynamicsMapXML->NumberOfSpecies());

  // Evaluates the gas kinetics at one output point and fills the ROPA data.
  auto evaluate = [&](const unsigned int point, OpenSMOKE::ROPA_Data& ropa) {
    // Recovers mass fractions
    for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++)
      omega[k + 1] = data_->omega[k][point];

    // Calculates mole fractions
    double MWmix;
    data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                  omega.GetHandle());

    // Calculates concentrations
    const double P_Pa = data_->additional[data_->index_P][point];
    const double T = data_->additional[data_->index_T][point];
    const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
    Product(cTot, x, &c);

    // Calculates formations rates
    data_->kineticsMapXML->SetTemperature(T);
    data_->kineticsMapXML->SetPressure(P_Pa);
    data_->thermodynamicsMapXML->SetTemperature(T);
    data_->thermodynamicsMapXML->SetPressure(P_Pa);

    data_->kineticsMapXML->KineticConstants();
    data_->kineticsMapXML->ReactionRates(c.GetHandle());

    // Ropa
    data_->kineticsMapXML->RateOfProductionAnalysis(ropa);
  };

  RunROPA(number_of_reactions, index_of_species, evaluate);
}

void ROPA::FluxAnalysis(const bool heterogeneous_reactions) {
  if (heterogeneous_reactions) {
    if (data_->phase2Kind() == Phase2Kind::Surface) {
      FluxAnalysis_Surface();
      return;
    }
    throw std::invalid_argument(
        "ROPA::FluxAnalysis: heterogeneous_reactions=true is only available for surface kinetics");
  }
  // Select y variables among the species
  if (std::find(data_->string_list_massfractions_sorted.begin(),
                data_->string_list_massfractions_sorted.end(),
                species_) != data_->string_list_massfractions_sorted.end()) {
    speciesIsSelected = true;
  } else {
    throw std::invalid_argument("Please select one of the available species!");
  }
  unsigned int index_of_species;
  for (unsigned int j = 0; j < data_->thermodynamicsMapXML->NumberOfSpecies(); j++) {
    if (speciesIsSelected == true) {
      if (species_ == data_->string_list_massfractions_sorted[j]) {
        index_of_species = data_->sorted_index[j];
        break;
      }
    }
  }

  unsigned int index_element;  // = ui.comboBox_Elements->currentIndex();
  std::vector<std::string> elements_names = data_->thermodynamicsMapXML->elements();
  for (unsigned int k = 0; k < elements_names.size(); k++) {
    if (element_ == elements_names[k]) {
      index_element = k;
      break;
    }
  }
  const double n_elements =
      data_->thermodynamicsMapXML->atomic_composition()(index_of_species, index_element);

  if (n_elements == 0.) {
    throw std::invalid_argument("The selected species does not contain the selected element");
  }

  const int max_depth = depth_;
  const int max_width = width_;
  const double min_threshold_percentage = threshold_;

  // Local Analysis (Flux can be done only in when local ropa is available)
  unsigned int index = 0;
  for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
    if (data_->additional[0][j] >= localValue_) {
      index = j;
      break;
    }
  }
  OpenSMOKE::OpenSMOKEVectorDouble x(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble omega(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble c(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble r(data_->kineticsMapXML->NumberOfReactions());

  // Recovers mass fractions
  for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++) {
    omega[k + 1] = data_->omega[k][index];
  }
  // Calculates mole fractions
  double MWmix;
  data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                omega.GetHandle());

  // Calculates concentrations
  const double P_Pa = data_->additional[data_->index_P][index];
  const double T = data_->additional[data_->index_T][index];
  const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
  Product(cTot, x, &c);

  // Calculates formations rates
  data_->kineticsMapXML->SetTemperature(T);
  data_->kineticsMapXML->SetPressure(P_Pa);
  data_->thermodynamicsMapXML->SetTemperature(T);
  data_->thermodynamicsMapXML->SetPressure(P_Pa);

  data_->kineticsMapXML->KineticConstants();
  data_->kineticsMapXML->ReactionRates(c.GetHandle());
  data_->kineticsMapXML->GiveMeReactionRates(r.GetHandle());

  pySMOKEPostProcessor::PostProcessorFluxMap flux_analysis(*data_->thermodynamicsMapXML,
                                                           *data_->kineticsMapXML);
  flux_analysis.SetReactionRates(r.Size(), r.GetHandle());
  RunFluxAnalysis(flux_analysis, index_element, index_of_species);
}

void ROPA::GetReactionRates(std::vector<unsigned int> reaction_indices,
                            const bool sum_rates, const bool heterogeneous_reactions) {
  if (heterogeneous_reactions) {
    if (data_->phase2Kind() == Phase2Kind::Surface) {
      GetReactionRates_Surface(reaction_indices, sum_rates);
    } else if (data_->phase2Kind() == Phase2Kind::Liquid ||
               data_->phase2Kind() == Phase2Kind::Solid) {
      GetReactionRates_Liquid(reaction_indices, sum_rates);
    } else {
      throw std::invalid_argument(
          "ROPA::GetReactionRates: heterogeneous_reactions=true requires a "
          "PostProcessorCore with surface, liquid or solid kinetics loaded");
    }
    return;
  }
  PrepareReactionRates(reaction_indices, data_->kineticsMapXML->NumberOfReactions(),
                       sum_rates);
  {
    OpenSMOKE::OpenSMOKEVectorDouble x(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble omega(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble c(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble r(data_->kineticsMapXML->NumberOfReactions());

    for (unsigned int i = 0; i < data_->number_of_abscissas_; i++) {
      // Recovers mass fractions
      for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++)
        omega[k + 1] = data_->omega[k][i];

      // Calculate mole fractions
      double MWmix;
      data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                    omega.GetHandle());

      // Calculate concentrations
      const double P_Pa = data_->additional[data_->index_P][i];
      const double T = data_->additional[data_->index_T][i];
      const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
      Product(cTot, x, &c);

      // Calculate reaction rates
      data_->kineticsMapXML->SetTemperature(T);
      data_->kineticsMapXML->SetPressure(P_Pa);
      data_->thermodynamicsMapXML->SetTemperature(T);
      data_->thermodynamicsMapXML->SetPressure(P_Pa);

      data_->kineticsMapXML->ReactionRates(c.GetHandle());
      data_->kineticsMapXML->GiveMeReactionRates(r.GetHandle());

      // OpenSMOKEVectorDouble is 1-based
      StoreReactionRates(reaction_indices, i, sum_rates,
                         [&](const unsigned int j) { return r[j + 1]; });
    }
  }
}

void ROPA::PrepareReactionRates(const std::vector<unsigned int>& reaction_indices,
                                const unsigned int number_of_reactions,
                                const bool sum_rates) {
  for (const unsigned int j : reaction_indices)
    if (j >= number_of_reactions)
      throw std::out_of_range("ROPA::GetReactionRates: reaction index out of range: " +
                              std::to_string(j));
  sumOfRates_.assign(data_->number_of_abscissas_, 0.);
  if (sum_rates) {
    reactionRates_.resize(0, 0);
  } else {
    reactionRates_.setZero(reaction_indices.size(), data_->number_of_abscissas_);
  }
}

template <class Rate>
void ROPA::StoreReactionRates(const std::vector<unsigned int>& reaction_indices,
                              const unsigned int point, const bool sum_rates,
                              Rate&& rate) {
  double sum = 0.;
  for (std::size_t k = 0; k < reaction_indices.size(); k++) {
    const double rk = rate(reaction_indices[k]);
    sum += rk;
    if (!sum_rates) reactionRates_(k, point) = rk;
  }
  sumOfRates_[point] = sum;
}

void ROPA::GetFormationRates(std::string specie, std::string units, std::string type,
                             const bool heterogeneous_reactions) {
  if (heterogeneous_reactions) {
    if (data_->phase2Kind() == Phase2Kind::Surface) {
      GetFormationRates_Surface(specie, units, type);
    } else if (data_->phase2Kind() == Phase2Kind::Liquid ||
               data_->phase2Kind() == Phase2Kind::Solid) {
      GetFormationRates_Liquid(specie, units, type);
    } else {
      throw std::invalid_argument(
          "ROPA::GetFormationRates: heterogeneous_reactions=true requires a "
          "PostProcessorCore with surface, liquid or solid kinetics loaded");
    }
    return;
  }
  if (units != "mass" && units != "mole")
    throw std::invalid_argument("Available Formation Rates units are: mole | mass");

  // As for the Reaction Rates keep in mind that AC allow the plot of
  // several species at the same time now let's stay simple one at the time
  // Select y variables among the species
  OpenSMOKE::OpenSMOKEVector<unsigned int> formation_rates_to_plot;
  std::string selected_species = specie;

  {
    unsigned int n_selected_species = 1;
    ChangeDimensions(n_selected_species, &formation_rates_to_plot, true);
    for (unsigned int j = 0; j < n_selected_species; j++) {
      for (unsigned int k = 0; k < data_->string_list_massfractions_sorted.size(); k++) {
        if (selected_species == data_->string_list_massfractions_sorted[k]) {
          formation_rates_to_plot[j + 1] = k;
          break;
        }
      }
    }
  }

  // Calculate the formation rates
  {
    formationRates_.resize(data_->number_of_abscissas_);

    OpenSMOKE::OpenSMOKEVectorDouble P(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble D(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble x(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble omega(data_->thermodynamicsMapXML->NumberOfSpecies());
    OpenSMOKE::OpenSMOKEVectorDouble c(data_->thermodynamicsMapXML->NumberOfSpecies());

    for (unsigned int i = 0; i < data_->number_of_abscissas_; i++) {
      // Recovers mass fractions
      for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++)
        omega[k + 1] = data_->omega[k][i];

      // Calculates mole fractions
      double MWmix;
      data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                    omega.GetHandle());

      // Calculates concentrations
      const double P_Pa = data_->additional[data_->index_P][i];
      const double T = data_->additional[data_->index_T][i];
      const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
      Product(cTot, x, &c);

      // Calculates formations rates
      data_->kineticsMapXML->SetTemperature(T);
      data_->kineticsMapXML->SetPressure(P_Pa);
      data_->thermodynamicsMapXML->SetTemperature(T);
      data_->thermodynamicsMapXML->SetPressure(P_Pa);

      data_->kineticsMapXML->KineticConstants();
      data_->kineticsMapXML->ReactionRates(c.GetHandle());
      data_->kineticsMapXML->ProductionAndDestructionRates(P.GetHandle(),
                                                           D.GetHandle());  // kmol/m3/s

      if (type == "characteristic-time") {
        const unsigned k = data_->sorted_index[formation_rates_to_plot[1]] + 1;
        formationRates_[i] = c[k] / (D[k] + 1.e-32);
      } else {
        if (units == "mass") {
          OpenSMOKE::ElementByElementProduct(P.Size(), P.GetHandle(),
                                             data_->thermodynamicsMapXML->MWs().data(),
                                             P.GetHandle());
          OpenSMOKE::ElementByElementProduct(D.Size(), D.GetHandle(),
                                             data_->thermodynamicsMapXML->MWs().data(),
                                             D.GetHandle());
        }

        const unsigned k = data_->sorted_index[formation_rates_to_plot[1]] + 1;
        if (type == "net")
          formationRates_[i] = P[k] - D[k];
        else if (type == "production")
          formationRates_[i] = P[k];
        else if (type == "destruction")
          formationRates_[i] = D[k];
        else
          throw std::invalid_argument(
              "Available Formation Rates types are: net | production | destruction | "
              "characteristic-time");
      }
    }
  }
}

void ROPA::RateOfProductionAnalysis2D(const unsigned int number_of_reactions,
                                      double local_x, double local_z, double region_low_x,
                                      double region_up_x, double region_low_z,
                                      double region_up_z) {
  // This function is totally inefficent and by far the worst code I have evere written
  // Only meaningful for 2D/3D flame simulations, whose Output.xml carries x-coord/
  // z-coord/volume <additional> columns; a batch-reactor/PFR Output.xml (0D/1D) doesn't,
  // leaving index_x_coord/index_z_coord/index_volume at OutputReader's "-1 (unset)"
  // sentinel - indexing data_->additional with that would be an out-of-bounds read.
  if (data_->index_x_coord == static_cast<unsigned int>(-1) ||
      data_->index_z_coord == static_cast<unsigned int>(-1) ||
      data_->index_volume == static_cast<unsigned int>(-1)) {
    throw std::invalid_argument(
        "ROPA::RateOfProductionAnalysis2D: this Output.xml has no x-coord/z-coord/volume "
        "<additional> columns (only 2D/3D flame simulations do) - 2D ROPA is not "
        "available for this simulation");
  }
  // Select y variables among the species
  if (std::find(data_->string_list_massfractions_sorted.begin(),
                data_->string_list_massfractions_sorted.end(),
                species_) != data_->string_list_massfractions_sorted.end()) {
    speciesIsSelected = true;
  } else {
    throw std::invalid_argument("Please select one of the available species!");
  }

  unsigned int index_of_species;
  for (unsigned int j = 0; j < data_->thermodynamicsMapXML->NumberOfSpecies(); j++) {
    if (speciesIsSelected == true) {
      if (species_ == data_->string_list_massfractions_sorted[j]) {
        index_of_species = data_->sorted_index[j];
        break;
      }
    }
  }

  OpenSMOKE::OpenSMOKEVectorDouble x(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble omega(data_->thermodynamicsMapXML->NumberOfSpecies());
  OpenSMOKE::OpenSMOKEVectorDouble c(data_->thermodynamicsMapXML->NumberOfSpecies());

  std::vector<int> reaction_indices;
  std::vector<double> reaction_coefficients;
  // Local Analysis
  if (ropaType_ == "local") {
    unsigned int index = 0;
    for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
      if (data_->additional[data_->index_x_coord][j] >= local_x &&
          data_->additional[data_->index_z_coord][j] >= local_z) {
        index = j;
        break;
      }
    }
    // Recovers mass fractions
    for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++)
      omega[k + 1] = data_->omega[k][index];

    // Calculates mole fractions
    double MWmix;
    data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                  omega.GetHandle());

    // Calculates concentrations
    const double P_Pa = data_->additional[data_->index_P][index];
    const double T = data_->additional[data_->index_T][index];
    const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
    Product(cTot, x, &c);

    // Calculates formations rates
    data_->kineticsMapXML->SetTemperature(T);
    data_->kineticsMapXML->SetPressure(P_Pa);
    data_->thermodynamicsMapXML->SetTemperature(T);
    data_->thermodynamicsMapXML->SetPressure(P_Pa);

    data_->kineticsMapXML->KineticConstants();
    data_->kineticsMapXML->ReactionRates(c.GetHandle());

    // Ropa
    OpenSMOKE::ROPA_Data ropa;
    data_->kineticsMapXML->RateOfProductionAnalysis(ropa);

    MergePositiveAndNegativeBars(ropa.production_reaction_indices[index_of_species],
                                 ropa.destruction_reaction_indices[index_of_species],
                                 ropa.production_coefficients[index_of_species],
                                 ropa.destruction_coefficients[index_of_species],
                                 reaction_indices, reaction_coefficients);
  }  // Region
  else if (ropaType_ == "region") {
    std::vector<double> global_production_coefficients;
    std::vector<double> global_destruction_coefficients;
    std::vector<unsigned int> global_production_reaction_indices;
    std::vector<unsigned int> global_destruction_reaction_indices;

    unsigned int index_ll;
    unsigned int index_lr;
    unsigned int index_ul;
    unsigned int index_ur;

    for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
      if (data_->additional[data_->index_x_coord][j] >= region_low_x &&
          data_->additional[data_->index_z_coord][j] >= region_low_z) {
        index_ll = j;
        break;
      }
    }

    for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
      if (data_->additional[data_->index_x_coord][j] >= region_low_x &&
          data_->additional[data_->index_z_coord][j] >= region_up_z) {
        index_ul = j;
        break;
      }
    }

    for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
      if (data_->additional[data_->index_x_coord][j] >= region_up_x &&
          data_->additional[data_->index_z_coord][j] >= region_low_z) {
        index_lr = j;
        break;
      }
    }

    for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
      if (data_->additional[data_->index_x_coord][j] >= region_up_x &&
          data_->additional[data_->index_z_coord][j] >= region_up_z) {
        index_ur = j;
        break;
      }
    }
    // TODO ADD CHECK on idices
    // if (index_min == index_max)
    // {
    //     if (index_max == data_->number_of_abscissas_ - 1)
    //         index_min = index_max - 1;
    //     else
    //         index_max = index_min + 1;
    // }
    //

    std::vector<double> volume = data_->additional[data_->index_volume];
    double total_volume;
    for (unsigned int i = 0; i < data_->number_of_abscissas_; i++) {
      if (data_->additional[data_->index_x_coord][i] >=
              data_->additional[data_->index_x_coord][index_ll] &&
          data_->additional[data_->index_x_coord][i] <=
              data_->additional[data_->index_x_coord][index_lr]) {
        if (data_->additional[data_->index_z_coord][i] >=
                data_->additional[data_->index_z_coord][index_ll] &&
            data_->additional[data_->index_z_coord][i] <=
                data_->additional[data_->index_z_coord][index_ul]) {
          total_volume += volume[i];
        }
      }
    }

    int counter = 0;

    for (unsigned int i = 0; i < data_->number_of_abscissas_; i++) {
      if (data_->additional[data_->index_x_coord][i] >=
              data_->additional[data_->index_x_coord][index_ll] &&
          data_->additional[data_->index_x_coord][i] <=
              data_->additional[data_->index_x_coord][index_lr]) {
        if (data_->additional[data_->index_z_coord][i] >=
                data_->additional[data_->index_z_coord][index_ll] &&
            data_->additional[data_->index_z_coord][i] <=
                data_->additional[data_->index_z_coord][index_ul]) {
          // Recovers mass fractions
          for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++)
            omega[k + 1] = data_->omega[k][i];

          // Calculates mole fractions
          double MWmix;
          data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                        omega.GetHandle());

          // Calculates concentrations
          const double P_Pa = data_->additional[data_->index_P][i];
          const double T = data_->additional[data_->index_T][i];
          const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
          Product(cTot, x, &c);

          // Calculates formations rates
          data_->kineticsMapXML->SetTemperature(T);
          data_->kineticsMapXML->SetPressure(P_Pa);
          data_->thermodynamicsMapXML->SetTemperature(T);
          data_->thermodynamicsMapXML->SetPressure(P_Pa);

          data_->kineticsMapXML->KineticConstants();
          data_->kineticsMapXML->ReactionRates(c.GetHandle());

          // Ropa
          OpenSMOKE::ROPA_Data ropa;
          data_->kineticsMapXML->RateOfProductionAnalysis(ropa);

          if (ropa.production_coefficients[index_of_species].size() !=
                  ropa.production_reaction_indices[index_of_species].size() ||
              ropa.destruction_coefficients[index_of_species].size() !=
                  ropa.destruction_reaction_indices[index_of_species].size()) {
            throw std::invalid_argument("SSS");
          }

          if (counter == 0) {
            global_production_coefficients.resize(
                ropa.production_coefficients[index_of_species].size());
            global_destruction_coefficients.resize(
                ropa.destruction_coefficients[index_of_species].size());
            global_production_reaction_indices = ropa.production_reaction_indices[index_of_species];
            global_destruction_reaction_indices =
                ropa.destruction_reaction_indices[index_of_species];
          }

          double integral_contribution = volume[i] / total_volume;

          for (unsigned int k = 0; k < ropa.production_coefficients[index_of_species].size(); k++)
            global_production_coefficients[k] +=
                integral_contribution * ropa.production_coefficients[index_of_species][k];

          for (unsigned int k = 0; k < ropa.destruction_coefficients[index_of_species].size(); k++)
            global_destruction_coefficients[k] +=
                integral_contribution * ropa.destruction_coefficients[index_of_species][k];

          counter += 1;
        }
      }
    }
    MergePositiveAndNegativeBars(
        global_production_reaction_indices, global_destruction_reaction_indices,
        global_production_coefficients, global_destruction_coefficients,
        reaction_indices, reaction_coefficients);
  } else  // Global
  {
    double tmp = 0;
    unsigned int index_min = 0;
    unsigned int index_max = data_->number_of_abscissas_;

    std::vector<double> volume = data_->additional[data_->index_volume];
    // double total_volume = std::accumulate(volume.begin(), volume.end(), 0.0d);
    double total_volume = 0;
    for (unsigned int i = 0; i < volume.size(); i++) {
      total_volume += volume[i];
    }

    std::vector<double> global_production_coefficients;
    std::vector<double> global_destruction_coefficients;
    std::vector<unsigned int> global_production_reaction_indices;
    std::vector<unsigned int> global_destruction_reaction_indices;

    for (unsigned int j = index_min; j < index_max; j++) {
      // Recovers mass fractions
      for (unsigned int k = 0; k < data_->thermodynamicsMapXML->NumberOfSpecies(); k++)
        omega[k + 1] = data_->omega[k][j];

      // Calculates mole fractions
      double MWmix;
      data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                    omega.GetHandle());

      // Calculates concentrations
      const double P_Pa = data_->additional[data_->index_P][j];
      const double T = data_->additional[data_->index_T][j];
      const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
      Product(cTot, x, &c);

      // Calculates formations rates
      data_->kineticsMapXML->SetTemperature(T);
      data_->kineticsMapXML->SetPressure(P_Pa);
      data_->thermodynamicsMapXML->SetTemperature(T);
      data_->thermodynamicsMapXML->SetPressure(P_Pa);

      data_->kineticsMapXML->KineticConstants();
      data_->kineticsMapXML->ReactionRates(c.GetHandle());

      // Ropa
      OpenSMOKE::ROPA_Data ropa;
      data_->kineticsMapXML->RateOfProductionAnalysis(ropa);

      if (ropa.production_coefficients[index_of_species].size() !=
              ropa.production_reaction_indices[index_of_species].size() ||
          ropa.destruction_coefficients[index_of_species].size() !=
              ropa.destruction_reaction_indices[index_of_species].size()) {
        throw std::invalid_argument("SSS");
      }

      if (j == index_min) {
        global_production_coefficients.resize(
            ropa.production_coefficients[index_of_species].size());
        global_destruction_coefficients.resize(
            ropa.destruction_coefficients[index_of_species].size());
        global_production_reaction_indices = ropa.production_reaction_indices[index_of_species];
        global_destruction_reaction_indices = ropa.destruction_reaction_indices[index_of_species];
      }

      double integral_contribution = volume[j] / total_volume;

      for (unsigned int k = 0; k < ropa.production_coefficients[index_of_species].size(); k++)
        global_production_coefficients[k] +=
            integral_contribution * ropa.production_coefficients[index_of_species][k];

      for (unsigned int k = 0; k < ropa.destruction_coefficients[index_of_species].size(); k++)
        global_destruction_coefficients[k] +=
            integral_contribution * ropa.destruction_coefficients[index_of_species][k];
    }

    MergePositiveAndNegativeBars(
        global_production_reaction_indices, global_destruction_reaction_indices,
        global_production_coefficients, global_destruction_coefficients,
        reaction_indices, reaction_coefficients);
  }

  coefficients_.resize(std::min<int>(number_of_reactions, reaction_coefficients.size()));
  reactions_.resize(std::min<int>(number_of_reactions, reaction_coefficients.size()));

  for (int i = 0; i < std::min<int>(number_of_reactions, reaction_coefficients.size()); i++) {
    coefficients_[i] = reaction_coefficients[i];
    reactions_[i] = reaction_indices[i];
  }
}

// Shared by gas and surface: configures the (already constructed) flux map from the
// widget's settings (reaction rates are set by the caller), walks it from index_of_species, and stores the resulting graph.
template <class FluxMap>
void ROPA::RunFluxAnalysis(FluxMap& flux_analysis, const unsigned int index_element,
                           const unsigned int index_of_species) {
  flux_analysis.SetDestructionAnalysis(flux_type_ == "destruction");
  flux_analysis.SetNormalThickness(thickness_ == "relative");
  flux_analysis.SetNormalTags(label_type_ == "relative");
  flux_analysis.SetLogarithmicThickness(thicknesslogscale_);
  flux_analysis.SetMaxDepth(depth_);
  flux_analysis.SetMaxWidth(width_);
  flux_analysis.SetMinPercentageThreshold(threshold_);
  flux_analysis.SetAtom(index_element);

  std::vector<unsigned int> important_indices;
  important_indices.push_back(index_of_species);
  flux_analysis.GloballyAnalyze(important_indices, 0);
  if (net_flux_) flux_analysis.NetFluxes();
  flux_analysis.CalculateThickness();

  flux_analysis.ComputeFluxAnalysis();

  indexFirstName_ = flux_analysis.IndexFirstName;
  indexSecondName_ = flux_analysis.IndexSecondName;
  computedThickness_ = flux_analysis.ComputedThicknessValue;
  computedLabel_ = flux_analysis.ComputedLabelValue;
}
