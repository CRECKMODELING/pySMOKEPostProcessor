/*-----------------------------------------------------------------------*\
|    ___                   ____  __  __  ___  _  _______                  |
|   / _ \ _ __   ___ _ __ / ___||  \/  |/ _ \| |/ / ____| _     _         |
|  | | | | '_ \ / _ \ '_ \\___ \| |\/| | | | | ' /|  _| _| |_ _| |_       |
|  | |_| | |_) |  __/ | | |___) | |  | | |_| | . \| |__|_   _|_   _|      |
|   \___/| .__/ \___|_| |_|____/|_|  |_|\___/|_|\_\_____||_|   |_|        |
|        |_|                                                              |
|                                                                         |
|   Authors: Lorenzo Giardini <lorenzo.giardini@polimi.it>                |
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

// GetReactionRates_Surface, GetFormationRates_Surface.
// These are NOT a separate class: these methods are still part of ROPA,
// just separated to have one file per phase.
void ROPA::RateOfProductionAnalysis_Surface(const unsigned int number_of_reactions) {
  if (data_->phase2Kind() != Phase2Kind::Surface) {
    throw std::invalid_argument(
        "ROPA::RateOfProductionAnalysis: heterogeneous_reactions=true requires a "
        "PostProcessorCore with surface kinetics loaded");
  }

  if (std::find(data_->string_list_massfractions_sorted.begin(),
                data_->string_list_massfractions_sorted.end(),
                species_) != data_->string_list_massfractions_sorted.end()) {
    speciesIsSelected = true;
  } else if (std::find(data_->string_list_surfacefractions_sorted.begin(),
                       data_->string_list_surfacefractions_sorted.end(),
                       species_) != data_->string_list_surfacefractions_sorted.end()) {
    speciesIsSelected = true;
  } else if (std::find(data_->string_list_bulkmasses_sorted.begin(),
                       data_->string_list_bulkmasses_sorted.end(),
                       species_) != data_->string_list_bulkmasses_sorted.end()) {
    speciesIsSelected = true;
  } else {
    throw std::invalid_argument("Please select one of the available species!");
  }

  const unsigned int NSG = data_->thermodynamicsMapSurfaceXML->number_of_gas_species();
  const unsigned int NSS = data_->thermodynamicsMapSurfaceXML->number_of_site_species();
  const unsigned int NSB = data_->thermodynamicsMapSurfaceXML->number_of_bulk_species();

  unsigned int index_of_species;
  bool species_not_found = true;

  {  // Species search (it is probably not particularly efficient...)
    unsigned int dummy_index = 0;
    for (unsigned int j = 0; j < NSG; j++) {
      if (species_ == data_->string_list_massfractions_sorted[j]) {
        dummy_index = data_->sorted_index[j];
        index_of_species = dummy_index;
        species_not_found = false;
        break;
      }
    }

    if (species_not_found == true) {
      for (unsigned int j = 0; j < NSS; j++) {
        if (species_ == data_->string_list_surfacefractions_sorted[j]) {
          dummy_index = data_->sorted_index_surface[j];
          index_of_species = NSG + dummy_index;
          species_not_found = false;
          break;
        }
      }
    }
    if (species_not_found == true) {
      for (unsigned int j = 0; j < NSB; j++) {
        if (species_ == data_->string_list_bulkmasses_sorted[j]) {
          dummy_index = data_->sorted_index_bulk[j];
          index_of_species = NSG + NSS + dummy_index;
          species_not_found = false;
          break;
        }
      }
    }

    if (species_not_found == true) {
      throw std::invalid_argument("Species not found in any phase!");
    }
  }

  OpenSMOKE::OpenSMOKEVectorDouble x(NSG);
  OpenSMOKE::OpenSMOKEVectorDouble omega(NSG);
  OpenSMOKE::OpenSMOKEVectorDouble cGas(NSG);
  OpenSMOKE::OpenSMOKEVectorDouble Z(NSS);
  OpenSMOKE::OpenSMOKEVectorDouble cSurf(NSS);
  OpenSMOKE::OpenSMOKEVectorDouble aBulk(NSB);
  // Important note: in the XML file, and in the ProfilesDatabase file, the bulk
  // variable is massBulk which is the actual evolving variable For kinetics
  // evaluations, however, we consider the solid activity to be equal to 1, which is
  // also the parameter I'm passing to the ROPA function.

  // Evaluates the surface kinetics at one output point and fills the ROPA data.
  auto evaluate = [&](const unsigned int point, OpenSMOKE::ROPA_Data& ropa) {
    const std::vector<double> Gamma = data_->SiteDensities(point);

    for (unsigned int j = 0; j < NSG; j++) omega[j + 1] = data_->omega[j][point];
    for (unsigned int j = 0; j < NSS; j++) Z[j + 1] = data_->Z[j][point];
    // If, in the future, a more complex model accounting for solid activity is
    // introduced, the bulk activity below will have to be changed
    for (unsigned int j = 0; j < NSB; j++) aBulk[j + 1] = 1.;

    // Calculates mole fractions
    double MWmix;
    data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                  omega.GetHandle());

    // Calculates gas-phase concentrations
    const double P_Pa = data_->additional[data_->index_P][point];
    const double T = data_->additional[data_->index_T][point];
    const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
    Product(cTot, x, &cGas);

    // Calculates formations rates
    data_->kineticsMapSurfaceXML->SetTemperature(T);
    data_->kineticsMapSurfaceXML->SetPressure(P_Pa);
    // Why are we setting T,P in thermo map? It does not seem to be used?
    // (In standard ROPA it is the same)
    data_->thermodynamicsMapSurfaceXML->SetTemperature(T);
    data_->thermodynamicsMapSurfaceXML->SetPressure(P_Pa);

    data_->kineticsMapSurfaceXML->KineticConstants();
    data_->kineticsMapSurfaceXML->ReactionRates(cGas.GetHandle(), Z.GetHandle(),
                                                aBulk.GetHandle(), Gamma.data(),
                                                data_->AreaOverVolume(point));
    // Performs ROPA
    data_->kineticsMapSurfaceXML->RateOfProductionAnalysis(ropa);
  };

  RunROPA(number_of_reactions, index_of_species, evaluate);
}

// Flux analysis on the surface reactions, at the local point (like the gas one).
// Only surface reactions are analysed (see FluxAnalysisMap_Surface): species are indexed
// gas, then site, then bulk, so the graph can start from (and reach) any of them.
void ROPA::FluxAnalysis_Surface() {
  const auto& names = data_->thermodynamicsMapSurfaceXML->NamesOfSpecies();
  const auto it_species = std::find(names.begin(), names.end(), species_);
  if (it_species == names.end())
    throw std::invalid_argument("Species not found in any phase!");
  const unsigned int index_of_species = std::distance(names.begin(), it_species);

  const auto& elements = data_->thermodynamicsMapSurfaceXML->elements();
  const auto it_element = std::find(elements.begin(), elements.end(), element_);
  if (it_element == elements.end())
    throw std::invalid_argument("Please select one of the available elements!");
  const unsigned int index_element = std::distance(elements.begin(), it_element);

  if (data_->thermodynamicsMapSurfaceXML->atomic_composition()(index_of_species,
                                                               index_element) == 0.)
    throw std::invalid_argument(
        "The selected species does not contain the selected element");

  // Local point. additional[0] is always the time for surface mechanisms (the coordinate,
  // when meaningful, is a separate column), so localValue_ is always a time [s].
  unsigned int index = 0;
  for (unsigned int j = 0; j < data_->number_of_abscissas_; j++) {
    if (data_->additional[0][j] >= localValue_) {
      index = j;
      break;
    }
  }
  OpenSMOKE::OpenSMOKEVectorDouble r;
  data_->SurfaceReactionRatesAt(index, r);

  pySMOKEPostProcessor::PostProcessorFluxMap_Surface flux_analysis(
      *data_->thermodynamicsMapXML, *data_->kineticsMapXML,
      *data_->thermodynamicsMapSurfaceXML, *data_->kineticsMapSurfaceXML);
  flux_analysis.SetHeterogeneous(true);
  flux_analysis.SetReactionRatesSurface(r.Size(), r.GetHandle());
  RunFluxAnalysis(flux_analysis, index_element, index_of_species);
}

void ROPA::GetReactionRates_Surface(const std::vector<unsigned int>& reaction_indices,
                                    const bool sum_rates) {
  if (data_->phase2Kind() != Phase2Kind::Surface) {
    throw std::invalid_argument(
        "ROPA::GetReactionRates: heterogeneous_reactions=true requires a "
        "PostProcessorCore with surface kinetics loaded");
  }

  const unsigned int NR = data_->kineticsMapSurfaceXML->NumberOfReactions();
  const unsigned int numberOfReactions = reaction_indices.size();
  for (unsigned int k = 0; k < numberOfReactions; k++)
    if (reaction_indices[k] >= NR)
      throw std::out_of_range("ROPA::GetReactionRates: reaction index out of range: " +
                              std::to_string(reaction_indices[k]));

  // Calculate the reaction rates
  {
    sumOfRates_.resize(data_->number_of_abscissas_);
    reactionRates_.resize(numberOfReactions,
                          std::vector<double>(data_->number_of_abscissas_, 1));

    const unsigned int NSG = data_->thermodynamicsMapSurfaceXML->number_of_gas_species();
    const unsigned int NSS = data_->thermodynamicsMapSurfaceXML->number_of_site_species();
    const unsigned int NSB = data_->thermodynamicsMapSurfaceXML->number_of_bulk_species();

    OpenSMOKE::OpenSMOKEVectorDouble x(NSG);
    OpenSMOKE::OpenSMOKEVectorDouble omega(NSG);
    OpenSMOKE::OpenSMOKEVectorDouble cGas(NSG);

    OpenSMOKE::OpenSMOKEVectorDouble Z(NSS);
    OpenSMOKE::OpenSMOKEVectorDouble cSurf(NSS);
    OpenSMOKE::OpenSMOKEVectorDouble aBulk(NSB);

    OpenSMOKE::OpenSMOKEVectorDouble r(NR);

    for (unsigned int idx = 0; idx < data_->number_of_abscissas_; idx++) {
      const std::vector<double> Gamma = data_->SiteDensities(idx);
      // In OpenSMOKE, this is a OpenSMOKEVectorDouble (more general for multiple
      // phases).

      for (unsigned int j = 0; j < NSG; j++) omega[j + 1] = data_->omega[j][idx];
      for (unsigned int j = 0; j < NSS; j++) Z[j + 1] = data_->Z[j][idx];
      for (unsigned int j = 0; j < NSB; j++) aBulk[j + 1] = 1.;
      // If, in the future, a more complex model accounting for solid activity is
      // introduced, this will have to be changed

      // Calculates mole fractions
      double MWmix;
      data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                    omega.GetHandle());
      // Calculates concentrations
      const double P_Pa = data_->additional[data_->index_P][idx];
      const double T = data_->additional[data_->index_T][idx];
      const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
      Product(cTot, x, &cGas);

      OpenSMOKE::ROPA_Data ropa;
      // Calculates formations rates heterogeneous
      data_->kineticsMapSurfaceXML->SetTemperature(T);
      data_->kineticsMapSurfaceXML->SetPressure(P_Pa);
      data_->thermodynamicsMapSurfaceXML->SetTemperature(T);
      data_->thermodynamicsMapSurfaceXML->SetPressure(P_Pa);

      data_->kineticsMapSurfaceXML->ReactionRates(cGas.GetHandle(), Z.GetHandle(),
                                                  aBulk.GetHandle(), Gamma.data(),
                                                  data_->AreaOverVolume(idx));
      data_->kineticsMapSurfaceXML->GiveMeReactionRates(r.GetHandle());

      if (sum_rates) {
        double sum_rate = 0.;
        for (unsigned int k = 0; k < numberOfReactions; k++) {
          double multiplication_factor = 1;
          const unsigned int j = reaction_indices[k] + 1;
          sum_rate += multiplication_factor * r[j];
        }
        sumOfRates_[idx] = sum_rate;
      } else {
        for (unsigned int k = 0; k < numberOfReactions; k++) {
          double multiplication_factor = 1;
          const unsigned int j = reaction_indices[k] + 1;
          reactionRates_[k][idx] = r[j];
        }
      }
    }
  }
}

void ROPA::GetFormationRates_Surface(const std::string& specie, const std::string& units,
                                     const std::string& type) {
  if (data_->phase2Kind() != Phase2Kind::Surface) {
    throw std::invalid_argument(
        "ROPA::GetFormationRates: heterogeneous_reactions=true requires a "
        "PostProcessorCore with surface kinetics loaded");
  }
  if (units != "mass" && units != "mole")
    throw std::invalid_argument("Available Formation Rates units are: mole | mass");

  // As for the Reaction Rates keep in mind that AC allow the plot of
  // several species at the same time now let's stay simple one at the time
  // Select y variables among the species
  OpenSMOKE::OpenSMOKEVector<unsigned int> formation_rates_to_plot;
  std::string selected_species = specie;

  bool species_not_found = true;
  unsigned int phase_of_species = 7;  // 0 for gas, 1 for surface, 2 for bulk

  const unsigned int NSG = data_->thermodynamicsMapSurfaceXML->number_of_gas_species();
  const unsigned int NSS = data_->thermodynamicsMapSurfaceXML->number_of_site_species();
  const unsigned int NSB = data_->thermodynamicsMapSurfaceXML->number_of_bulk_species();

  {
    for (unsigned int j = 0; j < NSG; j++) {
      if (selected_species == data_->string_list_massfractions_sorted[j]) {
        species_not_found = false;
        phase_of_species = 0;
        break;
      }
    }

    if (species_not_found == true) {
      for (unsigned int j = 0; j < NSS; j++) {
        if (selected_species == data_->string_list_surfacefractions_sorted[j]) {
          species_not_found = false;
          phase_of_species = 1;
          break;
        }
      }
    }
    if (species_not_found == true) {
      for (unsigned int j = 0; j < NSB; j++) {
        if (selected_species == data_->string_list_bulkmasses_sorted[j]) {
          species_not_found = false;
          phase_of_species = 2;
          break;
        }
      }
    }

    if (species_not_found == true) {
      throw std::invalid_argument("Species not found in any phase!");
    }

    unsigned int n_selected_species = 1;
    ChangeDimensions(n_selected_species, &formation_rates_to_plot, true);

    if (phase_of_species == 0) {
      for (unsigned int j = 0; j < n_selected_species; j++) {
        for (unsigned int k = 0; k < data_->string_list_massfractions_sorted.size();
             k++) {
          if (selected_species == data_->string_list_massfractions_sorted[k]) {
            formation_rates_to_plot[j + 1] = data_->sorted_index[k];
            break;
          }
        }
      }
    } else if (phase_of_species == 1) {
      for (unsigned int j = 0; j < n_selected_species; j++) {
        for (unsigned int k = 0; k < data_->string_list_surfacefractions_sorted.size();
             k++) {
          if (selected_species == data_->string_list_surfacefractions_sorted[k]) {
            formation_rates_to_plot[j + 1] = NSG + data_->sorted_index_surface[k];
            break;
          }
        }
      }
    } else {
      for (unsigned int j = 0; j < n_selected_species; j++) {
        for (unsigned int k = 0; k < data_->string_list_bulkmasses_sorted.size(); k++) {
          if (selected_species == data_->string_list_bulkmasses_sorted[k]) {
            formation_rates_to_plot[j + 1] = NSG + NSS + data_->sorted_index_bulk[k];
            break;
          }
        }
      }
    }  // base case (exception) with phase_of_species should not be a problem
       // as it is caught by previous checks
  }
  OpenSMOKE::OpenSMOKEVectorDouble P(NSG + NSS + NSB);
  OpenSMOKE::OpenSMOKEVectorDouble D(NSG + NSS + NSB);

  OpenSMOKE::OpenSMOKEVectorDouble x(NSG);
  OpenSMOKE::OpenSMOKEVectorDouble omega(NSG);
  OpenSMOKE::OpenSMOKEVectorDouble cGas(NSG);
  OpenSMOKE::OpenSMOKEVectorDouble Z(NSS);
  OpenSMOKE::OpenSMOKEVectorDouble cSurf(NSS);
  OpenSMOKE::OpenSMOKEVectorDouble aBulk(NSB);

  // Calculate the formation rates
  {
    formationRates_.resize(data_->number_of_abscissas_);

    for (unsigned int index = 0; index < data_->number_of_abscissas_; index++) {
      for (unsigned int j = 0; j < NSG; j++) omega[j + 1] = data_->omega[j][index];

      for (unsigned int j = 0; j < NSS; j++) Z[j + 1] = data_->Z[j][index];

      for (unsigned int j = 0; j < NSB; j++) aBulk[j + 1] = 1.;
      // If, in the future, a more complex model accounting for solid
      // activity is introduced, this will have to be changed

      const std::vector<double> Gamma = data_->SiteDensities(index);
      // Calculates mole fractions
      double MWmix;
      data_->thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                                    omega.GetHandle());

      // Calculates gas-phase concentrations
      const double P_Pa = data_->additional[data_->index_P][index];
      const double T = data_->additional[data_->index_T][index];
      const double cTot = P_Pa / PhysicalConstants::R_J_kmol / T;
      Product(cTot, x, &cGas);

      // Calculates formations rates
      data_->kineticsMapSurfaceXML->SetTemperature(T);
      data_->kineticsMapSurfaceXML->SetPressure(P_Pa);

      data_->thermodynamicsMapSurfaceXML->SetTemperature(T);
      data_->thermodynamicsMapSurfaceXML->SetPressure(P_Pa);

      data_->kineticsMapSurfaceXML->KineticConstants();
      data_->kineticsMapSurfaceXML->ReactionRates(cGas.GetHandle(), Z.GetHandle(),
                                                  aBulk.GetHandle(), Gamma.data(),
                                                  data_->AreaOverVolume(index));
      data_->kineticsMapSurfaceXML->ProductionAndDestructionRates(P.GetHandle(),
                                                                  D.GetHandle());

      if (units == "mass") {
        OpenSMOKE::ElementByElementProduct(
            P.Size(), P.GetHandle(), data_->thermodynamicsMapSurfaceXML->MWs().data(),
            P.GetHandle());
        OpenSMOKE::ElementByElementProduct(
            D.Size(), D.GetHandle(), data_->thermodynamicsMapSurfaceXML->MWs().data(),
            D.GetHandle());
      }

      const unsigned k = formation_rates_to_plot[1] + 1;
      if (type == "net")
        formationRates_[index] = P[k] - D[k];
      else if (type == "production")
        formationRates_[index] = P[k];
      else if (type == "destruction")
        formationRates_[index] = D[k];
      else
        throw std::invalid_argument(
            "Available Heterogeneous Formation Rates types are: net | production | "
            "destruction");
    }
  }
}
