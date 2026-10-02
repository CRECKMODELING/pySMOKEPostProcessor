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

// Out-of-line ROPA methods for the condensed phase-2 kinetics, liquid and solid
// (kinetics.liquid.xml / kinetics.solid.xml). Not separate classes: these are
// the functions called when heterogeneous_reactions=true and
// data_->phase2Kind() is Liquid or Solid.
//
// Both phases share one state model, taken from the OpenSMOKEpp solvers that write the
// Output.xml (ThermogravimetricAnalysis.hpp / TGAnalysis.hpp):
//   gas species    c_i = P/(R T) * x_i, x_i from the gas masses (mass_over_m0 rows)
//   condensed      c_k = rho * w_k / MW_k, w_k = condensed mass fraction,
//                  rho = <additional> "density" (the liquid / solid density)
// and the kinetics map takes (cGas, cCondensed) as two separate arrays, NOT the single
// ideal-gas vector P/(R T)*x the gas path builds.
// Solid has no ROPA; reaction rates and formation rates work for both.

#include <algorithm>

#include "math/OpenSMOKEUtilities.h"

namespace {

// Concentrations [kmol/m3] at output point i, laid out as the kinetics map expects.
template <class Thermo>
void CondensedConcentrationsAt(const PostProcessorCore& data, const Thermo& thermo,
                               const unsigned int n_gas, const unsigned int i,
                               std::vector<double>& c_gas, std::vector<double>& c_cond) {
  const unsigned int n_tot = static_cast<unsigned int>(data.mass_over_m0.size());
  const unsigned int n_cond = n_tot - n_gas;
  c_gas.assign(n_gas, 0.);
  c_cond.assign(n_cond, 0.);

  const double P_Pa = data.additional[data.index_P][i];
  const double T = data.additional[data.index_T][i];

  // Gas: mole fractions from the gas masses (zero everywhere if there is no gas yet)
  double n_sum = 0.;
  for (unsigned int k = 0; k < n_gas; k++) {
    c_gas[k] = data.mass_over_m0[k][i] / thermo.MW(k);
    n_sum += c_gas[k];
  }
  const double c_tot = P_Pa / PhysicalConstants::R_J_kmol / T;
  for (unsigned int k = 0; k < n_gas; k++) {
    if (n_sum > 0.)
      c_gas[k] = c_tot * c_gas[k] / n_sum;
    else
      c_gas[k] = 0.;
  }

  // Condensed phase
  double m_sum = 0.;
  for (unsigned int k = 0; k < n_cond; k++) m_sum += data.mass_over_m0[n_gas + k][i];
  const double rho = data.additional[data.index_density][i];
  for (unsigned int k = 0; k < n_cond; k++) {
    if (m_sum > 0.)
      c_cond[k] = rho * data.mass_over_m0[n_gas + k][i] / m_sum / thermo.MW(n_gas + k);
    else
      c_cond[k] = 0.;
  }
}

}  // namespace

// Sets T/P, builds the concentrations and evaluates the reaction rates of the loaded
// phase-2 kinetics at point i. Afterwards the map holds the net rates of that point.
// Returns the full (gas + condensed, 0-based) concentration vector.
template <class Thermo, class Kinetics>
static std::vector<double> EvaluateCondensedKinetics(const PostProcessorCore& data,
                                                     Thermo& thermo, Kinetics& kinetics,
                                                     const unsigned int i) {
  const unsigned int n_gas = thermo.number_of_gas_species();
  std::vector<double> c_gas, c_cond;
  CondensedConcentrationsAt(data, thermo, n_gas, i, c_gas, c_cond);

  const double P_Pa = data.additional[data.index_P][i];
  const double T = data.additional[data.index_T][i];
  thermo.SetTemperature(T);
  thermo.SetPressure(P_Pa);
  kinetics.SetTemperature(T);
  kinetics.SetPressure(P_Pa);
  kinetics.ReactionEnthalpiesAndEntropies();
  kinetics.KineticConstants();
  kinetics.ReactionRates(c_gas.data(), c_cond.data());

  std::vector<double> c(c_gas);
  c.insert(c.end(), c_cond.begin(), c_cond.end());
  return c;
}

namespace {

void RequireCondensed(const PostProcessorCore* data, const char* method) {
  if (data->phase2Kind() != Phase2Kind::Liquid &&
      data->phase2Kind() != Phase2Kind::Solid) {
    throw std::invalid_argument(std::string("ROPA::") + method +
                                ": needs liquid or solid kinetics loaded");
  }
  if (!data->IsCondensedPhase()) {
    throw std::invalid_argument(std::string("ROPA::") + method +
                                ": the loaded Output.xml is not a liquid/solid output");
  }
}

}  // namespace

void ROPA::RateOfProductionAnalysis_Liquid(const unsigned int number_of_reactions) {
  if (data_->phase2Kind() == Phase2Kind::Solid) {
    throw std::invalid_argument(
        "ROPA::RateOfProductionAnalysis: ROPA is not available for solid kinetics "
        "(OpenSMOKEpp's solid kinetics map has no rate-of-production analysis)");
  }
  if (data_->phase2Kind() != Phase2Kind::Liquid) {
    throw std::invalid_argument(
        "ROPA::RateOfProductionAnalysis: heterogeneous_reactions=true requires a "
        "PostProcessorCore with liquid kinetics loaded");
  }
  RequireCondensed(data_, "RateOfProductionAnalysis");

  OpenSMOKE::ThermodynamicsMap_Liquid_CHEMKIN& thermo =
      *data_->thermodynamicsMapLiquidXML;
  OpenSMOKE::KineticsMap_Liquid_CHEMKIN& kinetics = *data_->kineticsMapLiquidXML;

  // Output species order == thermodynamics map order (gas first, then liquid)
  if (std::find(data_->string_list_massfractions_sorted.begin(),
                data_->string_list_massfractions_sorted.end(),
                species_) == data_->string_list_massfractions_sorted.end()) {
    throw std::invalid_argument("Please select one of the available species!");
  }
  speciesIsSelected = true;
  const unsigned int index_of_species = data_->SpeciesIndexFromName(species_);

  auto evaluate = [&](const unsigned int point, OpenSMOKE::ROPA_Data& ropa) {
    EvaluateCondensedKinetics(*data_, thermo, kinetics, point);
    kinetics.RateOfProductionAnalysis(ropa);
  };

  RunROPA(number_of_reactions, index_of_species, evaluate);
}

template <class Thermo, class Kinetics>
static void CondensedReactionRates(const PostProcessorCore& data, Thermo& thermo,
                                   Kinetics& kinetics,
                                   const std::vector<unsigned int>& reaction_indices,
                                   const bool sum_rates,
                                   std::vector<double>& sum_of_rates,
                                   std::vector<std::vector<double>>& reaction_rates) {
  const unsigned int n = static_cast<unsigned int>(reaction_indices.size());
  sum_of_rates.assign(data.number_of_abscissas_, 0.);
  reaction_rates.assign(n, std::vector<double>(data.number_of_abscissas_, 0.));

  for (unsigned int k = 0; k < n; k++)
    if (reaction_indices[k] >= kinetics.NumberOfReactions())
      throw std::invalid_argument("Reaction index out of range: " +
                                  std::to_string(reaction_indices[k]));

  for (int i = 0; i < data.number_of_abscissas_; i++) {
    EvaluateCondensedKinetics(data, thermo, kinetics, i);
    const std::vector<double>& r = kinetics.GiveMeReactionRates();  // 0-based, kmol/m3/s
    if (sum_rates) {
      for (unsigned int k = 0; k < n; k++) sum_of_rates[i] += r[reaction_indices[k]];
    } else {
      for (unsigned int k = 0; k < n; k++) reaction_rates[k][i] = r[reaction_indices[k]];
    }
  }
}

void ROPA::GetReactionRates_Liquid(const std::vector<unsigned int>& reaction_indices,
                                   const bool sum_rates) {
  RequireCondensed(data_, "GetReactionRates");
  if (data_->phase2Kind() == Phase2Kind::Liquid) {
    CondensedReactionRates(*data_, *data_->thermodynamicsMapLiquidXML,
                           *data_->kineticsMapLiquidXML, reaction_indices, sum_rates,
                           sumOfRates_, reactionRates_);
  } else {
    CondensedReactionRates(*data_, *data_->kinetics_solid_->thermodynamicsMap(),
                           *data_->kinetics_solid_->kineticsMap(), reaction_indices,
                           sum_rates, sumOfRates_, reactionRates_);
  }
}

template <class Thermo, class Kinetics>
static void CondensedFormationRates(const PostProcessorCore& data, Thermo& thermo,
                                    Kinetics& kinetics, const std::string& species,
                                    const std::string& units, const std::string& type,
                                    std::vector<double>& formation_rates) {
  if (units != "mass" && units != "mole")
    throw std::invalid_argument("Available Formation Rates units are: mole | mass");
  if (type != "net" && type != "production" && type != "destruction" &&
      type != "characteristic-time")
    throw std::invalid_argument(
        "Available Formation Rates types are: net | production | destruction | "
        "characteristic-time");

  const unsigned int k = data.SpeciesIndexFromName(species);  // 0-based, map order
  const unsigned int n_species = static_cast<unsigned int>(data.mass_over_m0.size());
  formation_rates.assign(data.number_of_abscissas_, 0.);

  std::vector<double> P(n_species), D(n_species);
  for (int i = 0; i < data.number_of_abscissas_; i++) {
    const std::vector<double> c = EvaluateCondensedKinetics(data, thermo, kinetics, i);
    kinetics.ProductionAndDestructionRates(P.data(), D.data());  // kmol/m3/s

    if (type == "characteristic-time") {
      formation_rates[i] = c[k] / (D[k] + 1.e-32);
      continue;
    }
    double factor = 1.;
    if (units == "mass") factor = thermo.MW(k);
    if (type == "net")
      formation_rates[i] = factor * (P[k] - D[k]);
    else if (type == "production")
      formation_rates[i] = factor * P[k];
    else
      formation_rates[i] = factor * D[k];
  }
}

void ROPA::GetFormationRates_Liquid(const std::string& specie, const std::string& units,
                                    const std::string& type) {
  RequireCondensed(data_, "GetFormationRates");
  if (data_->phase2Kind() == Phase2Kind::Liquid) {
    CondensedFormationRates(*data_, *data_->thermodynamicsMapLiquidXML,
                            *data_->kineticsMapLiquidXML, specie, units, type,
                            formationRates_);
  } else {
    CondensedFormationRates(*data_, *data_->kinetics_solid_->thermodynamicsMap(),
                            *data_->kinetics_solid_->kineticsMap(), specie, units, type,
                            formationRates_);
  }
}
