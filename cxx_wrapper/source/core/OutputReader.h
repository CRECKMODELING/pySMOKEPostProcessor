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

#ifndef OUTPUTREADER_H
#define OUTPUTREADER_H

#include <Eigen/Sparse>
#include <unordered_map>

#include "Utilities.h"

// Reader for the file Output.xml: T/P/MW/species profiles, <additional>
// columns, and species profiles.
// ReadOutput/Prepare/PrepareHeterogeneous never touch anything from the
// kinetics*.xml, which is what allows UpdateOutput to exist.
// PostProcessors may be built using Output.xml only if profiles are the
// required variable. It is recommended to build with kinetics anyway.
// A mechanism has gas + at most one heterogeneous phase kinetics,
// OpenSMOKE (v0.25) gives an error at mechanism compilation time
// if two heterogeneous phases are selected.
// LoadKinetics auto-detects this by which kinetics file is present 
// (kinetics.surface.xml / kinetics.liquid.xml / kinetics.solid.xml)
// and records which one here.
enum class Phase2Kind { None, Surface, Liquid, Solid };

// The phase as a name: "gas" (None), "surface", "liquid", "solid". This is the only form in
// which the phase crosses to Python (the enum itself is not exposed).
inline const char* PhaseName(const Phase2Kind phase) {
  switch (phase) {
    case Phase2Kind::Surface: return "surface";
    case Phase2Kind::Liquid: return "liquid";
    case Phase2Kind::Solid: return "solid";
    default: return "gas";
  }
}
inline Phase2Kind PhaseFromName(const std::string& name) {
  if (name == "gas") return Phase2Kind::None;
  if (name == "surface") return Phase2Kind::Surface;
  if (name == "liquid") return Phase2Kind::Liquid;
  if (name == "solid") return Phase2Kind::Solid;
  throw std::invalid_argument("Unknown phase \"" + name +
                              "\": use gas, surface, liquid or solid");
}

// The same value says which species layout the Output.xml of that mechanism carries. It is
// always stated using the phase: from the kinetics folder when there is one,
// else from PostProcessor's heterogeneous_phase argument. 
// The layouts differ in the species tags the solvers write:
//   None    (gas)  <mass-fractions>             gas species mass fractions
//   Surface <gas-mass-fractions> + <surface-moles-fractions> + <bulk-masses>
//   Liquid  <mass-fractions> + trailing <mass>  gas+liquid species (gas columns are 0,
//                                               liquid columns = liquid mass fractions);
//                                               <mass> = absolute kg per species
//   Solid   <mass> only                         gas+solid species, columns = mass_i/m0
class OutputReader {
 public:
  OutputReader(void);
  ~OutputReader(void);

  bool ReadOutput(const std::string& folder_name, Phase2Kind phase);

  // Re-reads a different Output.xml, reusing the layout of the
  // last ReadOutput call. Requires ReadOutput to have already succeeded once.
  bool UpdateOutput(const std::string& folder_name);

  void Prepare(const std::string& species_tag = "mass-fractions");
  void PrepareHeterogeneous();

  void SpeciesCoarsening(const double threshold);

  bool HasOutput() const { return is_output_available_; }

  const std::vector<double>& mwSpecies() const { return mw_species_; }
  const std::vector<std::string>& speciesNames() const { return species_names_unsorted_; }
  int SpeciesIndexFromName(const std::string& name) const;

  // Returns (independent_variable, profile) for one species. basis is "mass" or "mole"
  // for mass fractions or mole fractions of gas species. Surface layout: site species
  // give their site fraction and bulk species their mass per unit area [kg/m2], whatever
  // basis.
  std::pair<std::vector<double>, std::vector<double>> GetSpeciesProfile(
      const std::string& name, const std::string& basis) const;

  // Liquid/Solid layouts: (independent_variable, mass_i/m0) for one species (see mass_over_m0).
  std::pair<std::vector<double>, std::vector<double>> GetMassOverM0Profile(
      const std::string& name) const;

  // additional[0] column, corresponding to either time or axial coordinate.
  // This is the column you work with when calling local/region ROPA/Sensitivity.
  const std::vector<double>& GetIndependentVariableProfile() const;
  // Header of that column as written in <additional>, e.g. "time [s]".
  const std::string& IndependentVariableName() const { return string_list_additional.at(0); }

  // Looks up a named <additional> column.
  // Shared implementation for functions like GetTemperatureProfile,
  // GetPressureProfile, etc.
  const std::vector<double>& AdditionalProfile(const std::string& key) const;

  // Surface layout: area over volume [1/m] at one output point, required by the surface
  // kinetics (KineticsMap_Surface_CHEMKIN::ReactionRates). Throws if the column is
  // missing.
  double AreaOverVolume(const unsigned int point) const;

  // Surface layout: site densities [kmol/m2] of all the site phases at one output point
  // (0-based phase index, as expected by KineticsMap_Surface_CHEMKIN::ReactionRates).
  std::vector<double> SiteDensities(const unsigned int point) const;

  int number_of_abscissas_;
  int number_of_ordinates_;

  std::vector<int> column_index_of_massfractions_profiles;
  std::vector<std::string> string_list_additional;
  std::vector<int> list_of_conversion_species_;

  std::vector<std::string> string_list_massfractions_sorted;
  std::vector<int> sorted_index;
  std::vector<int> current_sorted_index;
  std::vector<double> sorted_max;

  std::vector<std::vector<double>> omega;
  std::vector<std::vector<double>> additional;

  unsigned int index_T;
  unsigned int index_P;
  unsigned int index_MW;
  unsigned int index_density;
  unsigned int index_velocity;
  unsigned int index_mass_flow_rate;
  unsigned int index_volume;

  unsigned int index_x_coord;
  unsigned int index_z_coord;
  unsigned int index_coordinate;  // surface reactors: coordinate [m] (0 for Batch/PSR)

  // Surface-specific properties and quantities
  std::vector<std::vector<double>> Z;
  std::vector<std::vector<double>> massBulk;
  unsigned int index_area_over_volume;
  // Site densities [kmol/m2]: one <additional> column per site phase ("Surface-<phase>"),
  // in the order written by the solver, i.e. the order of the phases in the surface
  // thermo map
  std::vector<unsigned int> indices_of_site_densities;
  std::vector<std::string> site_phase_names;
  std::vector<int> column_index_of_surfacefractions_profiles;
  std::vector<int> column_index_of_bulkmasses_profiles;
  std::vector<std::string> string_list_surfacefractions_sorted;
  std::vector<std::string> string_list_bulkmasses_sorted;
  std::vector<int> sorted_index_surface;
  std::vector<int> current_sorted_index_surface;
  std::vector<double> sorted_max_surface;
  std::vector<int> sorted_index_bulk;
  std::vector<int> current_sorted_index_bulk;
  std::vector<double> sorted_max_bulk;
  unsigned int number_of_gas_species;
  unsigned int number_of_surface_species;
  unsigned int number_of_bulk_species;

  // Liquid/Solid layouts only. mass_over_m0[i][point] = mass of species i (all species,
  // gas first then condensed) / initial condensed-phase mass, i.e. the variable the
  // solvers' sensitivity coefficients refer to. Liquid: from the <mass> block with m0 =
  // total liquid mass at the first point. Solid: already the profile column (m0 itself is
  // not stored in Output.xml).
  std::vector<std::vector<double>> mass_over_m0;
  double initial_condensed_mass_;  // m0 [kg] (liquid); 1 for solid (not available)
  Phase2Kind phase() const { return phase_; }
  bool IsCondensedPhase() const {
    return phase_ == Phase2Kind::Liquid || phase_ == Phase2Kind::Solid;
  }

  std::vector<double> mw_species_;  
                // Note: for now, saving only the gas-phase molecular weights.
                // Since surface species are already saved in molar fractions, and
                // bulk species are in mass, but their activity is 1, no need to save
                // their MW (no use for it) Maybe, in different phases it is required
                // to save those.

  boost::property_tree::ptree xml_main_input;

  bool iSensitivityEnabled_;
  bool iSensitivityHeterogeneousEnabled_;

  // Folder of kinetic mechanism and output are the same for heterogeneous mechanisms, 
  // no need to duplicate.
  boost::filesystem::path path_folder_results_;


 private:
  Phase2Kind phase_;
  void RequireTags(Phase2Kind phase) const;  // clear error if the file is another layout
  void PrepareCondensed();  // post-step of Prepare() for the liquid layout
  bool is_output_available_;

  // Species names in original (unsorted) declaration order - i.e. the same
  // order as omega[]/mw_species_ rows. string_list_massfractions_sorted above
  // is the *sorted* view used for display; this is the lookup-by-index one.
  std::vector<std::string> species_names_unsorted_;
  std::unordered_map<std::string, int> species_index_by_name_;

  // Reads the <t-p-mw> leaf (homogeneous layouts only) 
  // PrepareHeterogeneous() does not use it anymore.
  void ReadTPMW();

  // Species sorting, moved to a function for reusability across
  // Prepare and PrepareHeterogeneous
  void SortAndIndexSpecies(const std::vector<std::string>& unsorted,
                           std::vector<std::string>& sorted,
                           std::vector<int>& sorted_index) const;
};

#include "OutputReader.hpp"
#endif  // OUTPUTREADER_H
