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

SensitivityDataReader::SensitivityDataReader(Phase2Kind phase) : phase_(phase) {}

SensitivityDataReader::~SensitivityDataReader(void) {}

void SensitivityDataReader::SetResults(PostProcessorCore* data) {
  if (!data->HasKinetics()) {
    throw std::invalid_argument(
        "SensitivityDataReader::SetResults: no kinetics mechanism loaded on this PostProcessorCore");
  }
  if (!data->HasOutput()) {
    throw std::invalid_argument(
        "SensitivityDataReader::SetResults: no simulation output loaded on this PostProcessorCore");
  }
  data_ = data;
}

void SensitivityDataReader::ReadParentFile() {
  boost::filesystem::path path_results;
  if (phase_ == Phase2Kind::Surface) {
    path_results = data_->path_folder_results_ / "Sensitivities.Surface.xml";
  } else {
    path_results = data_->path_folder_results_ / "Sensitivities.xml";
  }
  boost::property_tree::read_xml((path_results).string(), xml_main_input);

  {
    std::stringstream stream;
    stream.str(xml_main_input.get<std::string>("opensmoke.variables"));

    stream >> number_of_variables_;

    names_.resize(number_of_variables_);
    local_index_.resize(number_of_variables_);
    global_index_.resize(number_of_variables_);
    for (unsigned int j = 0; j < number_of_variables_; j++) {
      stream >> names_[j];
      stream >> local_index_[j];
      stream >> global_index_[j];
    }
  }

  {
    std::stringstream stream;
    stream.str(xml_main_input.get<std::string>("opensmoke.n-parameters"));

    stream >> number_of_parameters_;
    parameters_.resize(number_of_parameters_);
  }

  {
    std::stringstream stream;
    stream.str(xml_main_input.get<std::string>("opensmoke.constant-parameters"));

    for (unsigned int j = 0; j < number_of_parameters_; j++) stream >> parameters_[j];
  }

  {
    std::stringstream stream;
    stream.str(xml_main_input.get<std::string>("opensmoke.points"));

    stream >> number_of_points_;
  }
  // One coefficient row is written per Output.xml profile point, so the profile length is
  // the reference. The <points> counter is not reliable: the droplet solver never
  // initialises it (Mannaggia a Locaspi).
  number_of_points_ = static_cast<unsigned int>(data_->number_of_abscissas_);

  // Memory allocation
  coefficients_.resize(number_of_parameters_);
  for (unsigned int j = 0; j < number_of_parameters_; j++)
    coefficients_[j].resize(number_of_points_);
  variable_.resize(number_of_points_);

  // Names of reactions
  {
    unsigned int NR;
    std::vector<std::string> reaction_strings;
    if (phase_ == Phase2Kind::Surface) {
      NR = data_->kineticsMapSurfaceXML->NumberOfReactions();
      reaction_strings = data_->reaction_strings_heterogeneous_;
    } else if (phase_ == Phase2Kind::Liquid || phase_ == Phase2Kind::Solid) {
      if (data_->phase2Kind() != phase_) {
        throw std::invalid_argument(std::string("Sensitivity on ") + PhaseName(phase_) +
                                    " kinetics requires kinetics." + PhaseName(phase_) +
                                    ".xml to be loaded");
      }
      NR = data_->phase2Kinetics()->NumberOfReactions();
      reaction_strings = data_->reaction_strings_heterogeneous_;
      if (number_of_parameters_ != NR) {
        throw std::invalid_argument("Sensitivities.xml has " + std::to_string(number_of_parameters_) +
                                    " parameters but the mechanism has " + std::to_string(NR) +
                                    " reactions");
      }
    } else {
      NR = data_->kineticsMapXML->NumberOfReactions();
      reaction_strings = data_->reaction_strings_;
    }

    string_list_reactions_.reserve(number_of_parameters_);

    for (unsigned int j = 0; j < number_of_parameters_; j++) {
      if (j + 1 <= NR) {
        std::stringstream index;
        index << j + 1;
        std::string tmp = "R" + index.str() + ": " + reaction_strings[j];
        string_list_reactions_.push_back(tmp);
      } else {
        unsigned int local_index = j + 1 - NR;

        // Fall-off/CABR reactions only exist in the gas-phase
        // Technically, surface has like coverage, stick, etc...
        // This should not matter for liquid & solid
        if (phase_ == Phase2Kind::None) {
          if (local_index <= data_->kineticsMapXML->NumberOfFallOffReactions()) {
            unsigned int global_index =
                data_->kineticsMapXML->IndicesOfFalloffReactions()[local_index - 1];
            std::stringstream index;
            index << global_index;
            std::string tmp = "R" + index.str() +
                              "(inf): " + data_->reaction_strings_[global_index - 1];
            string_list_reactions_.push_back(tmp);
          } else {
            unsigned int global_index =
                data_->kineticsMapXML->IndicesOfCabrReactions()
                    [local_index - data_->kineticsMapXML->NumberOfFallOffReactions() - 1];
            std::stringstream index;
            index << global_index;
            std::string tmp = "R" + index.str() +
                              "(inf): " + data_->reaction_strings_[global_index - 1];
            string_list_reactions_.push_back(tmp);
          }
        }
      }
    }
  }
}

void SensitivityDataReader::ReadFromChildFile(const std::string name) {
  std::string local_name;
  if (phase_ == Phase2Kind::Surface) {
    local_name = "Sensitivities.Surface." + name + ".xml";
  } else {
    local_name = "Sensitivities." + name + ".xml";
  }

  boost::property_tree::ptree ptree;
  try {
    boost::filesystem::path path_file = data_->path_folder_results_ / local_name;
    boost::property_tree::read_xml((path_file).string(), ptree);
  } catch (...) {
    throw std::invalid_argument("The file named " + local_name +
                                " is not present in the output folder: select another species");
  }

  boost::optional<boost::property_tree::ptree&> child =
      ptree.get_child_optional("opensmoke.coefficients");

  if (!child) {
    throw std::invalid_argument("Corrupted xml file: missing the coefficients leaf in " + local_name);
  } else {
    std::stringstream stream;
    stream.str(ptree.get<std::string>("opensmoke.coefficients"));

    for (unsigned int i = 0; i < number_of_points_; i++)
      for (unsigned int j = 0; j < number_of_parameters_; j++)
        if (!(stream >> coefficients_[j][i]))
          throw std::invalid_argument("The coefficients of " + local_name +
                                      " do not match the Output.xml profile length (" +
                                      std::to_string(number_of_points_) + " points x " +
                                      std::to_string(number_of_parameters_) + " parameters)");
  }

  for (unsigned int j = 0; j < number_of_variables_; j++)
    if (names_[j] == name) {
      current_local_index_ = j;
      break;
    }

  if (name == "temperature")
    variable_ = data_->additional[data_->index_T];
  else if (name == "density")
    variable_ = data_->additional[data_->index_density];
  else if (name == "velocity")
    variable_ = data_->additional[data_->index_velocity];
  else if (name == "mass-flow-rate")
    variable_ = data_->additional[data_->index_mass_flow_rate];
  else if (phase_ == Phase2Kind::Liquid || phase_ == Phase2Kind::Solid) {
    // The solvers' coefficients are d(m_i/m0)/dparameter: normalise against m_i/m0
    variable_ = data_->mass_over_m0[data_->SpeciesIndexFromName(name)];
  } else {
    // recognizing the target: gas species first, then (surface layout) site and bulk species
    unsigned int species_index = 0;
    bool found = false;
    for (unsigned int j = 0; j < data_->string_list_massfractions_sorted.size(); j++)
      if (name == data_->string_list_massfractions_sorted[j]) {
        species_index = data_->sorted_index[j];
        found = true;
        break;
      }

    if (found) {
      // from mass to mole fractions (gas-phase species)
      for (unsigned int i = 0; i < number_of_points_; i++)
        variable_[i] = data_->omega[species_index][i] *
                       data_->additional[data_->index_MW][i] /
                       data_->mw_species_[species_index];
    } else if (phase_ == Phase2Kind::Surface) {
      // site species: coefficients refer to the site fractions
      for (unsigned int j = 0; j < data_->string_list_surfacefractions_sorted.size(); j++)
        if (name == data_->string_list_surfacefractions_sorted[j]) {
          variable_ = data_->Z[data_->sorted_index_surface[j]];
          found = true;
          break;
        }
      // bulk species: the solver's coefficients refer to the TOTAL bulk mass [kg], while
      // Output.xml only stores the mass per unit area [kg/m2] and no area/volume column.
      // Normalising against the specific mass therefore rescales every reaction by the
      // same factor A (exact for constant area): the ranking is unchanged, but the
      // absolute values are off by A. They can drift slightly if the effective area
      // varies in time (roughness, soot deposition).
      if (!found)
        for (unsigned int j = 0; j < data_->string_list_bulkmasses_sorted.size(); j++)
          if (name == data_->string_list_bulkmasses_sorted[j]) {
            variable_ = data_->massBulk[data_->sorted_index_bulk[j]];
            found = true;
            break;
          }
    }
    if (!found) throw std::invalid_argument("Unknown sensitivity target: " + name);
  }
}

// zero-based
std::vector<double> SensitivityDataReader::NormalizedProfile(const unsigned int index,
                                                              bool local_normalization) {
  std::vector<double> profile = coefficients_[index];
  if (local_normalization == true) {
    const double local_threshold = 1.e-16;

    for (unsigned int i = 0; i < number_of_points_; i++)
      if (fabs(variable_[i]) > local_threshold)
        profile[i] *= parameters_[index] / variable_[i];
      else
        profile[i] = 0.;
  } else {
    double normalization_coefficient = -1.e100;
    for (unsigned int i = 0; i < number_of_points_; i++)
      if (fabs(variable_[i]) > normalization_coefficient)
        normalization_coefficient = fabs(variable_[i]);

    const double normalization_coefficient_threshold = 1.e-100;
    if (normalization_coefficient > normalization_coefficient_threshold)
      for (unsigned int i = 0; i < number_of_points_; i++)
        profile[i] *= parameters_[index] / normalization_coefficient;
    else
      for (unsigned int i = 0; i < number_of_points_; i++) profile[i] = 0.;
  }

  return profile;
}

// zero-based
double SensitivityDataReader::NormalizedProfile(const unsigned int index, bool local_normalization,
                                                 unsigned int point) {
  if (local_normalization == true) {
    const double local_threshold = 1.e-16;

    if (fabs(variable_[point]) > local_threshold)
      return coefficients_[index][point] * parameters_[index] / variable_[point];
    else
      return 0.;
  } else {
    double normalization_coefficient = -1e100;
    for (unsigned int i = 0; i < number_of_points_; i++)
      if (fabs(variable_[i]) > normalization_coefficient)
        normalization_coefficient = fabs(variable_[i]);

    const double normalization_coefficient_threshold = 1.e-100;
    if (normalization_coefficient > normalization_coefficient_threshold)
      return coefficients_[index][point] * parameters_[index] / normalization_coefficient;
    else
      return 0.;
  }
}

void SensitivityDataReader::ReactionsReset() {
  // Fill the reaction indices
  current_coarse_index_.resize(number_of_parameters_);
  for (unsigned int j = 0; j < number_of_parameters_; j++) current_coarse_index_[j] = j + 1;
}

void SensitivityDataReader::ReactionsCoarsening(const double threshold) {
  // Fill the reaction indices
  std::vector<unsigned int> total_indices(number_of_parameters_);
  for (unsigned int j = 0; j < number_of_parameters_; j++) total_indices[j] = j + 1;

  // Evaluates the coefficients
  std::vector<double> total_coefficients(number_of_parameters_);
  std::vector<double> profile(data_->number_of_abscissas_);
  for (unsigned int j = 0; j < number_of_parameters_; j++) {
    profile = NormalizedProfile(j, false);

    double max_value = -1.e100;
    unsigned int max_index = 0;
    for (unsigned int i = 0; i < data_->number_of_abscissas_; i++)
      if (fabs(profile[i]) > max_value) {
        max_value = fabs(profile[i]);
        max_index = i;
      }
    total_coefficients[j] = profile[max_index];
  }

  // Reorder the coefficients
  std::vector<int> indices;
  std::vector<double> coefficients;
  MergeBars(total_indices, total_coefficients, indices, coefficients);

  current_coarse_index_.resize(0);
  if (fabs(coefficients[0]) > 0.) {
    for (unsigned int j = 0; j < number_of_parameters_; j++) {
      if (fabs(coefficients[j]) / fabs(coefficients[0]) > threshold)
        current_coarse_index_.push_back(indices[j]);
      else
        break;
    }
  }
}
