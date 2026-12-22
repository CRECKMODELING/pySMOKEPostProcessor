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

#include <cstdlib>
#include <cmath>

ProfilesDatabase::ProfilesDatabase(void) {
  iSensitivityEnabled_ = false;
  iROPAEnabled_ = false;
  is_kinetics_available_ = false;

  index_density = -1;
  index_velocity = -1;
  index_mass_flow_rate = -1;
}

ProfilesDatabase::~ProfilesDatabase(void) {}

bool ProfilesDatabase::ReadKineticMechanism(const std::string& folder_name) {
  path_folder_mechanism_ = folder_name;
  boost::filesystem::path path_mechanism = path_folder_mechanism_ / "kinetics.xml";

  if (!boost::filesystem::exists(path_mechanism)) {
    throw std::invalid_argument(
        "The folder of the kinetic mechanism does not contains any kinetics.xml!"
    );
  }

  // Read from file
  {
    boost::property_tree::ptree ptree;
    boost::property_tree::read_xml((path_mechanism).string(), ptree);

    thermodynamicsMapXML = new OpenSMOKE::ThermodynamicsMap_CHEMKIN(ptree, false);
    kineticsMapXML = new OpenSMOKE::KineticsMap_CHEMKIN(*thermodynamicsMapXML, ptree, false);
  }

  if (thermodynamicsMapXML->NumberOfSpecies() == omega.size()) {
    iROPAEnabled_ = true;
  } else {
    throw std::invalid_argument(
        "Output.xml file contains only a subset of the total species in the kinetic mechanism"
    );
  }

  // Read the reaction strings
  {
    std::string local_name = "reaction_names.xml";
    boost::filesystem::path path_reaction_names = path_folder_mechanism_ / local_name;

    if (!boost::filesystem::exists(path_reaction_names)) {
      throw std::invalid_argument("Kinetic folder does not contain the reaction_names.xml file");
    }

    {
      boost::property_tree::ptree ptree;
      boost::property_tree::read_xml((path_reaction_names).string(), ptree);

      // Names of reactions
      {
        std::stringstream stream;
        stream.str(ptree.get<std::string>("opensmoke.reaction-names"));

        reaction_strings_.reserve(kineticsMapXML->NumberOfReactions());
        for (unsigned int j = 0; j < kineticsMapXML->NumberOfReactions(); j++) {
          std::string reaction_string;
          stream >> reaction_string;
          reaction_strings_.push_back(reaction_string);
        }
      }
    }
  }

  is_kinetics_available_ = true;

  return true;
}

bool ProfilesDatabase::ReadFileResults(const std::string& folder_name) {
  path_folder_results_ = folder_name;
  boost::filesystem::path path_results = path_folder_results_ / "Output.xml";

  if (!boost::filesystem::exists(path_results)) {
    throw std::invalid_argument("Output folder does not contain the Output.xml file");
  }

  boost::property_tree::read_xml((path_results).string(), xml_main_input);

  Prepare();

  boost::filesystem::path path_sensitivities = path_folder_results_ / "Sensitivities.xml";
  if (boost::filesystem::exists(path_sensitivities)) iSensitivityEnabled_ = true;

  return true;
}

void ProfilesDatabase::Prepare() {
  // Indices of T, P and MW
  {
    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.t-p-mw");

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.t-p-mw"));
      stream >> index_T;
      stream >> index_P;
      stream >> index_MW;
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the t - p - mw leaf");
    }
  }

  // Additional
  {
    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.additional");

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.additional"));

      unsigned int number_of_additional_profiles;
      stream >> number_of_additional_profiles;

      string_list_additional.reserve(number_of_additional_profiles);

      for (unsigned int j = 0; j < number_of_additional_profiles; j++) {
        std::string unit;
        std::string dummy;
        stream >> dummy;
        stream >> unit;
        string_list_additional.push_back(dummy + " " + unit);

        if (dummy == "density") index_density = j;
        if (dummy == "velocity") index_velocity = j;
        if (dummy == "mass-flow-rate") index_mass_flow_rate = j;
        if (dummy == "x-coord") index_x_coord = j;
        if (dummy == "z-coord") index_z_coord = j;
        if (dummy == "volume") index_volume = j;

        stream >> dummy;
      }
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the additional leaf");
    }
  }

  // Species (mass fractions)
  std::vector<std::string> string_list_massfractions_unsorted;
  {
    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.mass-fractions");

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.mass-fractions"));

      unsigned int number_of_massfractions_profiles;
      stream >> number_of_massfractions_profiles;

      column_index_of_massfractions_profiles.resize(number_of_massfractions_profiles);
      string_list_massfractions_unsorted.reserve(number_of_massfractions_profiles);

      mw_species_.resize(number_of_massfractions_profiles);
      for (unsigned int j = 0; j < number_of_massfractions_profiles; j++) {
        std::string dummy;
        stream >> dummy;
        string_list_massfractions_unsorted.push_back(dummy);

        stream >> mw_species_[j];
        stream >> column_index_of_massfractions_profiles[j];
      }

      string_list_massfractions_sorted = string_list_massfractions_unsorted;

      std::sort(string_list_massfractions_sorted.begin(), string_list_massfractions_sorted.end());
      // string_list_massfractions_sorted.sort();

      sorted_index.resize(number_of_massfractions_profiles);
      for (unsigned int j = 0; j < number_of_massfractions_profiles; j++)
        for (unsigned int k = 0; k < number_of_massfractions_profiles; k++)
          if (string_list_massfractions_sorted[j] == string_list_massfractions_unsorted[k]) {
            sorted_index[j] = k;
            break;
          }
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the mass-fractions leaf");
    }
  }

  // Read profiles
  omega.resize(column_index_of_massfractions_profiles.size());
  additional.resize(string_list_additional.size());
  {
    {
      boost::optional<boost::property_tree::ptree&> child =
          xml_main_input.get_child_optional("opensmoke.profiles-size");

      if (child) {
        std::stringstream stream;
        stream.str(xml_main_input.get<std::string>("opensmoke.profiles-size"));
        stream >> number_of_abscissas_;
        stream >> number_of_ordinates_;
      } else {
        throw std::invalid_argument("Corrupted xml file: missing the profiles-size leaf");
      }
    }

    omega.resize(column_index_of_massfractions_profiles.size());
    for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++)
      omega[j].resize(number_of_abscissas_);

    additional.resize(string_list_additional.size());
    for (unsigned int j = 0; j < string_list_additional.size(); j++)
      additional[j].resize(number_of_abscissas_);

    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.profiles");
    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.profiles"));

      // Formatted double extraction sets failbit on valid subnormal values
      // with libc++. Read tokens first so underflow cannot stop later profiles.
      auto read_value = [&stream](unsigned int row, unsigned int column) {
        std::string token;
        if (!(stream >> token))
          throw std::invalid_argument("Truncated profiles at row " + std::to_string(row + 1) +
                                      ", column " + std::to_string(column + 1));
        char* end = nullptr;
        const double value = std::strtod(token.c_str(), &end);
        if (end == token.c_str() || *end != '\0' || !std::isfinite(value))
          throw std::invalid_argument("Invalid profile value at row " + std::to_string(row + 1) +
                                      ", column " + std::to_string(column + 1) + ": " + token);
        return value;
      };
      for (unsigned int i = 0; i < number_of_abscissas_; i++) {
        for (unsigned int j = 0; j < string_list_additional.size(); j++)
          additional[j][i] = read_value(i, j);
        for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++)
          omega[j][i] = read_value(i, string_list_additional.size() + j);
      }
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the profiles leaf");
    }

    sorted_max.resize(string_list_massfractions_sorted.size());
    for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++) {
      sorted_max[j] = -1.e100;
      for (unsigned int i = 0; i < number_of_abscissas_; i++)
        if (omega[sorted_index[j]][i] > sorted_max[j]) sorted_max[j] = omega[sorted_index[j]][i];
    }
  }

  // Conversions
  {
    for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++) {
      if (omega[j][0] > 1e-8) {
        list_of_conversion_species_.push_back(j);
        string_list_additional.push_back("conversion-" + string_list_massfractions_unsorted[j]);
        std::vector<double> tmp(number_of_abscissas_);
        for (unsigned int i = 0; i < number_of_abscissas_; i++)
          tmp[i] = (omega[j][0] - omega[j][i]) / omega[j][0];
        additional.push_back(tmp);
      }
    }
  }
}

void ProfilesDatabase::SpeciesCoarsening(const double threshold) {
  current_sorted_index.resize(0);
  for (unsigned int k = 0; k < string_list_massfractions_sorted.size(); k++)
    if (sorted_max[k] > threshold) current_sorted_index.push_back(k);
}

// 0-based
void ProfilesDatabase::ReactionsAssociatedToSpecies(const unsigned int index,
                                                    std::vector<unsigned int>& indices) {
  kineticsMapXML->stoichiometry().BuildStoichiometricMatrix();

  for (int k = 0; k < kineticsMapXML->stoichiometry().stoichiometric_matrix_reactants().outerSize();
       ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(
             kineticsMapXML->stoichiometry().stoichiometric_matrix_reactants(), k);
         it; ++it)
      if (it.col() == index) indices.push_back(it.row());
  }
  for (int k = 0; k < kineticsMapXML->stoichiometry().stoichiometric_matrix_products().outerSize();
       ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(
             kineticsMapXML->stoichiometry().stoichiometric_matrix_products(), k);
         it; ++it)
      if (it.col() == index) indices.push_back(it.row());
  }

  std::sort(indices.begin(), indices.end());
}

void ProfilesDatabase::isReactantProduct(const unsigned int reaction_index,
                                         double& netStoichiometry) {
  kineticsMapXML->stoichiometry().BuildStoichiometricMatrix();

  std::vector<double> reactants_stoich;
  std::vector<double> products_stoich;
  std::vector<double> reactants_indices;
  std::vector<double> products_indices;
  std::vector<double> duplicate_species_indices;

  Eigen::SparseMatrix<double> reactants =
      kineticsMapXML->stoichiometry().stoichiometric_matrix_reactants();
  Eigen::SparseMatrix<double> products =
      kineticsMapXML->stoichiometry().stoichiometric_matrix_products();

  // TODO
  // Here there is a large room for improvement in terms of computational
  // efficency keep in mind that the loops repeted can be easily condensed
  // into one but I don't have time now
  for (int k = 0; k < reactants.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(reactants, k); it; ++it) {
      if (it.row() == reaction_index) {
        reactants_stoich.push_back(it.value());
        reactants_indices.push_back(it.col());
      }
    }
  }

  for (int k = 0; k < products.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(products, k); it; ++it) {
      if (it.row() == reaction_index) {
        products_stoich.push_back(it.value());
        products_indices.push_back(it.col());
      }
    }
  }

  // Find if some of the species for the selected reactions appears
  // on the both side of the reaction

  // 1. sorting the vectors
  std::sort(reactants_indices.begin(), reactants_indices.end());
  std::sort(products_indices.begin(), products_indices.end());

  // 2. declaring result vector to store the common elements
  std::vector<double> common_species(reactants_indices.size() + products_indices.size());

  // 3. iterator to store return type
  std::vector<double>::iterator it, end;

  end = std::set_intersection(reactants_indices.begin(), reactants_indices.end(),
                              products_indices.begin(), products_indices.end(),
                              common_species.begin());

  for (it = common_species.begin(); it != end; it++) duplicate_species_indices.push_back(*it);

  if (reactants_indices.size() != 1) {
    netStoichiometry = 1;
  } else if (duplicate_species_indices.size() == 1) {
    double idx = duplicate_species_indices[0];
    int pos_r, pos_p;

    std::vector<double>::iterator it_r;
    std::vector<double>::iterator it_p;

    it_r = std::find(reactants_indices.begin(), reactants_indices.end(), idx);
    if (it_r != reactants_indices.end()) pos_r = it_r - reactants_indices.begin();

    it_p = std::find(products_indices.begin(), products_indices.end(), idx);
    if (it_r != products_indices.end()) pos_p = it_p - products_indices.begin();

    netStoichiometry = -reactants_stoich[pos_r] + products_stoich[pos_p];
  } else if (duplicate_species_indices.size() == 0) {
    netStoichiometry = 1;
  } else {
    std::string msg = "Something is wrong with the reaction you are asking for!";
    msg += "Reaction id: " + std::to_string(reaction_index);
    throw std::invalid_argument(msg);
  }
}
