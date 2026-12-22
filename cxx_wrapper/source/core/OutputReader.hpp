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

// Constructor
OutputReader::OutputReader(void) {
  index_density = -1;
  index_velocity = -1;
  index_mass_flow_rate = -1;
  // Same "-1 (== UINT_MAX) means absent" sentinel as the three above - only set when the
  // matching <additional> column exists (2D/3D flame profiles for x_coord/z_coord/volume,
  // heterogeneous mechanisms for area_over_volume/surface_sites_concentration).
  // Previously left uninitialized, so RateOfProductionAnalysis2D on a mechanism without
  // x-coord/ z-coord/volume columns indexed `additional` with garbage and segfaulted.
  // this was masked until now by the "ropa" binding name bug (see
  // PostProcessorWrapper_py.cpp) making RateOfProductionAnalysis2D unreachable from
  // Python at all. Explicit checks were added where these are read
  // (ROPA::RateOfProductionAnalysis2D) to raise clearly instead.
  index_x_coord = -1;
  index_z_coord = -1;
  index_volume = -1;
  index_area_over_volume = -1;
  index_coordinate = -1;

  iSensitivityEnabled_ = false;
  iSensitivityHeterogeneousEnabled_ = false;
  is_output_available_ = false;
  phase_ = Phase2Kind::None;
  initial_condensed_mass_ = 1.;
}

// Destructor
OutputReader::~OutputReader(void) {}

bool OutputReader::ReadOutput(const std::string& folder_name, Phase2Kind phase) {
  path_folder_results_ = folder_name;
  boost::filesystem::path path_results = path_folder_results_ / "Output.xml";
  // In all phases, the Output.xml contains the output for all phases
  // E.g. there is no Output.surface.xml like kinetics files do.

  if (!boost::filesystem::exists(path_results)) {
    throw std::invalid_argument("Output folder does not contain the Output.xml file");
  }

  // Cleared explicitly (not just default-constructed) because this same
  // object is reused across ReadOutput/UpdateOutput calls.
  xml_main_input.clear();
  boost::property_tree::read_xml((path_results).string(), xml_main_input);

  RequireTags(phase);
  phase_ = phase;
  switch (phase_) {
    case Phase2Kind::Surface:
      PrepareHeterogeneous();
      break;
    case Phase2Kind::Solid:
      Prepare("mass");
      PrepareCondensed();
      break;
    case Phase2Kind::Liquid:
      Prepare();
      PrepareCondensed();
      break;
    default:
      Prepare();
  }

  boost::filesystem::path path_sensitivities = path_folder_results_ / "Sensitivities.xml";
  if (boost::filesystem::exists(path_sensitivities))
    iSensitivityEnabled_ = true;
  if (phase_ == Phase2Kind::Surface)
  {
    boost::filesystem::path path_sensitivities_heterogeneous_ = path_folder_results_ / "Sensitivities.Surface.xml";
    if (boost::filesystem::exists(path_sensitivities_heterogeneous_))
      iSensitivityHeterogeneousEnabled_ = true;
  }

  is_output_available_ = true;
  return true;
}

bool OutputReader::UpdateOutput(const std::string& folder_name) {
  if (!is_output_available_) {
    throw std::invalid_argument(
        "UpdateOutput requires an output to already be loaded - call ReadOutput first");
  }  // There is a point for not having this check. Let's see, it's ok for now.
  return ReadOutput(folder_name, phase_);
}

// If kinetics is not available, the phase name must be set explicitly
// This is due to different setups (tag names, nr of <additional> parameters)
void OutputReader::RequireTags(Phase2Kind phase) const {
  auto has = [&](const char* tag) {
    return xml_main_input.get_child_optional(std::string("opensmoke.") + tag).is_initialized();
  };
  std::vector<std::string> required;
  std::vector<std::string> forbidden;  // tags only another layout writes
  const char* name = "gas";
  switch (phase) {
    case Phase2Kind::Surface:
      name = "surface";
      required = {"gas-mass-fractions", "surface-moles-fractions", "bulk-masses"};
      break;
    case Phase2Kind::Liquid:
      name = "liquid";
      required = {"mass-fractions", "mass"};
      break;
    case Phase2Kind::Solid:
      name = "solid";
      required = {"mass"};
      forbidden = {"mass-fractions"};  // the solid solver writes <mass> instead of it
      break;
    default:
      required = {"mass-fractions"};
      forbidden = {"mass"};  // gas solvers never write it; the liquid TGA does
  }
  auto fail = [&](const std::string& problem) {
    std::string found;
    for (const char* t : {"mass-fractions", "gas-mass-fractions", "surface-moles-fractions",
                          "bulk-masses", "solid-mass-fractions", "mass"})
      if (has(t)) {
        if (!found.empty()) found += ", ";
        found += std::string("<") + t + ">";
      }
    if (found.empty()) found = "none";
    throw std::invalid_argument(std::string("Output.xml does not look like a ") + name +
                                " output: " + problem + " (species tags found: " + found +
                                "). Check the kinetic folder or the heterogeneous_phase argument.");
  };
  for (const std::string& tag : required)
    if (!has(tag.c_str())) fail("missing <" + tag + ">");
  for (const std::string& tag : forbidden)
    if (has(tag.c_str())) fail("unexpected <" + tag + ">");
}

void OutputReader::PrepareCondensed() {
  // The number of <additional> columns differs between solvers/phases. The profile reader
  // assumes the species columns follow the additional ones in file order, so check that
  // the column indices written in the species tag agree (the first species sits at
  // 1 + number_of_additional + 1, i.e. counter = 2 for the first additional column), and
  // that the columns the condensed-phase analyses rely on are present.
  const unsigned int n_additional_file = static_cast<unsigned int>(
      string_list_additional.size() - list_of_conversion_species_.size());
  for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++) {
    if (column_index_of_massfractions_profiles[j] != static_cast<int>(n_additional_file + 2 + j))
      throw std::invalid_argument(
          "Unsupported Output.xml layout: species columns do not follow the <additional> "
          "columns contiguously (species " + std::to_string(j) + " declared at column " +
          std::to_string(column_index_of_massfractions_profiles[j]) + ", expected " +
          std::to_string(n_additional_file + 2 + j) + ")");
  }
  if (index_density == static_cast<unsigned int>(-1))
    throw std::invalid_argument("Liquid/solid Output.xml has no \"density\" <additional> column");

  const unsigned int ns = static_cast<unsigned int>(omega.size());
  mass_over_m0.assign(ns, std::vector<double>(number_of_abscissas_, 0.));

  if (phase_ == Phase2Kind::Solid) {
    mass_over_m0 = omega;  // the <mass> profile columns are already mass_i / m0
    initial_condensed_mass_ = 1.;
    return;
  }

  // Liquid: trailing <mass> block, one row per point, one column per species (kg).
  std::stringstream stream;
  stream.str(xml_main_input.get<std::string>("opensmoke.mass"));
  std::vector<std::vector<double>> mass(ns, std::vector<double>(number_of_abscissas_, 0.));
  for (int i = 0; i < number_of_abscissas_; i++)
    for (unsigned int j = 0; j < ns; j++) mass[j][i] = ReadDouble(stream);

  // m0 = initial liquid mass, i.e. the first point's sum over the liquid species (the
  // columns whose <profiles> fraction is non-zero; gas columns are written as 0 there).
  double m0 = 0.;
  for (unsigned int j = 0; j < ns; j++)
    if (omega[j][0] != 0.) m0 += mass[j][0];
  if (m0 <= 0.) m0 = 1.;
  initial_condensed_mass_ = m0;
  for (unsigned int j = 0; j < ns; j++)
    for (int i = 0; i < number_of_abscissas_; i++) mass_over_m0[j][i] = mass[j][i] / m0;
}

void OutputReader::ReadTPMW() {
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

void OutputReader::SortAndIndexSpecies(const std::vector<std::string>& unsorted,
                                       std::vector<std::string>& sorted,
                                       std::vector<int>& sorted_index) const {
  sorted = unsorted;
  std::sort(sorted.begin(), sorted.end());

  sorted_index.resize(unsorted.size());
  for (unsigned int j = 0; j < unsorted.size(); j++)
    for (unsigned int k = 0; k < unsorted.size(); k++)
      if (sorted[j] == unsorted[k]) {
        sorted_index[j] = k;
        break;
      }
}

void OutputReader::Prepare(const std::string& species_tag) {
  string_list_additional.clear();
  list_of_conversion_species_.clear();

  ReadTPMW();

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
        xml_main_input.get_child_optional("opensmoke." + species_tag);

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke." + species_tag));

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

      SortAndIndexSpecies(string_list_massfractions_unsorted,
                          string_list_massfractions_sorted, sorted_index);
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the " + species_tag + " leaf");
    }
  }

  species_names_unsorted_ = string_list_massfractions_unsorted;
  species_index_by_name_.clear();
  for (unsigned int j = 0; j < species_names_unsorted_.size(); j++)
    species_index_by_name_[species_names_unsorted_[j]] = static_cast<int>(j);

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

      for (unsigned int i = 0; i < number_of_abscissas_; i++) {
        for (unsigned int j = 0; j < string_list_additional.size(); j++)
          additional[j][i] = ReadDouble(stream);
        for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++)
          omega[j][i] = ReadDouble(stream);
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

void OutputReader::PrepareHeterogeneous() {
  string_list_additional.clear();
  list_of_conversion_species_.clear();

  // No <t-p-mw> leaf here: the surface reactors do not write it. Temperature, pressure
  // and molecular weight are located by their <additional> column names.
  index_T = -1;
  index_P = -1;
  index_MW = -1;
  indices_of_site_densities.clear();
  site_phase_names.clear();

  // Additional
  // In heterogeneous phases, we need more/different additional parameters
  // For instance, in the surface phase we need A/V and the site density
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
        if (dummy == "temperature") index_T = j;
        if (dummy == "pressure") index_P = j;
        if (dummy == "mol-weight") index_MW = j;
        if (dummy == "coordinate") index_coordinate = j;
        if (dummy == "area-over-volume") index_area_over_volume = j;

        // Site densities [kmol/m2], one per site phase, written as "Surface-<phase name>"
        if (dummy.rfind("Surface-", 0) == 0) {
          indices_of_site_densities.push_back(j);
          site_phase_names.push_back(dummy.substr(8));
        }

        stream >> dummy;
      }
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the additional leaf");
    }

    if (index_T == static_cast<unsigned int>(-1) ||
        index_P == static_cast<unsigned int>(-1) ||
        index_MW == static_cast<unsigned int>(-1))
      throw std::invalid_argument(
          "Corrupted xml file: the <additional> leaf has no temperature, pressure or "
          "mol-weight column");
    if (indices_of_site_densities.empty())
      throw std::invalid_argument(
          "Corrupted xml file: the <additional> leaf has no site density "
          "(Surface-<phase>) column");
  }

  // Species (gas mass fractions)
  // Note the different name wrt homogeneous (mass-fractions vs gas-mass-fractions)
  std::vector<std::string> string_list_massfractions_unsorted;
  {
    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.gas-mass-fractions");

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.gas-mass-fractions"));

      unsigned int number_of_massfractions_profiles;
      stream >> number_of_massfractions_profiles;
      number_of_gas_species = number_of_massfractions_profiles;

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

      SortAndIndexSpecies(string_list_massfractions_unsorted,
                          string_list_massfractions_sorted, sorted_index);
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the gas-mass-fractions leaf");
    }
  }

  species_names_unsorted_ = string_list_massfractions_unsorted;
  species_index_by_name_.clear();
  for (unsigned int j = 0; j < species_names_unsorted_.size(); j++)
    species_index_by_name_[species_names_unsorted_[j]] = static_cast<int>(j);

  // Species (surface fractions)
  std::vector<std::string> string_list_surfacefractions_unsorted;
  {
    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.surface-moles-fractions");

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.surface-moles-fractions"));

      unsigned int number_of_surfacefractions_profiles;
      stream >> number_of_surfacefractions_profiles;
      number_of_surface_species = number_of_surfacefractions_profiles;

      column_index_of_surfacefractions_profiles.resize(number_of_surfacefractions_profiles);
      string_list_surfacefractions_unsorted.reserve(number_of_surfacefractions_profiles);

      for (unsigned int j = 0; j < number_of_surfacefractions_profiles; j++) {
        std::string dummy;
        stream >> dummy;
        string_list_surfacefractions_unsorted.push_back(dummy);

        stream >> dummy;
        stream >> column_index_of_surfacefractions_profiles[j];
      }
      SortAndIndexSpecies(string_list_surfacefractions_unsorted,
                          string_list_surfacefractions_sorted, sorted_index_surface);
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the surface-moles-fractions leaf");
    }
  }
  // Species (bulk masses)
  std::vector<std::string> string_list_bulkmasses_unsorted;
  {
    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.bulk-masses");

    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.bulk-masses"));

      unsigned int number_of_bulkmasses_profiles;
      stream >> number_of_bulkmasses_profiles;
      number_of_bulk_species = number_of_bulkmasses_profiles;

      column_index_of_bulkmasses_profiles.resize(number_of_bulkmasses_profiles);
      string_list_bulkmasses_unsorted.reserve(number_of_bulkmasses_profiles);

      for (unsigned int j = 0; j < number_of_bulkmasses_profiles; j++) {
        std::string dummy;
        stream >> dummy;
        string_list_bulkmasses_unsorted.push_back(dummy);

        stream >> dummy;
        stream >> column_index_of_bulkmasses_profiles[j];
      }

      SortAndIndexSpecies(string_list_bulkmasses_unsorted, string_list_bulkmasses_sorted,
                          sorted_index_bulk);
    } else {
      throw std::invalid_argument("Corrupted xml file: missing the bulk-masses leaf");
    }
  }

  // Read profiles
  omega.resize(number_of_gas_species);
  Z.resize(number_of_surface_species);
  massBulk.resize(number_of_bulk_species);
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

    omega.resize(number_of_gas_species);
    for (unsigned int j = 0; j < number_of_gas_species; j++)
      omega[j].resize(number_of_abscissas_);

    Z.resize(number_of_surface_species);
    for (unsigned int j = 0; j < number_of_surface_species; j++)
      Z[j].resize(number_of_abscissas_);

    massBulk.resize(number_of_bulk_species);
    for (unsigned int j = 0; j < number_of_bulk_species; j++)
      massBulk[j].resize(number_of_abscissas_);

    additional.resize(string_list_additional.size());
    for (unsigned int j = 0; j < string_list_additional.size(); j++)
      additional[j].resize(number_of_abscissas_);

    boost::optional<boost::property_tree::ptree&> child =
        xml_main_input.get_child_optional("opensmoke.profiles");
    if (child) {
      std::stringstream stream;
      stream.str(xml_main_input.get<std::string>("opensmoke.profiles"));

      for (unsigned int i = 0; i < number_of_abscissas_; i++) {
        for (unsigned int j = 0; j < string_list_additional.size(); j++)
          additional[j][i] = ReadDouble(stream);
        for (unsigned int j = 0; j < column_index_of_massfractions_profiles.size(); j++)
          omega[j][i] = ReadDouble(stream);
        for (unsigned int j = 0; j < column_index_of_surfacefractions_profiles.size(); j++)
          Z[j][i] = ReadDouble(stream);
        for (unsigned int j = 0; j < column_index_of_bulkmasses_profiles.size(); j++)
          massBulk[j][i] = ReadDouble(stream);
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

    sorted_max_surface.resize(string_list_surfacefractions_sorted.size());
    for (unsigned int j = 0; j < column_index_of_surfacefractions_profiles.size(); j++) {
      sorted_max_surface[j] = -1.e100;
      for (unsigned int i = 0; i < number_of_abscissas_; i++)
        if (Z[sorted_index_surface[j]][i] > sorted_max_surface[j]) sorted_max_surface[j] = Z[sorted_index_surface[j]][i];
    }

    sorted_max_bulk.resize(string_list_bulkmasses_sorted.size());
    for (unsigned int j = 0; j < column_index_of_bulkmasses_profiles.size(); j++) {
      sorted_max_bulk[j] = -1.e100;
      for (unsigned int i = 0; i < number_of_abscissas_; i++)
        if (massBulk[sorted_index_bulk[j]][i] > sorted_max_bulk[j]) sorted_max_bulk[j] = massBulk[sorted_index_bulk[j]][i];
    }
  }

  // Reactants conversion (probably not required in general)
  // LG This is wrong as there is no mass loss correction.
  // TODO fix this (not important)
  {
    for (unsigned int j = 0; j < number_of_gas_species; j++) {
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

// LG Unused function, probably old, can we delete this?
void OutputReader::SpeciesCoarsening(const double threshold) {
  current_sorted_index.resize(0);
  for (unsigned int k = 0; k < string_list_massfractions_sorted.size(); k++)
    if (sorted_max[k] > threshold) current_sorted_index.push_back(k);
}

int OutputReader::SpeciesIndexFromName(const std::string& name) const {
  std::unordered_map<std::string, int>::const_iterator it = species_index_by_name_.find(name);
  if (it == species_index_by_name_.end()) {
    throw std::invalid_argument("Unknown species: " + name);
  }
  return it->second;
}

std::pair<std::vector<double>, std::vector<double>> OutputReader::GetSpeciesProfile(
    const std::string& name, const std::string& basis) const {
  if (basis != "mass" && basis != "mole")
    throw std::invalid_argument("basis must be \"mass\" or \"mole\", got \"" + basis +
                                "\"");

  // Surface layout: site species -> site fraction Z [-], bulk species -> mass per unit
  // area [kg/m2] (what <bulk-masses> stores). Neither has a mass/mole fraction, so
  // `basis` does not apply to them.
  if (species_index_by_name_.find(name) == species_index_by_name_.end()) {
    for (unsigned int j = 0; j < string_list_surfacefractions_sorted.size(); j++)
      if (name == string_list_surfacefractions_sorted[j])
        return std::make_pair(GetIndependentVariableProfile(),
                              Z[sorted_index_surface[j]]);
    for (unsigned int j = 0; j < string_list_bulkmasses_sorted.size(); j++)
      if (name == string_list_bulkmasses_sorted[j])
        return std::make_pair(GetIndependentVariableProfile(),
                              massBulk[sorted_index_bulk[j]]);
  }

  const int idx = SpeciesIndexFromName(name);

  std::vector<double> x = GetIndependentVariableProfile();
  std::vector<double> y_mass = omega[idx];

  if (basis == "mass") {
    return std::make_pair(x, y_mass);
  }
  if (basis == "mole") {
    if (phase_ == Phase2Kind::Solid)
      throw std::invalid_argument("Solid Output.xml stores mass/m0, not fractions: only basis=\"mass\" is available");
    std::vector<double> y_mole(y_mass.size());
    const std::vector<double>& mw_mix = additional[index_MW];
    for (unsigned int i = 0; i < y_mass.size(); i++) {
      y_mole[i] = y_mass[i] * mw_mix[i] / mw_species_[idx];
    }
    return std::make_pair(x, y_mole);
  }
  throw std::invalid_argument("basis must be \"mass\" or \"mole\", got \"" + basis + "\"");
}

std::pair<std::vector<double>, std::vector<double>> OutputReader::GetMassOverM0Profile(
    const std::string& name) const {
  if (!IsCondensedPhase())
    throw std::invalid_argument("mass/m0 profiles exist only for liquid/solid Output.xml");
  return std::make_pair(additional[0], mass_over_m0[SpeciesIndexFromName(name)]);
}

double OutputReader::AreaOverVolume(const unsigned int point) const {
  if (index_area_over_volume == static_cast<unsigned int>(-1))
    throw std::invalid_argument(
        "Output.xml has no \"area-over-volume\" <additional> column, "
        "required by the surface kinetics");
  return additional[index_area_over_volume][point];
}

std::vector<double> OutputReader::SiteDensities(const unsigned int point) const {
  std::vector<double> Gamma(indices_of_site_densities.size());
  for (unsigned int k = 0; k < indices_of_site_densities.size(); k++)
    Gamma[k] = additional[indices_of_site_densities[k]][point];
  return Gamma;
}

const std::vector<double>& OutputReader::GetIndependentVariableProfile() const {
  return additional[0];
}

const std::vector<double>& OutputReader::AdditionalProfile(const std::string& key) const {
  for (unsigned int j = 0; j < string_list_additional.size(); j++) {
    if (string_list_additional[j].find(key) != std::string::npos) {
      return additional[j];
    }
  }
  throw std::invalid_argument("No <additional> column matching \"" + key + "\"");
}
