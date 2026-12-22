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

#include "core/Utilities.h"

SensitivityCalculator::SensitivityCalculator() {
  sensitivityType_ = "global";
  normalizationType_ = "local";
  iLocalNormalization = true;
  orderingType_ = "peak-values";
  target_ = "";

  localValue_ = 0;
  lowerBound_ = 0;
  upperBound_ = 0;
}

SensitivityCalculator::~SensitivityCalculator() {}

void SensitivityCalculator::SetResults(PostProcessorCore* data) {
  if (!data->HasKinetics()) {
    throw std::invalid_argument(
        "SensitivityCalculator::SetResults: no kinetics mechanism loaded on this "
        "PostProcessorCore");
  }
  if (!data->HasOutput()) {
    throw std::invalid_argument(
        "SensitivityCalculator::SetResults: no simulation output loaded on this "
        "PostProcessorCore");
  }
  data_ = data;
}

void SensitivityCalculator::SetNormalizationType(std::string normalizationType) {
  if (normalizationType != "local" && normalizationType != "max-value") {
    throw std::invalid_argument("Available normalization types are: local | max-value");
  }

  normalizationType_ = normalizationType;
  // both ways: a widget switched from "local" back to "max-value" must not stay local
  iLocalNormalization = (normalizationType_ == "local");
}

void SensitivityCalculator::SetSensitivityType(std::string sensitivityType) {
  if (sensitivityType != "global" && sensitivityType != "local" &&
      sensitivityType != "region") {
    throw std::invalid_argument(
        "Available sensitivity types are: global | local | region");
  }

  sensitivityType_ = sensitivityType;
}

void SensitivityCalculator::SetOrderingType(std::string orderingType) {
  if (orderingType != "peak-values" && orderingType != "area" &&
      orderingType != "absolute-area") {
    throw std::invalid_argument(
        "Available sensitivity types are: peak-values | area | absolute-area");
  }
  orderingType_ = orderingType;
}

void SensitivityCalculator::SetTarget(std::string target) { target_ = target; }

void SensitivityCalculator::SetLocalValue(double localValue) { localValue_ = localValue; }

void SensitivityCalculator::SetLowerBound(double lowerBound) { lowerBound_ = lowerBound; }

void SensitivityCalculator::SetUpperBound(double upperBound) { upperBound_ = upperBound; }

void SensitivityCalculator::Prepare(Phase2Kind phase) {
  sensitivities = new SensitivityDataReader(phase);
  sensitivities->SetResults(data_);
  sensitivities->ReadParentFile();

  // Widget: reactions
  {
    sensitivities->ReactionsReset();
  }
  // Widget: variables y
  {
    std::vector<std::string> string_list_variables_y;
    string_list_variables_y.reserve(sensitivities->number_of_variables());
    for (unsigned int j = 0; j < sensitivities->number_of_variables(); j++)
      string_list_variables_y.push_back(sensitivities->names()[j]);
  }
}

void SensitivityCalculator::Sensitivity_Analysis(const unsigned int number_of_reactions) {
  ReduceProfiles(NormalizedProfiles(), number_of_reactions);
}

SensitivityCalculator::ProfileMatrix SensitivityCalculator::NormalizedProfiles() const {
  const unsigned int n_parameters = sensitivities->number_of_parameters();
  const unsigned int n_points = sensitivities->number_of_points();
  ProfileMatrix profiles(n_parameters, n_points);
  for (unsigned int j = 0; j < n_parameters; j++) {
    const std::vector<double> profile =
        sensitivities->NormalizedProfile(j, iLocalNormalization);
    if (profile.size() != n_points) {
      throw std::runtime_error(
          "NormalizedProfiles: the sensitivity profiles do not match the output length");
    }
    for (unsigned int i = 0; i < profile.size(); i++) profiles(j, i) = profile[i];
  }
  return profiles;
}

const std::vector<unsigned int>& SensitivityCalculator::parameterReaction() const {
  return sensitivities->parameter_reaction();
}

void SensitivityCalculator::ReduceProfiles(
    const Eigen::Ref<const ProfileMatrix>& profiles, const unsigned int number_of_items) {
  const unsigned int n_points = sensitivities->number_of_points();
  if (profiles.cols() != static_cast<Eigen::Index>(n_points)) {
    throw std::invalid_argument("ReduceProfiles: the profiles have " +
                                std::to_string(profiles.cols()) + " points, expected " +
                                std::to_string(n_points));
  }
  if (!profiles.allFinite()) {
    throw std::invalid_argument(
        "ReduceProfiles: non-finite (NaN/inf) sensitivity values");
  }
  const unsigned int n_items = static_cast<unsigned int>(profiles.rows());
  const std::vector<double>& x = data_->additional[0];

  // Item indices are 1-based for MergeBars, returned 0-based
  std::vector<unsigned int> total_indices(n_items);
  for (unsigned int j = 0; j < n_items; j++) total_indices[j] = j + 1;

  std::vector<int> indices;
  std::vector<double> coefficients;

  if (sensitivities->steady_state()) {
    // one steady-state value per row: every sensitivity/ordering type gives that value
    std::vector<double> total_coefficients(n_items);
    for (unsigned int j = 0; j < n_items; j++) total_coefficients[j] = profiles(j, 0);

    MergeBars(total_indices, total_coefficients, indices, coefficients);
  } else if (sensitivityType_ == "local") {
    // Find the point index
    unsigned int index = 0;
    for (unsigned int j = 0; j < n_points; j++) {
      if (x[j] >= localValue_) {
        index = j;
        break;
      }
    }

    std::vector<double> total_coefficients(n_items);
    for (unsigned int j = 0; j < n_items; j++) total_coefficients[j] = profiles(j, index);

    MergeBars(total_indices, total_coefficients, indices, coefficients);
  } else {
    unsigned int index_min = 0;
    unsigned int index_max = n_points - 1;
    if (sensitivityType_ == "region") {
      for (unsigned int j = 0; j < n_points; j++) {
        if (x[j] >= lowerBound_) {
          index_min = j;
          break;
        }
      }

      for (unsigned int j = index_min; j < n_points; j++) {
        if (x[j] >= upperBound_) {
          index_max = j;
          break;
        }
      }

      if (index_min == index_max) {
        if (index_max == n_points - 1) {
          index_min = index_max - 1;
        } else {
          index_max = index_min + 1;
        }
      }
    }

    std::vector<double> total_coefficients(n_items);
    std::vector<double> total_peaks(n_items);

    for (unsigned int j = 0; j < n_items; j++) {
      if (orderingType_ == "peak-values") {
        double max_value = -1.e100;
        unsigned int max_index = index_min;
        // window [index_min, index_max], both ends included
        for (unsigned int i = index_min; i <= index_max; i++) {
          if (fabs(profiles(j, i)) > max_value) {
            max_value = fabs(profiles(j, i));
            max_index = i;
          }
        }
        total_coefficients[j] = profiles(j, max_index);
        total_peaks[j] = x[max_index];
      } else if (orderingType_ == "area") {
        // trapezoidal average over [x[index_min], x[index_max]]
        double sum = 0;
        for (unsigned int i = index_min; i <= index_max; i++)
          sum += profiles(j, i) * TrapezoidWeight(x, i, index_min, index_max);
        total_coefficients[j] = sum;
      } else if (orderingType_ == "absolute-area") {
        double sumPlus = 0;
        double sumMinus = 0;
        for (unsigned int i = index_min; i <= index_max; i++) {
          const double w = TrapezoidWeight(x, i, index_min, index_max);
          if (profiles(j, i) < 0.)
            sumMinus -= profiles(j, i) * w;
          else
            sumPlus += profiles(j, i) * w;
        }

        if (sumPlus > sumMinus)
          total_coefficients[j] = sumPlus + sumMinus;
        else
          total_coefficients[j] = -(sumPlus + sumMinus);
      } else {
        throw std::invalid_argument(
            "Available ordering types are: peak-values | area | absolute-area");
      }
    }

    // Reorder the coefficients
    std::vector<double> peaks;

    if (orderingType_ == "peak-values")
      MergeBars(total_indices, total_coefficients, total_peaks, indices, coefficients,
                peaks);
    else
      MergeBars(total_indices, total_coefficients, indices, coefficients);
  }

  // MergeBars indices are 1-based, returned 0-based
  const unsigned int n_out = std::min<unsigned int>(number_of_items, coefficients.size());
  sensitivity_coefficients_.resize(n_out);
  reactions_.resize(n_out);
  for (unsigned int i = 0; i < n_out; i++) {
    sensitivity_coefficients_[i] = coefficients[i];
    reactions_[i] = indices[i] - 1;
  }
}

void SensitivityCalculator::ReadSensitivityCoefficients() {
  if (target_ == "") throw std::invalid_argument("Select a target!");

  sensitivities->ReadFromChildFile(target_);
}

void SensitivityCalculator::GetSensitivityProfile(unsigned int reaction_index) {
  std::string selected_y = target_;
  if (target_ == "") {
    throw std::invalid_argument("You have to select one of the available Y variables");
  }

  unsigned int selected_reaction_indices = reaction_index;
  std::vector<double> senscoeff = sensitivities->NormalizedProfile(
      sensitivities->current_coarse_index()[selected_reaction_indices] - 1,
      iLocalNormalization);

  sensitivity_coefficients_.resize(senscoeff.size());
  sensitivity_coefficients_ = senscoeff;
}
