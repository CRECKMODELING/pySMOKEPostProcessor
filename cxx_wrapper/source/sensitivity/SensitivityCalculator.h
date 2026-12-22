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

// LG Renamed from Sensitivities for clarity
#ifndef SENSITIVITYCALCULATOR_H
#define SENSITIVITYCALCULATOR_H

#include <Eigen/Dense>

#include "SensitivityDataReader.h"
#include "core/PostProcessorCore.h"

// This class prepares, reads coefficients from SensitivityDataReader, AND runs the
// analysis. The Python-facing binding name stays "Sensitivity".
class SensitivityCalculator {
 public:
  SensitivityCalculator();

  ~SensitivityCalculator();

  void SetResults(PostProcessorCore* data);

  void SetNormalizationType(std::string normalizationType);

  void SetSensitivityType(std::string sensitivityType);

  void SetOrderingType(std::string orderingType);

  void SetTarget(std::string target);

  void SetLocalValue(double localValue);

  void SetLowerBound(double lowerBound);

  void SetUpperBound(double upperBound);

  void Prepare(Phase2Kind phase = Phase2Kind::None);

  // Rows of a profile matrix: parameters (NormalizedProfiles) or any combination of them,
  // e.g. reaction classes (sums of member rows, see ReduceProfiles).
  using ProfileMatrix =
      Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

  // = ReduceProfiles(NormalizedProfiles(), number_of_reactions)
  void Sensitivity_Analysis(const unsigned int number_of_reactions);

  // Normalised profile of every parameter (parameters x output points), after
  // ReadSensitivityCoefficients.
  ProfileMatrix NormalizedProfiles() const;

  // True when the target file holds one steady-state sensitivity (end of the run) instead
  // of a profile along Output.xml: profiles then have a single point (the last one).
  bool SteadyState() const { return sensitivities->steady_state(); }

  // 0-based reaction of each parameter (falloff/CABR k_inf parameters -> their reaction).
  const std::vector<unsigned int>& parameterReaction() const;

  // Window reduction (local value | peak | area | absolute-area over global/region) of
  // every row, ordered by |value|: reactions() = 0-based row indices of the first
  // number_of_items rows, sensitivityCoefficients() = their values. The reduction is
  // applied to each row as given, so a class is reduced after summing its members.
  void ReduceProfiles(const Eigen::Ref<const ProfileMatrix>& profiles,
                      const unsigned int number_of_items);

  void ReadSensitivityCoefficients();

  void GetSensitivityProfile(unsigned int reaction_index);

  inline const std::vector<unsigned int>& reactions() const { return reactions_; };

  inline const std::vector<double>& sensitivityCoefficients() const {
    return sensitivity_coefficients_;
  };

 protected:
  PostProcessorCore* data_;

  std::string normalizationType_;
  std::string sensitivityType_;
  std::string orderingType_;
  std::string target_;

  double localValue_;
  double lowerBound_;
  double upperBound_;

  bool iLocalNormalization = false;
  std::vector<double> sensitivity_coefficients_;
  std::vector<unsigned int> reactions_;

  SensitivityDataReader* sensitivities;
};

#include "SensitivityCalculator.hpp"
#endif  // SENSITIVITYCALCULATOR_H
