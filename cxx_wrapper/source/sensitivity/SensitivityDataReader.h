/*-----------------------------------------------------------------------*\
|    ___                   ____  __  __  ___  _  _______                  |
|   / _ \ _ __   ___ _ __ / ___||  \/  |/ _ \| |/ / ____| _     _         |
|  | | | | '_ \ / _ \ '_ \\___ \| |\/| | | | | ' /|  _| _| |_ _| |_       |
|  | |_| | |_) |  __/ | | |___) | |  | | |_| | . \| |__|_   _|_   _|      |
|   \___/| .__/ \___|_| |_|____/|_|  |_|\___/|_|\_\_____||_|   |_|        |
|        |_|                                                              |
|                                                                         |
|   Authors: Timoteo Dinelli <timoteo.dinelli@polimi.it>				          |
|			       Edoardo Ramalli <edoardo.ramalli@polimi.it>				          |
|   CRECK Modeling Group <http://creckmodeling.chem.polimi.it>            |
|   Department of Chemistry, Materials and Chemical Engineering           |
|   Politecnico di Milano                                                 |
|   P.zza Leonardo da Vinci 32, 20133 Milano                              |
|                                                                         |
|-------------------------------------------------------------------------|
|                                                                         |
|   This file is part of OpenSMOKE++ framework.                           |
|                                                                         |
|	License																                                  |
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

// LG Renamed from Sensitivities_Database for clarity
#ifndef SENSITIVITYDATAREADER_H
#define SENSITIVITYDATAREADER_H

#include "core/PostProcessorCore.h"
#include "core/Utilities.h"

// The phase (Phase2Kind, None = gas) selects which Sensitivities*.xml/reaction table is read

// Gas vs. surface used to be two classes
// (Sensitivities_Database / Sensitivities_Database_Surface)
// with near-duplicated ReadParentFile/ReadFromChildFile bodies (the surface
// one was already phase-branching internally via a heterogeneousSensitivity_
// bool - this just promotes that bool to a proper enum and drops the second
// class.
// Liquid/Solid (BioSMOKE / MicrogravityDroplet solvers): same Sensitivities.<name>.xml
// naming as gas, one parameter per reaction of the phase-2 kinetics (no fall-off kInf
// entries), and the sensitivity variable is mass_i/m0 (OutputReader::mass_over_m0)
// rather than a gas mole fraction.


class SensitivityDataReader {
 public:
  explicit SensitivityDataReader(Phase2Kind phase = Phase2Kind::None);
  virtual ~SensitivityDataReader(void);

  void SetResults(PostProcessorCore *data);

  void ReadParentFile();
  void ReadFromChildFile(const std::string name);
  std::vector<double> NormalizedProfile(const unsigned int index,
                                        bool local_normalization);
  double NormalizedProfile(const unsigned int index, bool local_normalization,
                           unsigned int point);

  void ReactionsCoarsening(const double threshold);
  void ReactionsReset();

  boost::property_tree::ptree xml_main_input;

  const std::vector<std::string> &names() const { return names_; }

  unsigned int number_of_variables() const { return number_of_variables_; }

  const std::vector<double> &variable() const { return variable_; }

  const std::vector<std::string> &string_list_reactions() const {
    return string_list_reactions_;
  }

  const std::vector<unsigned int> &current_coarse_index() const {
    return current_coarse_index_;
  }

  unsigned int number_of_parameters() const { return number_of_parameters_; }

  // Points of the coefficient profiles: the Output.xml length, or 1 for a steady-state
  // file (one sensitivity at the end of the run, see ReadFromChildFile).
  unsigned int number_of_points() const { return number_of_points_; }
  bool steady_state() const { return steady_state_; }

  // 0-based reaction (of the phase read) each parameter j refers to: j itself for j < NR,
  // the falloff/CABR reaction of the k_inf parameters j >= NR (gas only).
  const std::vector<unsigned int> &parameter_reaction() const {
    return parameter_reaction_;
  }

 protected:
  PostProcessorCore *data_;
  Phase2Kind phase_;

  unsigned int number_of_variables_;
  unsigned int number_of_parameters_;
  unsigned int number_of_points_;
  unsigned int file_points_ = 0;  // <points> of the parent file (rows of each child file)
  bool steady_state_ = false;
  unsigned int number_of_species_;
  std::vector<unsigned int> local_index_;
  std::vector<unsigned int> global_index_;
  std::vector<std::string> names_;
  std::vector<std::vector<double>> coefficients_;
  std::vector<double> parameters_;

  std::vector<double> variable_;
  unsigned int current_local_index_;

  std::vector<std::string> string_list_reactions_;
  std::vector<unsigned int> parameter_reaction_;
  std::vector<unsigned int> current_coarse_index_;
};

#include "SensitivityDataReader.hpp"
#endif  // SENSITIVITYDATAREADER_H
