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
#ifndef UTILITIES_H
#define UTILITIES_H

void MergePositiveAndNegativeBars(const std::vector<unsigned int>& positive_indices,
                                  const std::vector<unsigned int>& negative_indices,
                                  const std::vector<double>& positive_coefficients,
                                  const std::vector<double>& negative_coefficients,
                                  std::vector<int>& indices, std::vector<double>& coefficients);

void MergeBars(const std::vector<unsigned int>& total_indices,
               const std::vector<double>& total_coefficients, std::vector<int>& indices,
               std::vector<double>& coefficients);

void MergeBars(const std::vector<unsigned int>& total_indices,
               const std::vector<double>& total_coefficients,
               const std::vector<double>& total_peaks, std::vector<int>& indices,
               std::vector<double>& coefficients, std::vector<double>& peaks);

// For more precise integration
double TrapezoidWeight(const std::vector<double>& x, const unsigned int j,
                       const unsigned int i_min, const unsigned int i_max);

// Next number of a numeric XML block. Use it instead of `stream >> value`, which on macOS
// fails on values below ~2e-308 and then leaves all the following ones at 0.
double ReadDouble(std::istream& stream);

#include "Utilities.hpp"
#endif  // UTILITIES_H
