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

#ifndef KINETICMAPREADERCONDENSED_H
#define KINETICMAPREADERCONDENSED_H

#include "KineticMapReaderBase.h"
#include "KineticMapReaderUtils.h"

// Common part of the liquid and solid readers (kinetics.{liquid,solid}.xml): both
// number the species gas first, then the species of the single condensed material
// (<NumberOf{Liquid|Solid}Species>, <{Liquid|Solid}Species>, <MaterialDescription name>).
class KineticMapReaderCondensed : public KineticMapReaderBase {
 public:
  unsigned int NumberOfGasSpecies() const { return number_of_gas_species_; }
  unsigned int NumberOfCondensedSpecies() const { return number_of_condensed_species_; }
  const std::vector<std::string>& CondensedSpeciesNames() const { return condensed_species_names_; }
  const std::string& MaterialName() const { return material_name_; }

 protected:
  KineticMapReaderCondensed() : number_of_gas_species_(0), number_of_condensed_species_(0) {}

  // tag: "Liquid" or "Solid"
  void ReadCondensedBlock(const boost::property_tree::ptree& ptree, const std::string& tag) {
    KineticMapReaderUtils::ReadCondensedSpeciesBlock(
        ptree, tag, NumberOfSpecies(), number_of_gas_species_, number_of_condensed_species_,
        condensed_species_names_, material_name_);
  }

  unsigned int number_of_gas_species_;
  unsigned int number_of_condensed_species_;
  std::vector<std::string> condensed_species_names_;
  std::string material_name_;
};

#endif  // KINETICMAPREADERCONDENSED_H
