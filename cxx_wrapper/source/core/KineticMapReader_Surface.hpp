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

#include "KineticMapReaderUtils.h"

KineticMapReader_Surface::KineticMapReader_Surface() {
  phase_label_ = "surface";
  has_ropa_ = true;
  thermodynamicsMap_ = nullptr;
  kineticsMap_ = nullptr;
}

KineticMapReader_Surface::~KineticMapReader_Surface() {}

bool KineticMapReader_Surface::Load(const std::string& folder_name) {
  boost::filesystem::path folder(folder_name);
  boost::filesystem::path path_mechanism = folder / "kinetics.surface.xml";

  if (!boost::filesystem::exists(path_mechanism)) {
    throw std::invalid_argument(
        "The folder of the kinetic mechanism does not contains the heterogeneous kinetics.xml!");
  }

  boost::property_tree::ptree ptree;
  boost::property_tree::read_xml(path_mechanism.string(), ptree);

  // When constructing the thermo/kinetics surface maps, OpenSMOKEpp prints a
  // lot of (useless) stuff to stdout; send it to null for the duration of the call.
  {
  KineticMapReaderUtils::StdoutSilencer silence;

  thermodynamicsMap_ = new OpenSMOKE::ThermodynamicsMap_Surface_CHEMKIN(ptree);
  kineticsMap_ = new OpenSMOKE::KineticsMap_Surface_CHEMKIN(*thermodynamicsMap_, ptree);

  }

  species_names_ = thermodynamicsMap_->NamesOfSpecies();

  // Indices run over the whole gas + site + bulk numbering of the surface thermo map.
  KineticMapReaderUtils::ReadSpeciesClassesBlock(
      ptree, thermodynamicsMap_->NumberOfSpecies(), species_class_names_,
      species_class_members_, species_to_class_);
  has_species_classes_ = !species_class_names_.empty();

  has_reaction_classes_ = KineticMapReaderUtils::ReadReactionClassesBlock(
      ptree, kineticsMap_->NumberOfReactions(), reaction_main_class_, reaction_sub_class_);

  KineticMapReaderUtils::ReadReactionNamesFile(folder / "surface_reaction_names.xml",
                                               kineticsMap_->NumberOfReactions(),
                                               reaction_names_);

  BuildNameIndexMaps();

  is_available_ = true;
  return true;
}

double KineticMapReader_Surface::MW(unsigned int index) const { return thermodynamicsMap_->MW(index); }




