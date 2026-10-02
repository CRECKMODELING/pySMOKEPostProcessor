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

KineticMapReaderBase::KineticMapReaderBase() {
  is_available_ = false;
  has_ropa_ = false;
  has_species_classes_ = false;
  has_reaction_classes_ = false;
}

KineticMapReaderBase::~KineticMapReaderBase() {}

unsigned int KineticMapReaderBase::NumberOfReactions() const {
  return static_cast<unsigned int>(reaction_names_.size());
}

unsigned int KineticMapReaderBase::NumberOfSpecies() const {
  return static_cast<unsigned int>(species_names_.size());
}

std::string KineticMapReaderBase::ReactionNameFromIndex(unsigned int index) const {
  if (index >= reaction_names_.size()) {
    throw std::invalid_argument("Reaction index out of range: " + std::to_string(index));
  }
  return reaction_names_[index];
}

std::string KineticMapReaderBase::SpeciesNameFromIndex(unsigned int index) const {
  if (index >= species_names_.size()) {
    throw std::invalid_argument("Species index out of range: " + std::to_string(index));
  }
  return species_names_[index];
}

int KineticMapReaderBase::ReactionIndexFromName(const std::string& name) const {
  std::unordered_map<std::string, int>::const_iterator it = reaction_index_by_name_.find(name);
  if (it == reaction_index_by_name_.end()) {
    throw std::invalid_argument("Unknown reaction: " + name);
  }
  return it->second;
}

std::string KineticMapReaderBase::FormattedReactionNameFromIndex(unsigned int index) const {
  return "R" + std::to_string(index + 1) + ": " + ReactionNameFromIndex(index);
}

int KineticMapReaderBase::SpeciesIndexFromName(const std::string& name) const {
  std::unordered_map<std::string, int>::const_iterator it = species_index_by_name_.find(name);
  if (it == species_index_by_name_.end()) {
    throw std::invalid_argument("Unknown species: " + name);
  }
  return it->second;
}

int KineticMapReaderBase::SpeciesClassOf(const std::string& species_name) const {
  std::unordered_map<std::string, int>::const_iterator it = species_index_by_name_.find(species_name);
  if (it == species_index_by_name_.end()) {
    return -1;
  }
  const unsigned int idx = static_cast<unsigned int>(it->second);
  if (idx >= species_to_class_.size()) {
    return -1;
  }
  return species_to_class_[idx];
}

void KineticMapReaderBase::BuildNameIndexMaps() {
  // emplace (not operator[]): on a duplicate name, keep the first occurrence,
  // matching the previous Python implementation's list.index().
  // This is a choice to stay consistent with Luna's previous implementation
  // in the ReactionClasses calculations.
  reaction_index_by_name_.clear();
  for (unsigned int j = 0; j < reaction_names_.size(); j++) {
    reaction_index_by_name_.emplace(reaction_names_[j], static_cast<int>(j));
  }

  species_index_by_name_.clear();
  for (unsigned int j = 0; j < species_names_.size(); j++) {
    species_index_by_name_.emplace(species_names_[j], static_cast<int>(j));
  }
}

// ---- stoichiometry helpers, shared by every phase (via Stoichiometry()) ----
  // BuildStoichiometricMatrix()/BuildReactionOrdersMatrix() are called only once,
  // the first instance creates them and they exist aftwerwards.
void KineticMapReaderBase::ReactionsAssociatedToSpecies(const unsigned int index,
                                                        std::vector<unsigned int>& indices) const {
  Stoichiometry().BuildStoichiometricMatrix();

  for (int k = 0; k < Stoichiometry().stoichiometric_matrix_reactants().outerSize();
       ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(
             Stoichiometry().stoichiometric_matrix_reactants(), k);
         it; ++it)
      if (it.col() == index) indices.push_back(it.row());
  }
  for (int k = 0; k < Stoichiometry().stoichiometric_matrix_products().outerSize();
       ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(
             Stoichiometry().stoichiometric_matrix_products(), k);
         it; ++it)
      if (it.col() == index) indices.push_back(it.row());
  }

  std::sort(indices.begin(), indices.end());
}

void KineticMapReaderBase::IsReactantProduct(const unsigned int reaction_index,
                                             double& netStoichiometry) const {
  Stoichiometry().BuildStoichiometricMatrix();

  std::vector<double> reactants_stoich;
  std::vector<double> products_stoich;
  std::vector<double> reactants_indices;
  std::vector<double> products_indices;
  std::vector<double> duplicate_species_indices;

  Eigen::SparseMatrix<double> reactants = Stoichiometry().stoichiometric_matrix_reactants();
  Eigen::SparseMatrix<double> products = Stoichiometry().stoichiometric_matrix_products();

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

  std::sort(reactants_indices.begin(), reactants_indices.end());
  std::sort(products_indices.begin(), products_indices.end());

  std::vector<double> common_species(reactants_indices.size() + products_indices.size());
  std::vector<double>::iterator it, end;

  end = std::set_intersection(reactants_indices.begin(), reactants_indices.end(),
                              products_indices.begin(), products_indices.end(),
                              common_species.begin());

  for (it = common_species.begin(); it != end; it++) duplicate_species_indices.push_back(*it);

  if (reactants_indices.size() != 1) {
    netStoichiometry = 1;
  } else if (duplicate_species_indices.size() == 1) {
    double idx = duplicate_species_indices[0];
    int pos_r = 0;
    int pos_p = 0;

    std::vector<double>::iterator it_r = std::find(reactants_indices.begin(), reactants_indices.end(), idx);
    if (it_r != reactants_indices.end()) pos_r = it_r - reactants_indices.begin();

    std::vector<double>::iterator it_p = std::find(products_indices.begin(), products_indices.end(), idx);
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

const Eigen::SparseMatrix<double>& KineticMapReaderBase::StoichiometricMatrixReactants() const {
  Stoichiometry().BuildStoichiometricMatrix();
  return Stoichiometry().stoichiometric_matrix_reactants();
}

const Eigen::SparseMatrix<double>& KineticMapReaderBase::StoichiometricMatrixProducts() const {
  Stoichiometry().BuildStoichiometricMatrix();
  return Stoichiometry().stoichiometric_matrix_products();
}
