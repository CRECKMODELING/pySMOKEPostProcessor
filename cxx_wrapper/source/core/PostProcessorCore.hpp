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

PostProcessorCore::PostProcessorCore(void) {
  thermodynamicsMapXML = nullptr;
  kineticsMapXML = nullptr;
  thermodynamicsMapSurfaceXML = nullptr;
  kineticsMapSurfaceXML = nullptr;
  thermodynamicsMapLiquidXML = nullptr;
  kineticsMapLiquidXML = nullptr;

  iROPAEnabled_ = false;
  is_kinetics_available_ = false;

  iROPAHeterogeneousEnabled_ = false;
  is_heterogeneous_kinetics_available_ = false;

  phase2_kind_ = Phase2Kind::None;
}

PostProcessorCore::~PostProcessorCore(void) {}

bool PostProcessorCore::LoadKinetics(const std::string& folder_name) {
  path_folder_mechanism_ = folder_name;

  kinetics_gas_.reset(new KineticMapReader_Gas());
  kinetics_gas_->Load(folder_name);

  thermodynamicsMapXML = kinetics_gas_->thermodynamicsMap();
  kineticsMapXML = kinetics_gas_->kineticsMap();

  reaction_strings_ = kinetics_gas_->ReactionNames();

  is_kinetics_available_ = true;
  iROPAEnabled_ = true;

  LoadPhase2(folder_name);

  ValidateConsistency();

  return true;
}

void PostProcessorCore::LoadPhase2(const std::string& folder_name) {
  boost::filesystem::path folder(folder_name);

  // The mechanism compiler produces at most one heterogeneous phase; more than one file
  // means a stale leftover, and silently picking one would analyse the wrong mechanism.
  {
    std::vector<std::string> present;
    for (const char* phase : {"surface", "liquid", "solid"})
      if (boost::filesystem::exists(folder / (std::string("kinetics.") + phase + ".xml")))
        present.push_back(std::string("kinetics.") + phase + ".xml");
    if (present.size() > 1) {
      std::string list;
      for (const std::string& f : present) {
        if (!list.empty()) list += ", ";
        list += f;
      }
      throw std::invalid_argument("The kinetic folder contains more than one heterogeneous phase (" +
                                  list + "): remove the stale file(s)");
    }
  }

  if (boost::filesystem::exists(folder / "kinetics.surface.xml")) {
    phase2_kind_ = Phase2Kind::Surface;

    kinetics_surface_.reset(new KineticMapReader_Surface());
    kinetics_surface_->Load(folder_name);

    thermodynamicsMapSurfaceXML = kinetics_surface_->thermodynamicsMap();
    kineticsMapSurfaceXML = kinetics_surface_->kineticsMap();

    reaction_strings_heterogeneous_ = kinetics_surface_->ReactionNames();

    iROPAHeterogeneousEnabled_ = true;
    is_heterogeneous_kinetics_available_ = true;
  } else if (boost::filesystem::exists(folder / "kinetics.liquid.xml")) {
    phase2_kind_ = Phase2Kind::Liquid;

    kinetics_liquid_.reset(new KineticMapReader_Liquid());
    kinetics_liquid_->Load(folder_name);

    thermodynamicsMapLiquidXML = kinetics_liquid_->thermodynamicsMap();
    kineticsMapLiquidXML = kinetics_liquid_->kineticsMap();

    reaction_strings_heterogeneous_ = kinetics_liquid_->ReactionNames();

    iROPAHeterogeneousEnabled_ = true;
    is_heterogeneous_kinetics_available_ = true;
  } else if (boost::filesystem::exists(folder / "kinetics.solid.xml")) {
    phase2_kind_ = Phase2Kind::Solid;

    kinetics_solid_.reset(new KineticMapReader_Solid());
    kinetics_solid_->Load(folder_name);

    reaction_strings_heterogeneous_ = kinetics_solid_->ReactionNames();

    // No ROPA for solid - OpenSMOKEpp has no primitive to wrap - so the ROPA
    // enablement flags stay false even though kinetics did load successfully.
    is_heterogeneous_kinetics_available_ = true;
  } else {
    phase2_kind_ = Phase2Kind::None;
  }
}

KineticMapReaderBase* PostProcessorCore::phase2Kinetics() const {
  if (phase2_kind_ == Phase2Kind::Surface) return kinetics_surface_.get();
  if (phase2_kind_ == Phase2Kind::Liquid) return kinetics_liquid_.get();
  if (phase2_kind_ == Phase2Kind::Solid) return kinetics_solid_.get();
  return nullptr;
}

bool PostProcessorCore::ReadOutput(const std::string& folder_name, Phase2Kind phase) {
  const bool ok = OutputReader::ReadOutput(folder_name, phase);
  ValidateConsistency();
  return ok;
}

bool PostProcessorCore::UpdateOutput(const std::string& folder_name) {
  const bool ok = OutputReader::UpdateOutput(folder_name);
  ValidateConsistency();
  return ok;
}

void PostProcessorCore::ValidateConsistency() {
  if (!HasKinetics() || !HasOutput()) return;

  // Kinetics and Output must be the same phase, whichever was loaded first.
  if (phase() != phase2_kind_) {
    throw std::invalid_argument(std::string("The Output is a ") + PhaseName(phase()) +
                                " output but the kinetic folder is " + PhaseName(phase2_kind_));
  }

  // Liquid/Solid Output.xml list the gas + condensed species of the phase-2 mechanism
  // (kinetics.{liquid,solid}.xml), not the gas-only species of kinetics.xml.
  unsigned int expected = kinetics_gas_->NumberOfSpecies();
  const char* what = "gas";
  if (IsCondensedPhase()) {
    expected = phase2Kinetics()->NumberOfSpecies();
    if (phase() == Phase2Kind::Liquid)
      what = "gas+liquid";
    else
      what = "gas+solid";
  }

  if (phase() == Phase2Kind::Surface &&
      indices_of_site_densities.size() !=
          thermodynamicsMapSurfaceXML->number_of_site_phases(0)) {
    throw std::invalid_argument(
        "Output.xml and the surface kinetic mechanism have a different number of site "
        "phases (" +
        std::to_string(thermodynamicsMapSurfaceXML->number_of_site_phases(0)) +
        " in the mechanism, " + std::to_string(indices_of_site_densities.size()) +
        " in the Output)");
  }

  if (expected != omega.size()) {
    throw std::invalid_argument(
        std::string("Output.xml file contains only a subset of the total species in the kinetic mechanism (") +
        what + " species: " + std::to_string(expected) + " in the mechanism, " +
        std::to_string(omega.size()) + " in the Output)");
  }
}

// 0-based. Forwards to kinetics_gas_/kinetics_surface_.
void PostProcessorCore::ReactionsAssociatedToSpecies(const unsigned int index,
                                                      std::vector<unsigned int>& indices) {
  kinetics_gas_->ReactionsAssociatedToSpecies(index, indices);
}

void PostProcessorCore::ReactionsAssociatedToSpecies_Surface(const unsigned int index,
                                                              std::vector<unsigned int>& indices) {
  kinetics_surface_->ReactionsAssociatedToSpecies(index, indices);
}

void PostProcessorCore::isReactantProduct(const unsigned int reaction_index,
                                          double& netStoichiometry) {
  kinetics_gas_->IsReactantProduct(reaction_index, netStoichiometry);
}

void PostProcessorCore::isReactantProduct_Surface(const unsigned int reaction_index,
                                                  double& netStoichiometry) {
  kinetics_surface_->IsReactantProduct(reaction_index, netStoichiometry);
}

void PostProcessorCore::SurfaceReactionRatesAt(const unsigned int index,
                                               OpenSMOKE::OpenSMOKEVectorDouble& r) {
  if (phase2_kind_ != Phase2Kind::Surface)
    throw std::invalid_argument("Surface reaction rates require surface kinetics");

  const unsigned int NSG = thermodynamicsMapSurfaceXML->number_of_gas_species();
  const unsigned int NSS = thermodynamicsMapSurfaceXML->number_of_site_species();
  const unsigned int NSB = thermodynamicsMapSurfaceXML->number_of_bulk_species();

  OpenSMOKE::OpenSMOKEVectorDouble x(NSG), omega_local(NSG), cGas(NSG), Z_local(NSS), aBulk(NSB);
  for (unsigned int j = 0; j < NSG; j++) omega_local[j + 1] = omega[j][index];
  for (unsigned int j = 0; j < NSS; j++) Z_local[j + 1] = Z[j][index];
  for (unsigned int j = 0; j < NSB; j++) aBulk[j + 1] = 1.;  // no solid activity model

  double MWmix;
  thermodynamicsMapXML->MoleFractions_From_MassFractions(x.GetHandle(), MWmix,
                                                         omega_local.GetHandle());
  const double P_Pa = additional[index_P][index];
  const double T = additional[index_T][index];
  const std::vector<double> Gamma = SiteDensities(index);
  Product(P_Pa / PhysicalConstants::R_J_kmol / T, x, &cGas);

  kineticsMapSurfaceXML->SetTemperature(T);
  kineticsMapSurfaceXML->SetPressure(P_Pa);
  thermodynamicsMapSurfaceXML->SetTemperature(T);
  thermodynamicsMapSurfaceXML->SetPressure(P_Pa);
  kineticsMapSurfaceXML->KineticConstants();
  kineticsMapSurfaceXML->ReactionRates(cGas.GetHandle(), Z_local.GetHandle(),
                                       aBulk.GetHandle(), Gamma.data(),
                                       AreaOverVolume(index));
  ChangeDimensions(kineticsMapSurfaceXML->NumberOfReactions(), &r, true);
  kineticsMapSurfaceXML->GiveMeReactionRates(r.GetHandle());
}
