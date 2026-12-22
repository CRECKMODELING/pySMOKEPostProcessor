import numpy as np
import pandas as pd

from .graph_writer import GraphWriter
from .soot_utilities.psd import compute_psd
from .soot_utilities.class_flux import soot_class_flux
from .pySMOKEPostProcessor import (
    ROPA,
    PostProcessorCore,
    Sensitivity,
    SpeciesClass,
    Soot,
)

# np.trapz was removed in numpy 2.0 (renamed np.trapezoid); np.trapezoid does not exist
# before numpy 2.0. environment.yml requires numpy>=1.20, so support both.
# An unrelated `conda install <package>` (es seaborn) can shadow the error by installing
#  a newer numpy
_trapz = getattr(np, "trapezoid", None) or np.trapz


class PostProcessor:
    """
    Main Class of the package, needed to call the C++ backend.

    Buildable from kinetics only, output only, or both - a method that needs a
    missing input raises a clear RuntimeError (see _require_kinetics/_require_output).

    Attributes:
        db: PostProcessorCore, the C++ orchestrator owning both the kinetics and
            the output state.
        kineticFolder: last kinetics folder passed to __init__ (None if never loaded).
        outputFolder: last output folder passed to __init__/updateOutput (None if
            never loaded).
        km: KineticMapReader_Gas (pybind object) once kinetics is loaded, else None.
        kmhet: whichever phase-2 kinetics reader is loaded - KineticMapReader_Surface/
            _Liquid/_Solid - else None.
        heterogeneous_phase: None (gas only), "surface", "liquid" or "solid": the phase-2 of
            this PostProcessor. With a kineticFolder it is read from which
            kinetics.{surface,liquid,solid}.xml the folder contains; without one it is the
            heterogeneous_phase argument.
        isSurface: True only when the phase-2 is *surface* (False for gas, liquid and solid).
            For the code paths that exist for the surface phase specifically.

    Note on liquid/solid outputs: they list gas + condensed species (gas columns of a liquid
            run are 0, liquid columns are liquid mass fractions; solid columns are mass/m0)
            - use getMassProfile for the mass/m0 view of either.
    """

    # The phases, as the names used throughout (the C++ side calls the gas one "gas").
    _PHASES = (None, "surface", "liquid", "solid")

    def __init__(
        self,
        kineticFolder: str = None,
        outputFolder: str = None,
        heterogeneous_phase: str = None,
    ) -> None:
        """
        Args:
            kineticFolder: mechanism folder. When given, the phase (gas, or gas + surface /
                liquid / solid) is taken from the kinetics.*.xml files it contains.
            outputFolder: folder with Output.xml (and the Sensitivities*.xml).
            heterogeneous_phase: None (gas, default), "surface", "liquid" or "solid". Only
                needed when there is no kineticFolder. 
                With a kineticFolder it is optional, and if given it must agree with the kinetics.
        """
        if isinstance(heterogeneous_phase, str):
            heterogeneous_phase = heterogeneous_phase.lower()
        if heterogeneous_phase not in self._PHASES:
            raise ValueError(
                "heterogeneous_phase must be None (gas-only), 'surface', 'liquid' or 'solid', "
                "got {!r}".format(heterogeneous_phase)
            )

        self.db = PostProcessorCore()
        self.kineticFolder = kineticFolder
        self.outputFolder = outputFolder

        self.km = None
        self.kmhet = None
        self.soot = None
        self.dfSootProperties = None

        if kineticFolder is not None:
            # Reads kinetics (gas + the one phase-2 file present, if any) and creates kineticMap
            self.db.loadKinetics(kineticFolder)
            self.km = self.db.gasKinetics()
            if self.db.hasPhase2Kinetics():
                self.kmhet = self.db.phase2Kinetics()
            from_kinetics = None if self.db.phase() == "gas" else self.db.phase()
            if heterogeneous_phase is not None and heterogeneous_phase != from_kinetics:
                raise ValueError(
                    "heterogeneous_phase={!r} contradicts the kinetic folder, whose phase is "
                    "{!r}".format(heterogeneous_phase, from_kinetics)
                )
            heterogeneous_phase = from_kinetics

        self.heterogeneous_phase = heterogeneous_phase
        self.isSurface = heterogeneous_phase == "surface"

        if outputFolder is not None:
            self.db.readFileResults(outputFolder, heterogeneous_phase or "gas")

        if self.db.hasKinetics() and self.db.hasOutput():
            # Raw <SootProperties> (PolimiSoot BIN properties). 
            # The optional block is parsed while reading the kinetics.xml; 
            # self.soot is always present once both inputs are loaded, 
            # self.soot.sootAvailable() is False when the mechanism has no soot bins. 
            # Access the per-bin arrays directly, e.g. self.soot.dpp().
            self.soot = Soot()
            self.soot.setResults(self.db)

            # For convenience, the BinProperties is reconstructed from the kinetics.xml
            # as a pandas.DataFrame (if available).
            # None when the mechanism has no soot bins.
            self.dfSootProperties = self._build_soot_properties_dataframe()

    def _require_kinetics(self, method_name: str) -> None:
        if self.km is None:
            raise RuntimeError(
                "{}() needs a kinetic mechanism, but this PostProcessor was built "
                "without one (kineticFolder=None). Build with a kineticFolder to use "
                "it.".format(method_name)
            )

    def _require_output(self, method_name: str) -> None:
        if not self.db.hasOutput():
            raise RuntimeError(
                "{}() needs simulation output, but this PostProcessor was built "
                "without one (outputFolder=None). Build with an outputFolder, or "
                "call updateOutput(...), to use it.".format(method_name)
            )

    def updateOutput(self, outputFolder: str) -> None:
        """
        Re-points this PostProcessor at a different Output.xml under the same
        mechanism, without re-parsing kinetics.
        To be used for parametric analyses or comparison case-to-case
        with a fixed mechanism.

        Requires an output to already be loaded (outputFolder was given to
        __init__, or a previous updateOutput call succeeded); use
        PostProcessor(kineticFolder, outputFolder) for the first load.
        """
        self._require_output("updateOutput")
        self.db.updateOutput(outputFolder)
        self.outputFolder = outputFolder

    def getSpeciesProfile(self, name: str, basis: str = "mass", as_dataframe: bool = False):
        """
        (independent_variable, profile) tuple for one species, 
        read from Output.xml - no kinetics.xml dependency.
        These methods are the only callables in case the pp was built without kinetics.
        The independent_variable is to be interpreted as time for batch reactors, space for
        flames, and it depends on input setup for plug flow reactors (@Length vs @ResidenceTime)

        Args:
            name: species name. Surface outputs also accept site species (site fraction [-]) and
                bulk species (mass per unit area [kg/m2], as in <bulk-masses>); 
                `basis` does not apply to them.
            basis: "mass" or "mole".
            as_dataframe: return a single-column DataFrame indexed by the
                independent variable instead of the (x, y) tuple.
        """
        self._require_output("getSpeciesProfile")
        x, y = self.db.getSpeciesProfile(name, basis)
        if as_dataframe:
            return pd.DataFrame({name: y}, index=np.array(x))
        return np.array(x), np.array(y)

    def getMassProfile(self, name: str, as_dataframe: bool = False):
        """
        (independent_variable, mass_i / m0) for one species of a liquid or solid output,
        m0 being the initial condensed-phase mass.
        For a solid output m0 itself is not stored in Output.xml (the columns are already mass/m0);
        for a liquid output the gas species' masses are included (e.g. the evolved C2H4).
        """
        self._require_output("getMassProfile")
        x, y = self.db.getMassOverM0Profile(name)
        if as_dataframe:
            return pd.DataFrame({name: y}, index=np.array(x))
        return np.array(x), np.array(y)

    def getIndependentVariableProfile(self, as_dataframe: bool = False):
        """
        The independent_variable is to be interpreted as time for batch reactors, space for
        flames, and it depends on input setup for plug flow reactors (@Length vs @ResidenceTime)
        Surface reactors (Batch, PSR, RisingBubble) write both time and coordinate: the
        independent variable is always the time [s], so the local/region values of every
        analysis (ROPA, sensitivity, flux analysis, ...) are times. The coordinate is
        available through getCoordinateProfile.
        """
        self._require_output("getIndependentVariableProfile")
        x = np.array(self.db.getIndependentVariableProfile())
        if as_dataframe:
            return pd.DataFrame({"x": x})
        return x

    def _getAdditionalProfile(self, key: str, as_dataframe: bool = False):
        """Shared implementation behind the named profile getters below.
        This is a common interface to get the profiles of the quantities in the 
        <additional> XML leaf.
        """
        self._require_output(key)
        x = self.getIndependentVariableProfile()
        y = np.array(self.db.additionalProfile(key))
        if as_dataframe:
            return pd.DataFrame({key: y}, index=x)
        return x, y

    def getTemperatureProfile(self, as_dataframe: bool = False):
        return self._getAdditionalProfile("temperature", as_dataframe)

    def getPressureProfile(self, as_dataframe: bool = False):
        return self._getAdditionalProfile("pressure", as_dataframe)

    def getDensityProfile(self, as_dataframe: bool = False):
        return self._getAdditionalProfile("density", as_dataframe)

    def getViscosityProfile(self, as_dataframe: bool = False):
        return self._getAdditionalProfile("viscosity", as_dataframe)

    def getCoordinateProfile(self, as_dataframe: bool = False):
        """Surface reactors only: coordinate [m] (height for the rising bubble, 0 for Batch/PSR)."""
        return self._getAdditionalProfile("coordinate", as_dataframe)

    def RateOfProductionAnalysis(
        self,
        species: str,
        ropa_type: str,
        local_value: float = 0,
        lower_value: float = 0,
        upper_value: float = 0,
        number_of_reactions: int = 10,
        two_dimensions: bool = False,
        region_location: dict = None,
        mass_ropa: bool = False,
        include_names: bool = True,
        heterogeneous_reactions: bool = False,
    ) -> dict:
        """
        Function that performs the [R]ate [O]f [P]roduction [A]nalysis. Covers both gas
        and heterogeneous reactions (surface and liquid; solid has no ROPA - OpenSMOKEpp's
        solid kinetics map provides none - and raises).
        Args:
            species: Name of the target species for the ROPA
            ropa_type: Type of ROPA to be performed available are: global | local | region
            local_value: Local value of the domain in where perform the ROPA
            lower_value: Lower value of the domain for the region ROPA
            upper_value: Upper value of the domain for the region ROPA
                Note: local_value, lower_value and upper_value refer to the independent
                variable (getIndependentVariableProfile), which for surface mechanisms is
                always the time [s], even when the reactor also writes a coordinate.
            number_of_reactions: Number Of Reactions to return after the ROPA
            two_dimensions: Activate the support for the ROPA for 2D/3D simulations (TODO: find a better name)
            region_location: 2D option
            mass_ropa: Return the ROPA coefficients in mass unit. Not supported together
                with heterogeneous_reactions=True.
            include_names: Resolve reaction_names (one ReactionNameFromIndex lookup per
                returned reaction). Callers that only need reaction_indices/coefficients
                (e.g. reaction-class flux aggregation, which re-derives names from its own
                per-mechanism table) can set this False to skip it - cheap per call, but it
                adds up across the many species x many-timesteps loops in
                script_utils.process_classes / surfacereactions_utilities.deposition_plot.
            heterogeneous_reactions: Perform the ROPA on the surface (deposition)
                reactions instead of gas reactions. Requires a phase-2 mechanism
                (self.heterogeneous_phase is not None); not supported together with two_dimensions=True.

        Returns:
            A dictionary as the following one:
                ropa_results = {'coefficients': [...],
                                'reaction_names': [...],
                                'reaction_indices': [...]}
                Containing the ROPA coefficients, the reaction names (None if include_names
                is False) and the indices of the reactions (in the selected reaction phase,
                when heterogeneous_reactions=True).
        """

        if two_dimensions:
            if heterogeneous_reactions:
                raise ValueError("two_dimensions and heterogeneous_reactions cannot both be True")
            return self.RateOfProductionAnalysis2D(species, ropa_type, number_of_reactions, region_location, mass_ropa)

        widget = ROPA()
        widget.setResults(self.db)
        widget.setROPAType(ropa_type)
        widget.setSpecies(species)
        widget.setLocalValue(local_value)
        widget.setLowerBound(lower_value)
        widget.setUpperBound(upper_value)

        widget.rateOfProductionAnalysis(number_of_reactions, heterogeneous_reactions)

        reaction_indices = widget.reactions()
        ropa_coefficients = widget.coefficients()

        reaction_names = None
        if include_names:
            kinmap = self.kmhet if heterogeneous_reactions else self.km
            reaction_names = [kinmap.formattedReactionNameFromIndex(i) for i in reaction_indices]

        if mass_ropa:
            if heterogeneous_reactions:
                raise ValueError("mass_ropa is not supported with heterogeneous_reactions=True")
            ropa_coefficients = self.convert_tomass(ropa_coefficients, species)

        ropa_result = {
            "coefficients": ropa_coefficients,
            "reaction_names": reaction_names,
            "reaction_indices": reaction_indices,
        }

        return ropa_result

    def RateOfProductionAnalysis2D(
        self,
        species: str,
        ropa_type: str,
        number_of_reactions: int = 10,
        region_location: dict = None,
        mass_ropa: bool = False,
    ) -> dict:
        widget = ROPA()
        widget.setResults(self.db)
        widget.setROPAType(ropa_type)
        widget.setSpecies(species)
        widget.setLocalValue(0)
        widget.setLowerBound(0)
        widget.setUpperBound(0)

        local_value_x = region_location["local_value_x"]
        local_value_z = region_location["local_value_z"]
        lower_value_x = region_location["lower_value_x"]
        lower_value_z = region_location["lower_value_z"]
        upper_value_x = region_location["upper_value_x"]
        upper_value_z = region_location["upper_value_z"]

        widget.RateOfProductionAnalysis2D(
            number_of_reactions,
            local_value_x,
            local_value_z,
            lower_value_x,
            upper_value_x,
            lower_value_z,
            upper_value_z,
        )

        reaction_indices = widget.reactions()
        ropa_coefficients = widget.coefficients()

        reaction_names = []
        for i in reaction_indices:
            reaction_names.append(self.km.formattedReactionNameFromIndex(i))

        if mass_ropa:
            ropa_coefficients = self.convert_tomass(ropa_coefficients, species)

        ropa_result = {
            "coefficients": ropa_coefficients,
            "reaction_names": reaction_names,
            "reaction_indices": reaction_indices,
        }

        return ropa_result

    def _sensitivity_phase(self, heterogeneous_sensitivity: bool) -> str:
        """Phase name ("gas", "surface", "liquid", "solid") the Sensitivity widget reads."""
        if not heterogeneous_sensitivity:
            return "gas"
        if self.kmhet is None:
            raise ValueError("heterogeneous_sensitivity=True requires phase-2 (surface/liquid/solid) kinetics")
        return self.db.phase()

    def SensitivityAnalysis(
        self,
        target: str,
        sensitivity_type: str,
        ordering_type: str = 'peak-values',
        normalization_type: str = 'max-value',
        local_value: float = 0,
        lower_value: float = 0,
        upper_value: float = 0,
        number_of_reactions: int = 10,
        heterogeneous_sensitivity: bool = False,
    ) -> dict:
        """
        Sensitivity analysis on the Sensitivities*.xml files of the Output folder.

        heterogeneous_sensitivity: use the phase-2 reactions (surface, liquid or solid,
            whichever kinetics is loaded) instead of the gas ones.
            Steady-state files (one sensitivity at the end of the run, e.g. the gas-phase
            sensitivities of a SurfacePSR) give that single value whatever sensitivity_type. For liquid/solid the
            coefficients refer to mass_i/m0 of the target (see getMassProfile) and the
            parameters are the reactions of kinetics.{liquid,solid}.xml.
        """
        widget = Sensitivity()

        widget.setResults(self.db)
        widget.setSensitivityType(sensitivity_type)
        widget.setOrderingType(ordering_type)
        widget.setNormalizationType(normalization_type)
        widget.setTarget(target)
        widget.setLocalValue(local_value)
        widget.setLowerBound(lower_value)
        widget.setUpperBound(upper_value)
        widget.prepare(self._sensitivity_phase(heterogeneous_sensitivity))
        widget.readSensitivityCoefficients()
        from .sensitivity_by_class import warn_steady_state
        warn_steady_state(widget, target, sensitivity_type)
        widget.sensitivityAnalysis(number_of_reactions)

        reaction_indices = widget.reactions()
        sensitivity_coefficients = widget.sensitivityCoefficients()

        kinmap = self.kmhet if heterogeneous_sensitivity else self.km
        reaction_names = [kinmap.formattedReactionNameFromIndex(i) for i in reaction_indices]

        return {
            "coefficients": sensitivity_coefficients,
            "reaction_names": reaction_names,
            "reaction_indices": reaction_indices,
        }

    def FluxAnalysis(
        self,
        species: str,
        element: str,
        flux_analysis_type: str,
        thickness: str,
        thickness_log_scale: bool,
        label_type: str,
        depth: int = 2,
        width: int = 5,
        threshold: float = 0,
        local_value: float = 0.01,
        heterogeneous_reactions: bool = False,
        net_flux: bool = False,
    ):
        """
        Element flux graph around `species`, at the point where the independent
        variable reaches `local_value`.

        net_flux: draw one arrow per pair of species, carrying the net flux
            F(a->b) - F(b->a) (dropped if not positive; species no longer reachable from
            `species` are dropped too). False gives the raw OpenSMOKE graph, which can
            show both a->b and b->a. Labels are relative to the source node's net total.

        heterogeneous_reactions: analyse the surface reactions instead of the gas ones.
            Consistently with the heterogeneous ROPA, only surface reactions
            are considered: species can be gas, site or bulk ones, but a gas
            species only shows its flux towards/from the surface. Requires
            surface kinetics (kinetics.surface.xml).
        """
        if heterogeneous_reactions and self.kmhet is None:
            raise ValueError("heterogeneous_reactions=True requires surface kinetics")
        kinmap = self.kmhet if heterogeneous_reactions else self.km

        widget = ROPA()

        widget.setResults(self.db)
        widget.setSpecies(species)
        widget.setElement(element)
        widget.setFluxAnalysisType(flux_analysis_type)
        widget.setLocalValue(local_value)
        widget.setThickness(thickness)
        widget.setThicknessLogScale(thickness_log_scale)
        widget.setLabelType(label_type)
        widget.setNetFlux(net_flux)
        widget.setDepth(depth)
        widget.setWidth(width)
        widget.setThreshold(threshold)

        widget.fluxAnalysis(heterogeneous_reactions)

        indexFirstName = widget.indexFirstName()
        indexSecondName = widget.indexSecondName()
        computedThickness = widget.computedThickness()
        computedLabel = widget.computedLabel()

        firstNames = []
        secondNames = []
        for i, j in enumerate(indexFirstName):
            firstNames.append(kinmap.speciesNameFromIndex(j))
            secondNames.append(kinmap.speciesNameFromIndex(indexSecondName[i]))
        Graph = GraphWriter(flux_analysis_type)  # , species, element)
        Graph = Graph.CreateGraph(firstNames, secondNames, computedThickness, computedLabel)

        return Graph

    def _species_class_widget(self, heterogeneous_reactions: bool = False):
        """
        Builds the C++ SpeciesClass widget.
        The <SpeciesClasses> block inside kinetics.xml (or kinetics.surface.xml when
        heterogeneous_reactions=True) is optional,
        This function is an intermediate to raise a clear python error
        instead of core-dumping as soon as the block is not found.
        """
        widget = SpeciesClass()
        widget.setResults(self.db)
        if heterogeneous_reactions and self.kmhet is None:
            raise ValueError("heterogeneous_reactions=True requires surface kinetics")
        widget.setPhases(heterogeneous_reactions)
        if not widget.speciesClassesAvailable():
            raise Exception(
                "The kinetic mechanism does not contain a <SpeciesClasses> block"
                + (" in kinetics.surface.xml" if heterogeneous_reactions else "")
                + ". Species-class post-processing is not available for this mechanism."
            )
        return widget

    def ElementalDistributionByClass(
        self,
        element: str,
        normalize: bool = True,
        heterogeneous_reactions: bool = False,
    ) -> pd.DataFrame:
        """
        Distribution of an atomic element across the species classes along the
        independent variable (e.g. time for a batch reactor).

        Args:
            element: element symbol as written in the mechanism (e.g. "C", "H", "O").
            normalize: if True every abscissa column sums to 1: the fraction of the overall
                atoms of the element (all species, classified or not) carried by each
                class. Species that belong to no class are not dropped from the total:
                if they carry the element they appear as an extra "UNCLASSIFIED" column.
                If False the values are moles of the element per unit mass of mixture
                (gas), or kmol of the element per m2 of active surface with
                heterogeneous_reactions=True (gas rho*omega/(MW*A/V), site Z*Gamma/occupancy, bulk
                massBulk/MW, the bulk masses being written per unit area [kg/m2]).
                Moles conserve as sum over all phases, but it does not necessarily conserve for
                single phases.
            heterogeneous_reactions: use the surface mechanism (gas + site + bulk species,
                surface classes completed by the gas ones; a phase with no classified
                species is gathered in one class, "GAS" or "BULK").

        Returns:
            DataFrame indexed by the independent variable, one column per class.
        """
        widget = self._species_class_widget(heterogeneous_reactions)
        widget.elementalDistribution(element, normalize)

        class_names = widget.elementalClassNames()
        fractions = np.array(widget.elementalFractions(), dtype=np.float64)  # [class][point]
        return pd.DataFrame(fractions.T, index=np.array(widget.abscissa()), columns=class_names)

    def ElementMolesBySpecies(
        self,
        element: str,
        heterogeneous_reactions: bool = False,
    ) -> pd.DataFrame:
        """
        Per-species (not per-class) moles-of-element-per-unit-mass-of-mixture along
        the independent variable (kmol of element per m2 of active surface with
        heterogeneous_reactions=True) - every species in the mechanism, classified or
        not. Shares its C++ numeric core with ElementalDistributionByClass (which
        aggregates this same computation by class); this is the per-species view
        elements_balance needs for its lumping/threshold logic. Does not require a
        <SpeciesClasses> block.

        Returns:
            DataFrame indexed by the independent variable, one column per species.
        """
        widget = SpeciesClass()
        widget.setResults(self.db)
        if heterogeneous_reactions and self.kmhet is None:
            raise ValueError("heterogeneous_reactions=True requires surface kinetics")
        widget.setPhases(heterogeneous_reactions)
        widget.elementMolesBySpecies(element)

        species_names = widget.speciesNames()
        moles = np.array(widget.elementMolesBySpeciesMatrix(), dtype=np.float64)  # [species][point]
        return pd.DataFrame(moles.T, index=np.array(widget.abscissa()), columns=species_names)

    def FluxAnalysisByClass(
        self,
        element: str,
        flux_analysis_type: str,
        class_name: str = None,
        species_name: str = None,
        flux_per_class: bool = True,
        thickness: str = "relative",
        thickness_log_scale: bool = True,
        label_type: str = "relative",
        depth: int = 2,
        width: int = 3,
        threshold: float = 0.02,
        local_value: float = 0.01,
        carbon_weighted: bool = True,
        net_flux: bool = False,
        auto_prune_diagonal: bool = True,
        heterogeneous_reactions: bool = False,
    ) -> dict:
        """
        Element flux between species classes at a point of the independent
        variable.

        The full directed class -> class element-flux matrix is computed from
        every reaction (no species-level pruning). ``depth``, ``width`` and
        ``threshold`` only prune the *graph*, which is walked breadth-first from
        a seed class: ``depth`` class generations, at most ``width`` links per
        class node, each link at least ``threshold`` % of that node's flux.
        ``flux_analysis_type`` picks the walk direction ("destruction" = where
        the element goes, "production" = where it comes from).

        auto_prune_diagonal (default True):
            Intra-class flux (a class's flux to itself) is typically far larger
            than any cross-class one and makes a heatmap of ``matrix``
            unreadable; the graph never draws it either way (self-loops are
            excluded from the walk). With the default, the diagonal of
            ``matrix`` is zeroed too, so the returned matrix is heatmap-ready.
            Pass False to get the raw diagonal back (e.g. to inspect intra-class
            activity numerically).

        Seed selection -- pass exactly one of:
            flux_per_class=True  (default): ``class_name`` -- walk from that class.
            flux_per_class=False:           ``species_name`` -- walk from the
                                            class that contains that species.

        net_flux (default False):
            Graph only: one arrow per pair of classes with the net flux, flux(a->b) - flux(b->a),
            percentages relative to the node's total net flux. "matrix" stays the gross directed matrix.

        carbon_weighted (default True):
            True  -- OpenSMOKE's element-flux weighting n_i*n_j*|R_r| / N_C,r
                (maps/FluxAnalysisMap.hpp::AnalyzeNetFluxes): the actual
                carbon-atom throughput. Faithful; note (bin carbon count)^2 makes
                soot-soot terms dominate a mechanism with lumped BINs.
            False -- each reaction contributes its own molar rate |R_r|, split
                between (source class, target class) pairs by the carbon share of
                each species. Bounded per reaction, so lumped soot/BIN classes
                stay comparable to small gas species.

        heterogeneous_reactions:
            Class fluxes from the surface reactions instead of the gas ones, between gas +
            site + bulk species.
            Classes are the surface <SpeciesClasses> completed by the gas ones; a phase with
            no classified species forms one class ("GAS" / "BULK"). species_name may be any
            gas, site or bulk species.

        Returns:
            {"matrix": DataFrame, rows = source class, columns = target class,
                       full directed element flux (diagonal zeroed unless
                       auto_prune_diagonal=False);
             "graph":  graphviz.Digraph of the pruned class walk}
        """
        widget = self._species_class_widget(heterogeneous_reactions)
        class_names = widget.classNames()
        kinmap = self.kmhet if heterogeneous_reactions else self.km

        if flux_per_class:
            if class_name is None or species_name is not None:
                raise ValueError(
                    "flux_per_class=True requires 'class_name' and no 'species_name'"
                )
            if class_name not in class_names:
                raise ValueError(
                    "class_name '{}' is not a species class in this mechanism; available: {}".format(
                        class_name, ", ".join(class_names)
                    )
                )
        else:
            if species_name is None or class_name is not None:
                raise ValueError(
                    "flux_per_class=False requires 'species_name' and no 'class_name'"
                )
            if species_name not in kinmap.speciesNames():
                raise ValueError(
                    "species_name '{}' is not in the mechanism".format(species_name)
                )

        widget.setFluxPerClass(flux_per_class)
        widget.setClassName(class_name or "")
        widget.setSpecies(species_name or "")
        widget.setElement(element)
        widget.setFluxAnalysisType(flux_analysis_type)
        widget.setThickness(thickness)
        widget.setThicknessLogScale(thickness_log_scale)
        widget.setLabelType(label_type)
        widget.setNetFlux(net_flux)
        widget.setDepth(depth)
        widget.setWidth(width)
        widget.setThreshold(threshold)
        widget.setLocalValue(local_value)
        widget.setCarbonWeighted(carbon_weighted)
        widget.setAutoPruneDiagonal(auto_prune_diagonal)
        widget.fluxByClass()

        matrix = pd.DataFrame(
            np.array(widget.fluxMatrix(), dtype=np.float64), index=class_names, columns=class_names
        )

        first_names = [class_names[a] for a in widget.indexFirstClass()]
        second_names = [class_names[b] for b in widget.indexSecondClass()]
        graph = GraphWriter(flux_analysis_type).CreateGraph(
            first_names, second_names, widget.computedThickness(), widget.computedLabel()
        )
        return {"graph": graph, "matrix": matrix}

    def ROPAByClass(
        self,
        class_name: str,
        ropa_type: str = "global",
        rxn_classes_file: str = None,
        rxns_sorted=None,
        group_by: tuple = ("classtype",),
        mode: str = "net",
        basis: str = "mass",
        n_bars: int = 15,
        local_value: float = 0.0,
        lower_value: float = 0.0,
        upper_value: float = 0.0,
        drop_unsorted: bool = False,
        normalize: bool = False,
        normalize_by_initial: str = None,
        rate_unit: str = "1/s",
        min_relative: float = 1e-6,
    ) -> dict:
        """ROPA of the species class ``class_name`` (``<SpeciesClasses>``), grouped by reaction class (class-groups
        file). Gas kinetics. How it is computed: ``ropa_by_class.py``; global/region cost one GetReactionRates call,
        whatever the size of the class.

        Args:
            class_name: species class, e.g. ``"SOOT-LIQUID-LIKE-PARTICLES"``.
            ropa_type: ``"local"`` | ``"global"`` | ``"region"``, as in RateOfProductionAnalysis.
            rxn_classes_file: class-groups file (``classtype`` blocks); needed unless ``rxns_sorted`` is given.
            rxns_sorted: result of ``ropa_by_class.classify_reactions`` / ``script_utils.get_sortedrxns``; pass it
                to classify the reactions once and reuse it across cases/classes/times.
            group_by: columns to group the reactions by, from ``classtype`` (group of the groups file),
                ``reactiontype`` (finest, the subclass), ``speciestype`` (main class, e.g. ``BIN-RSR``),
                ``bimoltype``. Several columns give labels like ``"INCEPTION | BIN-M"``.
            mode: ``"net"`` (one signed bar per group) or ``"split"`` (production and consumption bars per group).
            basis: ``"mass"`` (kg/m3/s, default) or ``"mole"`` (sum of species kmol/m3/s).
            n_bars: number of bars returned, largest |value| first (``table`` in the result keeps all groups).
            local_value, lower_value, upper_value: as in RateOfProductionAnalysis (independent variable).
            drop_unsorted: drop reactions whose group label contains ``UNSORTED`` (default: keep them).
            normalize: divide by the total gross production of the class (bars become fractions of it).
            normalize_by_initial: name of a reference species (e.g. ``"CH4"``): divide by its initial mass
                concentration ``rho(0) * Y_ref(0)`` [kg/m3] (``basis="mole"``: kmol/m3), so the bars are in 1/s,
                i.e. fraction of the initial reference mass converted per second (compares cases with different
                fuel loading / pressure). Mutually exclusive with ``normalize``.
            rate_unit: unit of the bars with ``normalize_by_initial``: ``"1/s"`` (default) or ``"%/ms"``.
            min_relative: bars smaller than this fraction of the largest one are dropped (numerical zeros).

        Returns:
            dict with the keys ``plot_bars`` needs (``coefficients``, ``reaction_names``, ``reaction_indices``:
            None) plus ``table`` (DataFrame: net / production / consumption per group), ``unit``, ``class_name``,
            ``ropa_type``, ``basis``, ``mode``, ``n_species``, ``total_production``, ``total_consumption``,
            ``unsorted_fraction`` (|flux| of UNSORTED reactions / total |flux|) and ``unlisted_reactiontypes``.
            Plot it with ``plot_ropa_by_class`` (or ``plot_bars_multiSimulation`` for several results).
        """
        from .ropa_by_class import ropa_by_class  # imports script_utils, which imports this module

        return ropa_by_class(self, class_name, ropa_type, rxn_classes_file, rxns_sorted, group_by, mode, basis,
                             n_bars, local_value, lower_value, upper_value, drop_unsorted, normalize,
                             normalize_by_initial, rate_unit, min_relative)

    def GetReactionRates(self, reaction_name: list = None, reaction_index: list = None, sum_rates: bool = False, heterogeneous_reactions = False):
        """Net rates of the given reactions at every output point [kmol/m3/s, kmol/m2/s for
        surface reactions].

        Returns a numpy array (reactions x points): one row per reaction, in the order given;
        sum_rates=True gives a single row, the sum. Row i is ``rates[i]``; ``rates.T`` is
        points x reactions (C-contiguous, no copy)."""
        if reaction_name is not None:
            if not heterogeneous_reactions: # If homogeneous, it will be false anyway
                reaction_index = [self.km.reactionIndexFromName(name=i) for i in reaction_name]
            else:
                reaction_index = [self.kmhet.reactionIndexFromName(name=i) for i in reaction_name]

        widget = ROPA()
        widget.setResults(self.db)
        widget.getReactionRates([int(i) for i in reaction_index], sum_rates, heterogeneous_reactions)

        if sum_rates:
            return np.asarray(widget.sumOfRates())[None, :]
        return widget.takeReactionRates()

    def GetFormationRates(
        self,
        formation_rate_type: str,
        species: str,
        units: str = "mole",
        heterogeneous_reactions: bool = False,
    ):
        widget = ROPA()
        widget.setResults(self.db)
        widget.getFormationRates(species, units, formation_rate_type, heterogeneous_reactions)
        formationRates = widget.formationRates()

        return formationRates

    def SensitivityCoefficients(
        self,
        target: str,
        normalization_type: str,
        reaction_name: str = None,
        reaction_index: int = None,
        heterogeneous_sensitivity: bool = False,
    ):
        """
        Normalized sensitivity profile of `target` to one reaction, over the whole abscissa.

        reaction_index: 0-based, the same convention as the "reaction_indices" returned by
            SensitivityAnalysis and as kinmap.reactionIndexFromName. The "R<n>" number in
            the reaction names is OpenSMOKE's 1-based numbering (R42 -> index 41).
        reaction_name: alternative to reaction_index.
        """
        if reaction_name is not None:
            kinmap = self.kmhet if heterogeneous_sensitivity else self.km
            reaction_index = kinmap.reactionIndexFromName(name=reaction_name)

        widget = Sensitivity()
        widget.setResults(self.db)
        widget.setSensitivityType("global")
        widget.setOrderingType("peak-values")
        widget.setNormalizationType(normalization_type)
        widget.setTarget(target)
        widget.setLocalValue(0.0)
        widget.setLowerBound(0.0)
        widget.setUpperBound(0.0)
        widget.prepare(self._sensitivity_phase(heterogeneous_sensitivity))
        widget.readSensitivityCoefficients()
        widget.getSensitivityProfile(reaction_index)
        sensitivity_coefficients = widget.sensitivityCoefficients()

        return sensitivity_coefficients

    def SensitivityAnalysisByClass(
        self,
        target: str,
        sensitivity_type: str = "global",
        ordering_type: str = "peak-values",
        normalization_type: str = "max-value",
        local_value: float = 0,
        lower_value: float = 0,
        upper_value: float = 0,
        heterogeneous_sensitivity: bool = False,
        group_by: tuple = ("speciestype", "reactiontype"),
        rxn_classes_file: str = None,
        reaction_groups: dict = None,
        unsorted: str = "single",
        merge_duplicates: bool = True,
        n_bars: int = 10,
        n_members: int = 3,
    ) -> dict:
        """Sensitivity of `target` to whole reaction classes (every reaction of a class scaled by one common
        factor) instead of single reactions. How it is computed: ``sensitivity_by_class.py``.

        The class sensitivity is the sum of the members' normalised profiles, reduced afterwards with the same
        sensitivity/ordering/normalization types and the same code as SensitivityAnalysis (same meaning of
        "max-value": the target's own max|y|). Targets: as SensitivityAnalysis, plus, on surface runs,
        ``Gamma-<phase>`` (site density) and ``massGas`` (no gas-mass profile in Output.xml: normalised by the
        largest single-parameter |dm/dlnA|, whatever normalization_type).

        Args:
            heterogeneous_sensitivity: classes of the surface mechanism (kinetics.surface.xml) instead of gas.
            group_by: label columns, as in ROPAByClass: ``speciestype`` (MainClass), ``reactiontype``
                (SubClass), ``classtype`` (group of the SubClass in ``rxn_classes_file``). Default: the pair
                MainClass | SubClass, e.g. ``"CSP-M | BONDFISSION_CH"``.
            rxn_classes_file: class-groups file, needed for ``classtype``.
            reaction_groups: dict 0-based reaction index -> label, replacing the mechanism's labels (reactions
                not in it are unclassified).
            unsorted: unclassified reactions: ``"single"`` (each its own bar, named after the reaction),
                ``"group"`` (one UNSORTED bar) or ``"drop"``.
            merge_duplicates: an unlabelled reverse/duplicate declaration of a labelled reaction joins that
                reaction's class (class-ROPA representative rule); reactions with their own label never move.
            n_bars: number of bars returned, largest |value| first.
            n_members: number of members listed per bar in ``top_members``.

        Returns:
            dict with the plot_bars keys (``coefficients``, ``reaction_names`` = bar labels,
            ``reaction_indices``: None) plus ``is_class``, ``class_members`` (0-based reaction indices),
            ``n_reactions``, ``top_members`` ([(reaction name, own coefficient), ...] per bar, largest first),
            ``profiles`` (normalised S(x) of each bar, bars x points) and ``x`` (independent variable).
        """
        from .sensitivity_by_class import class_sensitivity

        return class_sensitivity(self, target, sensitivity_type, ordering_type, normalization_type, local_value,
                                 lower_value, upper_value, heterogeneous_sensitivity, group_by, rxn_classes_file,
                                 reaction_groups, unsorted, merge_duplicates, n_bars, n_members)

    def convert_tomass(self, ropa_coefficients: list, species: str) -> list:
        """
        Function that converts the rate of production coefficients from mole
        units to mass units.
        Args:
            ropa_coefficients: list containing the rate of production
            coefficients
            species: species name
        Returns:
            list containing the rate of production coefficients in mass unit.
        """
        sp_idx = self.km.speciesIndexFromName(species)
        mwi = self.km.mw(sp_idx)
        ropa_coefficients = [c * mwi for c in ropa_coefficients]

        return ropa_coefficients

    def reactionrategroups(self, rxnnames_sr, xaxis: list, threshold: float = 0.01, heterogeneous_reactions = False):
        # reaction rates by groups (example: by class)
        # rxnnames_sr: series with labels and reaction names
        # xaxis
        # threshold: plot only if contributes above threshold% to the total rate
        rr = dict.fromkeys(rxnnames_sr.index)
        rrsum = pd.Series(index=rxnnames_sr.index, dtype=np.float64)
        for label, rxnnames in rxnnames_sr.items():
            rr[label] = np.array(self.GetReactionRates(
                reaction_name=rxnnames, sum_rates=True,
                heterogeneous_reactions=heterogeneous_reactions)[0])
            rrsum[label] = _trapz(y=rr[label], x=xaxis)

        # check cumulative contribution and filter based on threshold
        if (rrsum == 0).all():
            return pd.DataFrame(index=xaxis)
        rrsum /= np.sum(abs(rrsum))  # abs?
        filteredlabels = list(rrsum[abs(rrsum) > threshold].index)
        filtered_rr = [rr[key] for key in filteredlabels]
        rates_df = pd.DataFrame(np.array(filtered_rr).T, columns=filteredlabels, index=xaxis)

        return rates_df

    def cumulativerates(
        self,
        xaxis: list,
        ropa_dct: dict,
        rate_type: str = "PC",
        threshold: float = 0.01,
        heterogeneous_reactions: bool = False
    ):
        """""
        cumulative reaction rate matrix extract
        rate_type: 'PC' = net, 'P' = production, 'C' = consumption
        threshold: delete rates based on % contribution (default: keep only those contributing > 1%)
        xaxis: derived from output
        """""
        # 0. ropa DCT: sum coefficients for duplicates
        coefficients, indices, names, names_split = [], [], [], []
        allindices_array = np.array(ropa_dct["reaction_indices"])
        allcoeffs_array = np.array(ropa_dct["coefficients"])
        for i, idx in enumerate(allindices_array):
            if idx not in indices:
                indices.append(idx)
                names.append(ropa_dct["reaction_names"][i])
                names_split.append(ropa_dct["reaction_names"][i].split(": ")[1])
                if ropa_dct["reaction_indices"].count(idx) > 1:
                    positions = np.where((allindices_array == idx))[0]
                    coefficients.append(np.sum(allcoeffs_array[positions]))
                else:
                    coefficients.append(allcoeffs_array[i])

        # 1. ropa DF: indexes (positive or negative) and reaction names
        factor = [1.0 - 2.0 * (coeff < 0) for coeff in coefficients]
        ropa_df = pd.DataFrame(
            np.array([factor, names, names_split], dtype=object).T,
            index=indices,
            columns=["factor", "reaction_names", "reaction_names_split"],
        )

        if rate_type == "P":
            ropa_df = ropa_df[ropa_df["factor"].values > 0]
        elif rate_type == "C":
            ropa_df = ropa_df[ropa_df["factor"] < 0]

        # 2. get reaction rates
        # if cumulative rate and ropa sign agree: don't change sign; otherwise, do
        rr = dict.fromkeys(ropa_df.index)
        rrsum = pd.Series(index=ropa_df.index, dtype=np.float64)

        rrdel = []
        scannedidxs = []
        for idx in ropa_df.index:
            check = False

            rr_idx = np.array(self.GetReactionRates(
                reaction_index=[idx], heterogeneous_reactions=heterogeneous_reactions)[0])

            rrsum_idx = _trapz(y=rr_idx, x=xaxis)
            if (rrsum_idx * float(ropa_df["factor"][idx])) < 0:
                # integral and ropa have opposite signs: change sign
                rr_idx *= -1
                rrsum_idx *= -1

            # if the reaction corresponds to the bw rxn of an irrev rxn already treated: sum
            # look for bw rxn
            if "=>" in ropa_df["reaction_names_split"][idx]:
                prod, reac = ropa_df["reaction_names_split"][idx].split("=>")
                bwname = "=>".join([reac, prod])
                idxrs = ropa_df.index[ropa_df["reaction_names_split"] == bwname].tolist()
                for idxr in idxrs:
                    if idxr in scannedidxs:
                        rr[idxr] += rr_idx
                        rrsum[idxr] += rrsum_idx
                        ropa_df.loc[idxr, "reaction_names"] = ropa_df["reaction_names"][idx].replace("=>", "=")
                        rrdel.append(idx)
                        check = True

            # if a reaction with the same name was already analyzed: add flux to that
            rxnname = ropa_df["reaction_names_split"][idx]
            idxrs = ropa_df.index[ropa_df["reaction_names_split"] == rxnname].tolist()
            idxr_scanned = [idxr for idxr in idxrs if idxr in scannedidxs]
            if len(idxr_scanned) > 0:
                idxr = idxr_scanned[0]
                rr[idxr] += rr_idx
                rrsum[idxr] += rrsum_idx
                ropa_df.loc[idxr, "reaction_names"] = ropa_df["reaction_names"][idx].replace("=>", "=")
                rrdel.append(idx)
                check = True

            if check == False:
                # assign index
                rr[idx] = rr_idx
                rrsum[idx] = rrsum_idx
                scannedidxs.append(idx)
            elif check == True:
                del rr[idx]

        # drop indexes of bw rxn
        rrsum = rrsum.drop(labels=rrdel)
        # check cumulative contribution and delete based on threshold
        if (rrsum == 0).all():
            return pd.DataFrame(index=xaxis)
        rrsum /= np.sum(abs(rrsum))  # abs?
        filteredidxs = list(rrsum[abs(rrsum) > threshold].index)
        filtered_rr = [rr[key] for key in filteredidxs]

        # add to the names the cumulative % contribution
        names_wpct = []
        for idx in filteredidxs:
            name = ropa_df["reaction_names_split"][idx]
            pct = rrsum[idx] * 100
            names_wpct.append("{} {:.5f}%".format(name, pct))
        cumulativerates_df = pd.DataFrame(np.array(filtered_rr).T, columns=names_wpct, index=xaxis)

        return cumulativerates_df


# alternative : do a local ropa to set values; if you don't find the reaction,
# set the value to zero

    # ------------------------------------------------------------------
    #           Soot methods
    # ------------------------------------------------------------------

    # LG this is likely from previous OpenSMOKE versions, at the moment I think
    #    no solver prints the YSoot in the additional columns.
    def getYSootProfile(self, as_dataframe: bool = False): 
        return self._getAdditionalProfile("YSoot", as_dataframe)


    def _getAveragedSootProfile(
        self,
        key: str,
        prop,
        as_dataframe: bool = False,
        min_section: int = 5,
        weighting: str = "mass",
    ):
        """Shared implementation behind the averaged soot getters: `prop` is a
        per-BIN property (one value per BIN, e.g. self.soot.htoc()), averaged along
        the abscissa over the BINs with Bin_section >= min_section. weighting="mass"
        weighs each BIN by its soot mass, "carbon" by its moles of carbon, "number" by its
        primary particle count (numPP <= 0 counted as 1). NaN where there is no soot.
        Note: default weighting should be 'carbon' only for H/C ratio
        Args:
            key:

        """
        self._require_output(key)
        cols = self.soot.averagedProfile(prop, min_section, weighting)
        x = np.array(cols["abscissa"])
        y = np.array(cols["mean"])
        if as_dataframe:
            return pd.DataFrame(
                {key: y, "soot_mass[kg/m3]": np.array(cols["mass_kg_per_m3"])}, index=x
            )
        return x, y
    
    def getFvSootProfile(self, as_dataframe: bool = False, min_section: int = 5):
        """Soot volume fraction [-] along the abscissa.
        Needs a <SootProperties> block.

        Args:
            as_dataframe: return a DataFrame ("fv[-]", "soot_mass[kg/m3]",
                indexed by the independent variable) instead of the (x, fv)
                tuple.
            min_section: only BINs with Bin_section >= min_section count as soot.

        Returns:
            (x, fv) tuple of np.ndarray (independent variable, volume fraction),
            or a DataFrame (columns "fv[-]", "soot_mass[kg/m3]") when
            as_dataframe=True.
        """
        with np.errstate(divide="ignore"):
            specific_volume = 1.0 / np.array(self.soot.density())  # m3/kg
        df = self._getAveragedSootProfile(
            "1/rho_soot[m3/kg]", specific_volume, True, min_section, "mass"
        )
        mass = df["soot_mass[kg/m3]"].to_numpy()
        has_soot = mass > 0.0
        fv = np.zeros_like(mass)
        fv[has_soot] = df["1/rho_soot[m3/kg]"].to_numpy()[has_soot] * mass[has_soot]
        x = df.index.to_numpy()
        if as_dataframe:
            return pd.DataFrame({"fv[-]": fv, "soot_mass[kg/m3]": mass}, index=x)
        return x, fv

    def getFvProfileByClass(self, as_dataframe: bool = False, min_section: int = 5):
        """Soot volume fraction [-] along the abscissa, split by soot species class
        (e.g. SOOT-LIQUID-LIKE-PARTICLES, SOOT-PRIMARY-PARTICLES, SOOT-AGGREGATES-I).
        Needs both a <SootProperties> and a <SpeciesClasses> block in kinetics.xml.

        Each class gets the volume fraction of its own BINs, sum_b rho * omega_b / rho_soot_b
        (the same quantity as getFvSootProfile, restricted to the class), so if the classes
        partition the soot BINs their columns add up to getFvSootProfile. Only classes with at
        least one BIN with Bin_section >= min_section are returned; classes with no soot BIN
        (the gas ones) are left out.

        Args:
            as_dataframe: return a DataFrame instead of the tuple.
            min_section: only BINs with Bin_section >= min_section count as soot.

        Returns:
            (x, fv, class_names): x the independent variable (np.ndarray), fv the volume
            fractions as an array of shape (number of classes, number of points) and
            class_names the matching list of names; or, with as_dataframe=True, a DataFrame
            whose columns are the independent variable (named as in the Output, e.g.
            "time [s]") followed by one column per class.
        """
        self._require_output("getFvProfileByClass")
        self._require_kinetics("getFvProfileByClass")
        if not self.soot.sootAvailable():
            raise ValueError("The mechanism has no <SootProperties> block")
        if not self.km.hasSpeciesClasses():
            raise ValueError("The mechanism has no <SpeciesClasses> block")

        bin_species = set(self.soot.index())
        bin_section = dict(zip(self.soot.index(), self.soot.section()))
        class_names, fv_list, x = [], [], None
        for name, members in zip(self.km.speciesClassNames(), self.km.speciesClassMembers()):
            if not any(m in bin_species and bin_section[m] >= min_section for m in members):
                continue
            cols = self.soot.volumeFractionOfSpecies(list(members), min_section)
            x = np.array(cols["abscissa"])
            class_names.append(name)
            fv_list.append(np.array(cols["fv"]))

        if not class_names:
            raise ValueError("No species class contains soot BINs (Bin_section >= {})".format(min_section))

        fv = np.vstack(fv_list)
        if as_dataframe:
            df = pd.DataFrame(fv.T, columns=class_names)
            df.insert(0, self.db.independentVariableName(), x)
            return df
        return x, fv, class_names



    def getSSASootProfile(self, as_dataframe: bool = False, min_section: int = 5):
        """Mean soot specific surface area [m2/kg] along the abscissa, mass-weighted
        over the BINs with Bin_section >= min_section (total soot surface / total
        soot mass), each BIN having SSA = pi*Dpp**2*numPP/Bin_mass (numPP <= 0
        counted as 1). NaN where there is no soot. Needs a <SootProperties> block.

        Args:
            as_dataframe: return a DataFrame ("SSA[m2/kg]", "soot_mass[kg/m3]",
                indexed by the independent variable) instead of the (x, y) tuple.
            min_section: only BINs with Bin_section >= min_section count as soot.

        Returns:
            (x, y) tuple of np.ndarray (independent variable, SSA), or a
            DataFrame (columns "SSA[m2/kg]", "soot_mass[kg/m3]") when
            as_dataframe=True.
        """
        return self._getAveragedSootProfile(
            "SSA[m2/kg]", self.soot.ssa(min_section), as_dataframe, min_section, "mass"
        )



    def getDppSootProfile(self, as_dataframe: bool = False, min_section: int = 5):
        """Number-averaged primary-particle diameter Dpp [m] along the abscissa, over
        the BINs with Bin_section >= min_section, each BIN weighted by its primary
        particle count (numPP <= 0 counted as 1). NaN where there is no soot.
        Needs a <SootProperties> block.

        Args:
            as_dataframe: return a DataFrame ("Dpp[m]", "soot_mass[kg/m3]", indexed by
                the independent variable) instead of the (x, Dpp) tuple.
            min_section: only BINs with Bin_section >= min_section count as soot.
        """
        return self._getAveragedSootProfile(
            "Dpp[m]", self.soot.dpp(), as_dataframe, min_section, "number"
        )

    def getHtoCSootProfile(
        self, as_dataframe: bool = False, min_section: int = 5, weighting: str = "mass"
    ):
        """Mean soot H/C [-] along the abscissa over the BINs with
        Bin_section >= min_section. weighting="mass" is the mass-weighted mean of the
        per-BIN H/C; "carbon" gives exactly total H atoms / total C atoms. Needs a
        <SootProperties> block.

        Args:
            as_dataframe: return a DataFrame ("H/C[-]", "soot_mass[kg/m3]",
                indexed by the independent variable) instead of the (x, y) tuple.
            min_section: only BINs with Bin_section >= min_section count as soot.
            weighting: "mass" (mass-weighted mean of per-BIN H/C) or "carbon"
                (moles of H / moles of C).

        Returns:
            (x, y) tuple of np.ndarray (independent variable, H/C), or a
            DataFrame (columns "H/C[-]", "soot_mass[kg/m3]") when
            as_dataframe=True.
        """
        return self._getAveragedSootProfile(
            "H/C[-]", self.soot.htoc(), as_dataframe, min_section, weighting
        )

    def _build_soot_properties_dataframe(self):
        s = self.soot
        if not s.sootAvailable():
            return None
        species = self.km.speciesNames()
        names = [species[i] if 0 <= i < len(species) else None for i in s.index()]
        return pd.DataFrame(
            {
                "Bin_index": list(s.index()),
                "Bin_name": names,
                "nC[-]": list(s.nc()),
                "nH[-]": list(s.nh()),
                "nO[-]": list(s.no()),
                "H/C[-]": list(s.htoc()),
                "MW[kg/kmol]": list(s.mw()),
                "density[kg/m3]": list(s.density()),
                "mass[kg]": list(s.mass()),
                "volume[m3]": list(s.volume()),
                "Dsph[m]": list(s.dsph()),
                "Dcol[m]": list(s.dcol()),
                "Dpp[m]": list(s.dpp()),
                "Df[-]": list(s.df()),
                "numPP[#]": list(s.numpp()),
                "SSA[m2/kg]": list(s.ssa()),
                "Bin_section": list(s.section()),
            }
        )

    def SootPSD(
        self,
        local_value: float,
        particle_type: str = "all",
        diameter_type: str = "dmob",
        min_section: int = 1,
        correlation_name: str = "Kelesidis",
        merge_tol: float = 0.20,
        n_sections: int = 0,
    ):
        """Soot particle size distribution.
        Pre-requisite: the mechanism has to be compiled with SootProperties enabled.

        Args:
            local_value: coordinate at which the analysis is performed.
            particle_type: 
                "all" keeps every BIN with Bin_section >= min_section, each 
                    counted as one particle (BINliq are counted as numPP=1) 
                    -> PSD, dN/dlog10(d).
                "primary" -> the primary-particle size distribution (PPSD):
                    every BIN (single particles AND aggregates) contributes 
                    the primary particles it is made of, classified by that 
                    BIN's own dpp.
                    Only diameter_type="dpp" is valid with this.
            diameter_type: "dmob" mobility diameter dm = f(Dpp, numPP), 
                            "dpp" primary-particle diameter, 
                            "dcol" collision diameter, 
                            "dva" volume-equivalent sphere diameter.
            min_section: only BINs with Bin_section >= min_section are kept.
                Defaults to 1 here (OpenSMOKEpp standard).
            correlation_name: only used when diameter_type="dmob" - 
                Literature correlation used to describe the mobility diameter:
                "Kelesidis" -> dm = Dpp*numPP**0.45 (Kelesidis et al. 2017,
                    Carbon, 10.1016/j.carbon.2017.06.004).
                "Sorensen"  -> dm = Dpp*numPP**0.465 (Sorensen 2011, Aerosol
                    Sci. Technol., 10.1080/02786826.2011.560909).
                "Rissler"   -> dm = 0.794*Dpp*numPP**0.51 (Rissler et al. 2013,
                    Aerosol Sci. Technol., 10.1080/02786826.2013.791381).
            merge_tol: relative tolerance used to merge near-equal diameters
                into sections (representative = geometric mean) before
                dN/dlog10(d) is formed. Only used with n_sections=0.
            n_sections: how the diameters are grouped before dN/dlog10(d) is
                        formed.
                n_sections = 0, the old method is used, meaning a certain 
                        threshold is chosen to decide the diameter merge.
                n_sections < 0, the number of sections is automatically 
                        chosen depending on the number of soot sections 
                        (default: start from BIN1).
                n_sections > 0, user-imposed number of sections. 
                    

        Returns:
            A DataFrame (<d>[nm], <d>_min[nm], <d>_max[nm], N[#/m3], n_bins,
            Dlog10(<d>[nm]), dN/dlog10(<d>[nm])[#/m3]); the gas state actually
            used (abscissa, T, P, rho, MW) plus particle_type, diameter_type,
            min_section, correlation_name, local_value are in df.attrs. For
            particle_type="primary", N[#/m3] is a primary-particle number
            density and is what should be plotted directly (as
            ``plot_distribution`` does)
        """
        return compute_psd(
            self,
            local_value,
            particle_type=particle_type,
            diameter_type=diameter_type,
            min_section=min_section,
            correlation_name=correlation_name,
            merge_tol=merge_tol,
            n_sections=n_sections,
        )

    def SootPPSD(
        self,
        local_value: float,
        min_section: int = 5,
        merge_tol: float = 0.20,
        n_sections: int = 0,
    ):
        """Soot primary-particle size distribution (PPSD).
        Shortcut for ``SootPSD(local_value, particle_type="primary",
        diameter_type="dpp", ...)``; 
        N[#/m3] vs dpp[nm] is the quantity to plot.

        
        """
        return self.SootPSD(
            local_value,
            particle_type="primary",
            diameter_type="dpp",
            min_section=min_section,
            merge_tol=merge_tol,
            n_sections=n_sections,
        )

    def SootFluxByClass(
        self,
        classes=None,
        min_section: int = 5,
        region: tuple = None,
        pah_class: str = "LARGE_PAH_REACTIVITY",
    ):
        """Condensed-phase (soot) budgets of every reaction involving soot BINs, grouped by reaction class.
        Needs a <SootProperties> block; classes come from the SubClass labels of <ReactionClasses>
        (``UNSORTED`` without one). Details in ``soot_utilities/class_flux.py``.

        Each reaction r contributes w_r(x) = q_r(x) * sum_i nu_ir * g_i to a budget, the sum running over the
        BINs with Bin_section >= min_section: g = MW ("mass", kg/m3/s), 12.011*nC ("C", kgC/m3/s),
        MW/rho ("fv", 1/s). Reactions of `pah_class` are measured on the BIN1-4 (section < min_section)
        budget instead and left out of the totals; "mass_PAH"/"C_PAH" are the BIN1-4 budgets of every reaction.

        Args:
            classes: how SubClass labels become classes, either a class name -> tuple of subclass-name prefixes
                dict (checked in order) or the path of a class-groups file (``classtype`` blocks listing reaction
                types, exact match: the same file ROPAByClass uses). A subclass matching none goes to "Others".
                None = DEFAULT_SOOT_CLASSES (CRECK soot mechanisms).
            min_section: first BIN section of the condensed phase.
            region: (lower, upper) in abscissa units, as in Output.xml: profiles and integrals are restricted
                to those points. None = the whole domain.
            pah_class: class measured on the BIN1-4 budget (None for none).

        Returns:
            SootClassFlux: reactions table, rates, per-budget weights and integrals (W), plus grouped()/
            profile()/profiles() to sum them by class, subclass or reaction. For tables, reports and plots
            of one or more runs see soot_utilities.class_flux (budget_table, report, summary) and
            plotting_utilities.soot_flux_plots (plot_* and save_outputs).
        """
        return soot_class_flux(self, classes, min_section, region, pah_class)
