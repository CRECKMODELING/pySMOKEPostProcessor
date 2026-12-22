"""Sensitivity analysis by *reaction class* (rate rule) instead of by single reaction.

Question answered: "if I change a whole rate rule (every reaction of a class by the same factor), how much does
the target move?" - the useful question when the mechanism is built from rate rules, where a single reaction
cannot be tuned on its own.

How it is computed
------------------
The solver writes c_j(x) = dy/dA_j for each parameter j; the reader normalises it as
S_j(x) = c_j(x) * A_j / N(x), with N = y(x) ("local") or max|y| ("max-value"). N depends on the target only,
so scaling all the A_j of a class C by one factor lambda gives

    S_C(x) = sum_{j in C} S_j(x)        (chain rule, exact for these first-order sensitivities)

with the same normalisation as the single-reaction analysis. The window reduction (local value, peak,
area, absolute-area over the global/region window) is applied to S_C(x), after the sum: summing per-reaction
peaks would be wrong (peaks at different times), and members of opposite sign must cancel. The reduction and the
ordering are the C++ ones (``Sensitivity.reduceProfiles``), the same code as ``SensitivityAnalysis``.

Choices
-------
* Parameters: only the first NR (one per reaction). The gas-phase "(inf)" parameters of falloff/CABR reactions
  (written after them, when the solver computes them) are left out. Note that for falloff reactions OpenSMOKE's
  first parameter is the low-pressure A_0 (forcing dk/dA_0, including the F term), not a uniform scaling of
  k(T,P): its sensitivity vanishes towards the high-pressure limit.
* Labels: the mechanism's ``<ReactionClasses>`` block, through the ``ReactionClass`` widget. ``group_by`` takes
  the same column names as ``ROPAByClass``: ``speciestype`` (MainClass, e.g. ``CSP-M``), ``reactiontype``
  (SubClass, e.g. ``BONDFISSION_CH``), ``classtype`` (group of the SubClass in a class-groups file). Several
  columns are joined as ``"CSP-M | BONDFISSION_CH"``. ``reaction_groups`` (dict reaction index -> label)
  replaces the mechanism labels.
* Duplicate / reverse reactions (``merge_duplicates=True``, default): an *unclassified* reaction that is another
  declaration of a classified one (explicit reverse, duplicate) joins the class of its group's representative,
  chosen with the rule of the class ROPA (``ReactionClass.mergeDuplicates``: a classified member first, then the
  largest |sensitivity| with the reduction asked for, then the smallest index), applied to the labels in use. Unlike the ROPA, a reaction with its own label is never
  moved: a forward and a reverse labelled differently (e.g. ``BONDFISSION_CH`` / ``REC_H``) are two independent
  rate rules, and folding one into the other would change the class depending on the data. An all-unclassified
  group becomes one item (``unsorted="single"``), named after its representative.
* Steady-state files (one sensitivity computed at the end of the run and written several times, e.g. the gas-phase
  sensitivities of the SurfacePSR, whose Output.xml holds the transient): a single point, normalised against the
  target at the last Output.xml point, every sensitivity type gives the same value (a warning says so for local /
  region). Rankings and ratios do not depend on the normalisation there (one constant for every parameter).
* Unclassified reactions (any selected label ``UNSORTED``): ``unsorted="single"`` (default) keeps each one as its
  own bar, named after the reaction; ``"group"`` sums them into one ``UNSORTED`` bar; ``"drop"`` leaves them out.
"""

import warnings

import numpy as np

from .pySMOKEPostProcessor import ReactionClass, Sensitivity
from .species_budget import subclass_to_class

GROUPING_COLUMNS = ("speciestype", "reactiontype", "classtype")
UNSORTED = "UNSORTED"


def _sensitivity_widget(pp, target, sensitivity_type, ordering_type, normalization_type, local_value, lower_value,
                        upper_value, heterogeneous_sensitivity):
    widget = Sensitivity()
    widget.setResults(pp.db)
    widget.setSensitivityType(sensitivity_type)
    widget.setOrderingType(ordering_type)
    widget.setNormalizationType(normalization_type)
    widget.setTarget(target)
    widget.setLocalValue(local_value)
    widget.setLowerBound(lower_value)
    widget.setUpperBound(upper_value)
    widget.prepare(pp._sensitivity_phase(heterogeneous_sensitivity))
    widget.readSensitivityCoefficients()
    warn_steady_state(widget, target, sensitivity_type)
    return widget


def warn_steady_state(widget, target, sensitivity_type):
    """A steady-state file (e.g. gas-phase sensitivities of a SurfacePSR) has one value per parameter: every
    sensitivity type gives it, the local value and the region bounds are not used."""
    if widget.steadyState() and sensitivity_type != "global":
        warnings.warn("The sensitivities of '{}' are a single steady-state value (end of the run): the '{}' "
                      "sensitivity type gives the same result as 'global'".format(target, sensitivity_type))


def _reduce(widget, profiles):
    """Reduced value of every row (C++ reduction), in row order."""
    profiles = np.ascontiguousarray(profiles, dtype=np.float64)
    n = profiles.shape[0]
    values = np.zeros(n)
    if n == 0:
        return values
    widget.reduceProfiles(profiles, n)
    values[np.asarray(widget.reactions(), dtype=int)] = widget.sensitivityCoefficients()
    return values


def _reaction_labels(pp, heterogeneous, group_by, rxn_classes_file, reaction_groups):
    """(label per reaction or None if unclassified, ReactionClass widget or None)."""
    kinmap = pp.kmhet if heterogeneous else pp.km
    nr = kinmap.numberOfReactions()

    rc = None
    if heterogeneous and pp.heterogeneous_phase != "surface" and reaction_groups is None:
        raise ValueError("Reaction classes are only read for gas and surface kinetics: pass reaction_groups")
    if not (heterogeneous and pp.heterogeneous_phase != "surface"):
        rc = ReactionClass()
        rc.setHeterogeneous(heterogeneous)
        rc.setResults(pp.db)

    if reaction_groups is not None:
        labels = [None] * nr
        for index, label in reaction_groups.items():
            labels[int(index)] = str(label)
        return labels, rc

    if not rc.classesAvailable():
        raise ValueError("The mechanism has no <ReactionClasses> block: pass reaction_groups instead")
    group_by = tuple(group_by)
    if len(group_by) == 0 or not all(c in GROUPING_COLUMNS for c in group_by):
        raise ValueError("group_by columns must be among {}".format(GROUPING_COLUMNS))

    main = list(rc.mainClass())
    sub = list(rc.subClass())
    columns = {"speciestype": main, "reactiontype": sub}
    if "classtype" in group_by:
        if rxn_classes_file is None:
            raise ValueError("group_by 'classtype' needs rxn_classes_file")
        mapping, _ = subclass_to_class(rxn_classes_file, sub, UNSORTED)
        columns["classtype"] = [mapping[s] for s in sub]

    labels = []
    for i in range(nr):
        parts = [columns[c][i] for c in group_by]
        if UNSORTED in parts:
            labels.append(None)
        else:
            labels.append(" | ".join(parts))
    return labels, rc


def class_sensitivity(pp, target, sensitivity_type="global", ordering_type="peak-values",
                      normalization_type="max-value", local_value=0.0, lower_value=0.0, upper_value=0.0,
                      heterogeneous_sensitivity=False, group_by=("speciestype", "reactiontype"),
                      rxn_classes_file=None, reaction_groups=None, unsorted="single", merge_duplicates=True,
                      n_bars=10, n_members=3):
    """See ``PostProcessor.SensitivityAnalysisByClass``."""
    if unsorted not in ("single", "group", "drop"):
        raise ValueError("unsorted must be 'single', 'group' or 'drop'")
    if target == "massGas" and normalization_type == "local":
        warnings.warn("massGas has no profile in Output.xml: it is normalised by the largest single-parameter "
                      "|d(massGas)/dln A| of the run, 'local' and 'max-value' give the same values")

    kinmap = pp.kmhet if heterogeneous_sensitivity else pp.km
    nr = kinmap.numberOfReactions()

    widget = _sensitivity_widget(pp, target, sensitivity_type, ordering_type, normalization_type, local_value,
                                 lower_value, upper_value, heterogeneous_sensitivity)
    parameter_reaction = np.asarray(widget.parameterReaction(), dtype=int)
    if parameter_reaction.size < nr or np.any(parameter_reaction[:nr] != np.arange(nr)):
        raise ValueError("Unexpected sensitivity parameter layout (fewer parameters than reactions)")
    # one row per reaction: the "(inf)" falloff/CABR parameters (rows >= nr) are left out
    reaction_profiles = widget.normalizedProfiles()[:nr]
    if not np.any(reaction_profiles):
        # e.g. massGas in a constant-pressure PSR: the gas mass is fixed (m = mass flow rate * tau)
        warnings.warn("All the sensitivity coefficients of '{}' are zero".format(target))
    reaction_values = _reduce(widget, reaction_profiles)

    labels, rc = _reaction_labels(pp, heterogeneous_sensitivity, group_by, rxn_classes_file, reaction_groups)

    # owner = reaction whose label each reaction takes: itself, or, for an unclassified reaction, the
    # representative of its duplicate/reverse group. A reaction with its own label always keeps it: a forward and a
    # reverse labelled differently (BONDFISSION_CH / REC_H) are two independent rate rules.
    owner = np.arange(nr)
    if merge_duplicates and rc is not None:
        # duplicate groups from the mechanism (ReactionClass); representative with the mergeDuplicates rule, applied
        # to the labels in use here (reaction_groups / classtype may differ from the mechanism's MainClass):
        # a labelled member first, then the largest |value|, then the smallest index
        members_of_group = {}
        for i, g in enumerate(rc.mergeGroup()):
            members_of_group.setdefault(g, []).append(i)
        for members in members_of_group.values():
            if len(members) < 2:
                continue
            candidates = [i for i in members if labels[i] is not None] or members
            representative = min(candidates, key=lambda i: (-abs(reaction_values[i]), i))
            for i in members:
                if labels[i] is None:
                    owner[i] = representative

    # items (bars): one per class label, plus unclassified reactions as asked
    item_of_key = {}
    item_names = []
    item_is_class = []
    item_of_reaction = np.full(nr, -1)
    for i in range(nr):
        label = labels[owner[i]]
        if label is not None:
            key, name, is_class = ("class", label), label, True
        elif unsorted == "single":
            key, name, is_class = ("reaction", owner[i]), kinmap.formattedReactionNameFromIndex(int(owner[i])), False
        elif unsorted == "group":
            key, name, is_class = ("class", UNSORTED), UNSORTED, True
        else:
            continue
        if key not in item_of_key:
            item_of_key[key] = len(item_names)
            item_names.append(name)
            item_is_class.append(is_class)
        item_of_reaction[i] = item_of_key[key]

    selected = item_of_reaction >= 0
    item_profiles = np.zeros((len(item_names), reaction_profiles.shape[1]))
    np.add.at(item_profiles, item_of_reaction[selected], reaction_profiles[selected])

    widget.reduceProfiles(np.ascontiguousarray(item_profiles), min(n_bars, len(item_names)))
    order = [int(k) for k in widget.reactions()]
    coefficients = list(widget.sensitivityCoefficients())

    members_of_item = [[] for _ in item_names]
    for i in np.flatnonzero(selected):
        members_of_item[item_of_reaction[i]].append(int(i))

    top_members = []
    for k in order:
        members = sorted(members_of_item[k], key=lambda i: -abs(reaction_values[i]))[:n_members]
        top_members.append([(kinmap.formattedReactionNameFromIndex(i), float(reaction_values[i])) for i in members])

    x = np.asarray(pp.getIndependentVariableProfile())
    if widget.steadyState():
        x = x[-1:]  # one steady-state point, referred to the last Output.xml point
    return {
        "coefficients": coefficients,
        "reaction_names": [item_names[k] for k in order],  # plot_bars labels
        "reaction_indices": None,
        "is_class": [item_is_class[k] for k in order],
        "class_members": [members_of_item[k] for k in order],
        "n_reactions": [len(members_of_item[k]) for k in order],
        "top_members": top_members,
        "profiles": item_profiles[order],
        "x": x,
        "steady_state": bool(widget.steadyState()),
        "target": target,
        "sensitivity_type": sensitivity_type,
        "ordering_type": ordering_type,
        "normalization_type": normalization_type,
    }
