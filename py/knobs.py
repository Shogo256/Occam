# SPDX-License-Identifier: AGPL-3.0-only
"""The knobs a screening specification can turn, and where each setting comes from.

This is the registry a proposal is allowed to draw on. Every setting carries a
provenance, and only two kinds are permitted:

  published    the setting is written in a published rule, so substituting it
               stays inside what that rule already claims. Richter et al. 2017
               state the first eNTRy condition as an ionisable nitrogen, with
               an unhindered primary amine as the best case -- so moving from
               the primary-amine pattern to any basic nitrogen is a move within
               the published rule, not a new chemical claim.

  relaxation   the setting only moves a numeric threshold. A threshold this
               study chose can be loosened or tightened without asserting any
               chemistry, because the assertion was never there to begin with.
               The molecular weight ceiling is the clear case: the published
               rules set no upper bound on size at all.

Anything that would be a new chemical claim is marked `unjustified` and must
never be proposed. The point of the registry is that a proposal can be audited
by reading one line: either a paper says it, or it is a number being moved.

There is a fourth provenance, `exploratory`, and it is not one of the three
above: it is a condition the user supplies that no published rule here covers,
a logP or TPSA cut-off chosen to explore rather than to assert. It is NEVER
produced by a proposal -- only read from a request -- and two things keep it
from contaminating the audit the three provenances above exist to support.
It is not a knob: it has no strict-to-loose ladder here, so it never enters
strictness(), the relaxation count, enumerate_variants() or the frontier, and
nothing can loosen it because there is no looser setting of it to move to. And
it applies to every specification in a run equally, as a flat filter on the
population, so it changes no comparison between variants. The output lists it
under its own label with the user's stated basis -- which is not a citation
and is not checked -- so the one-line audit of the published/relaxation
frontier stays intact. Its definition lives below, at EXPLORATORY.

Nothing here encodes medicinal chemistry judgement. "Widen to secondary amines
because they are also basic" is a claim about chemistry that this project
cannot verify, so it appears only where a published rule already covers it.
"""

import math
import operator
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))

from rdkit import Chem  # noqa: E402
from rdkit.Chem import Descriptors, rdMolDescriptors  # noqa: E402

PUBLISHED = "published"
RELAXATION = "relaxation"
UNJUSTIFIED = "unjustified"

# The eNTRy rule's own pattern, from Richter et al., Nature 2017 (n = 68).
ENTRY_PRIMARY_AMINE = Chem.MolFromSmarts("[$([N;H2;X3][CX4]),$([N;H3;X4+][CX4])]")
# A secondary amine on carbon. Inside "ionisable nitrogen" as the paper words
# the condition, and narrower than the basic-nitrogen pattern below.
SECONDARY_AMINE = Chem.MolFromSmarts("[$([N;H1;X3]([CX4])[CX4]),$([N;H2;X4+]([CX4])[CX4])]")
# Any nitrogen basic around pH 7.4: the broadest reading of the same condition.
BASIC_NITROGEN = Chem.MolFromSmarts(
    "[$([NX3;H0,H1,H2;!$(N[!#6]);!$(N*=[O,N,S]);!$(N#*);!$([N][a])]),$([NX4+;!$(N*=[O,N,S])])]"
)


def _match(pattern):
    return lambda mol: mol.HasSubstructMatch(pattern)


# Each knob lists its settings from strictest to loosest. A proposal moves
# along this order and reports how far it moved.
KNOBS = {
    "nitrogen": {
        "question": "which nitrogen counts as the ionisable one",
        "settings": [
            {"name": "primary_amine",
             "test": _match(ENTRY_PRIMARY_AMINE),
             "provenance": PUBLISHED,
             "source": "Richter et al. 2017: 'unhindered primary amine best'"},
            {"name": "primary_or_secondary_amine",
             "test": lambda mol: (mol.HasSubstructMatch(ENTRY_PRIMARY_AMINE)
                                  or mol.HasSubstructMatch(SECONDARY_AMINE)),
             "provenance": PUBLISHED,
             "source": "Richter et al. 2017 states the condition as an ionisable "
                       "nitrogen; a secondary amine on carbon is one"},
            {"name": "basic_nitrogen",
             "test": _match(BASIC_NITROGEN),
             "provenance": PUBLISHED,
             "source": "the broadest reading of the same published condition: "
                       "any nitrogen basic around pH 7.4"},
        ],
    },
    "rotatable": {
        "question": "how flexible a molecule may be",
        "settings": [
            {"name": "rotatable_le_5", "limit": 5, "provenance": PUBLISHED,
             "source": "Richter et al. 2017, third eNTRy condition"},
            {"name": "rotatable_le_7", "limit": 7, "provenance": RELAXATION,
             "source": "the published limit moved; no chemical claim"},
            {"name": "rotatable_le_9", "limit": 9, "provenance": RELAXATION,
             "source": "the published limit moved; no chemical claim"},
        ],
    },
    "weight": {
        "question": "the upper bound on molecular weight",
        "caution": "This is NOT a permeability knob. Richter et al. 2017, the "
                   "source of the other conditions here, states of its own 68 "
                   "compounds that 'there is also no correlation between "
                   "accumulation and molecular weight', and that accumulation "
                   "'does not increase with lower ClogD7.4'. Measured here, "
                   "loosening 450 to 600 changed the survivor count by 1.1x "
                   "against 2.8x for rotatable bonds, which agrees. Treat this "
                   "knob as a size and drug-likeness bound, not as a reason to "
                   "expect entry.",
        "settings": [
            {"name": "mw_under_450", "limit": 450.0, "provenance": RELAXATION,
             "source": "chosen by the request; the published rules set no bound"},
            {"name": "mw_under_600", "limit": 600.0,
             "provenance": PUBLISHED + " (secondary: verbatim quote in Richter "
                                       "et al. 2017; the 2008 paper was not read "
                                       "directly)",
             "source": "O'Shea & Moser 2008 J Med Chem 51:2871 report that "
                       "antibiotics effective against Gram-negative pathogens "
                       "'almost always have a molecular weight of less than 600 Da' "
                       "(quoted verbatim by Richter et al. 2017). This is a range "
                       "statement about what exists, not a cut-off they recommend. "
                       "This study reached the same bound independently after a "
                       "1,281 Da glycopeptide ranked first with no bound at all."},
            {"name": "mw_unbounded", "limit": float("inf"), "provenance": PUBLISHED,
             "source": "Richter et al. 2017 set no upper bound on size"},
        ],
    },
}

# WHAT BARRIER THESE CONDITIONS ARE ABOUT
#
# Every setting in KNOBS comes from the eNTRy rules, which are about entry
# into GRAM-NEGATIVE BACTERIA -- accumulation across an outer membrane with
# efflux. They are not a general permeability rule and they are not a rule
# about any other barrier.
#
# Recorded as a field because without it nothing can notice the mismatch. The
# blood-brain barrier data in this repository (B3DB, 7,807 compounds with
# BBB+/BBB- labels) is a different barrier with different chemistry: entry
# into Gram-negatives wants an ionisable nitrogen and a positive charge, and
# the literature on brain penetration does not. Screening a BBB library with
# these conditions would run to completion and report nothing wrong, which is
# the failure the slice check exists to prevent, in another place.
APPLIES_TO = {
    "barrier": "the Gram-negative outer membrane",
    "source": "Richter et al., Nature 545:299 (2017), the eNTRy rules",
    "not": "they are not a general permeability rule, and not a rule about "
           "any other "
           "barrier. In particular not the blood-brain barrier, where the "
           "positive charge these conditions select for is not what the "
           "literature associates with penetration",
    "what_would_extend_it": "a registry for the other barrier, with its own "
                            "settings and its own published source per "
                            "setting. Not these settings pointed at other "
                            "data",
}

# The order a specification's settings are enumerated and reported in. Derived
# from the registry rather than written out, because it was written out in four
# places and retiring a knob had to find all four.
ORDER = tuple(KNOBS)

# Knobs that were in the registry and were taken out, with what the decision
# rested on. A retired knob is kept here rather than deleted so that a request
# naming it can be refused with a reason instead of falling into the list of
# phrases nothing was read from.
RETIRED = {
    "charge": {
        "retired": "2026-10-11",
        "was": "the formal charge of the enumerated structure",
        "why": "the knob did not measure the quantity a request means by "
               "charge. ZINC22 splits each tranche by PREDICTED PROTONATION "
               "STATE at pH 7.4; this knob read the FORMAL CHARGE OF THE "
               "STRUCTURE AS DRAWN. The two are different quantities that "
               "share a word, and only the first is what a request about "
               "charge is asking for. The measurement below shows the knob "
               "cannot reach the population it appears to select: in the "
               "sample taken from the -M slice, the slice whose molecules are "
               "predicted to carry -1, no molecule was drawn with a negative "
               "formal charge at all.",
        "not_the_reason": "the knob was not retired for being inert. It is "
                          "not inert: 23 of 20,000 molecules sampled from the "
                          "-O slice carry a formal charge of +1, so the "
                          "setting does remove molecules. Whether that "
                          "removal is visible depends on how many survivors a "
                          "screen has, which is a property of the run and not "
                          "of the knob.",
        "where_it_went": "a request about charge selects a library slice. See "
                         "BLOCKED['library_charge_slice'] for the slices and "
                         "what each one means. py/occam.py refuses a charge "
                         "word rather than reading it as a slice, for the same "
                         "reason it refuses 'MW under 500' rather than "
                         "rounding it to 450.",
    },
}

# Knobs that cannot be turned, with the reason. A proposal that would need one
# of these has to say so instead of substituting something else.
BLOCKED = {
    "library_charge_slice": {
        "why": "ZINC22 splits each tranche by predicted protonation state at pH "
               "7.4 -- N neutral, O +1, M -1, P +2 or more -- and that choice is "
               "made when the file is downloaded, not by any knob here. It is "
               "recorded as blocked because getting it wrong silently selects "
               "against the published rule. Measured in zinc-22x H29P240: "
               "primary amines are 0.21% of -N, 2.46% of -O and 13.06% of -P, a "
               "62-fold range. Richter et al. 2017 report 12 of 41 positively "
               "charged compounds accumulating against 0 of 39 neutral and 0 of "
               "20 negative, so -N is the slice their data says does not "
               "accumulate. The screen of 2026-10-09 used -N alone.",
        "slices": {
            "-N": "predicted neutral at pH 7.4",
            "-O": "predicted +1 at pH 7.4",
            "-M": "predicted -1 at pH 7.4",
            "-P": "predicted +2 or more at pH 7.4",
        },
        # Structured so that a refusal can offer a measured alternative rather
        # than the advice "screen -O or -P instead", which is a sentence and
        # not an answer. The same figures appear in the prose of "why" above;
        # these are the ones code reads.
        "primary_amine_share": {"-N": 0.0021, "-O": 0.0246, "-P": 0.1306},
        "primary_amine_share_measured_on": "zinc-22x H29P240, 20,000 per slice",
        "where": {"-N": "data/work/zinc", "-O": "data/work/zinc_O",
                  "-M": "data/work/zinc_M", "-P": "data/work/zinc_P"},
        # This replaces a sentence that read "every slice is written in neutral
        # form". Three of the four slices sampled contain molecules drawn with
        # a formal charge, so that sentence was too strong. The numbers below
        # carry the tranche, the sample size and the seed, because the sentence
        # they replace stated a count of 19,971 that nothing recorded how to
        # reproduce -- and a rerun got 19,977.
        "formal_charge_as_drawn": {
            "what_this_is": "a measurement of THIS sample, not a property of "
                            "ZINC22. Run py/charge_slices.py to reproduce it.",
            "tranche": "zinc-22x H29P240",
            "sample": 20000,
            "seed": 0,
            "measured": "2026-10-11",
            "per_slice": {
                "-N": {"sampled": 20000, "formal_charge_zero": 20000,
                       "other": {}},
                "-O": {"sampled": 20000, "formal_charge_zero": 19977,
                       "other": {"+1": 23}},
                "-P": {"sampled": 17775, "formal_charge_zero": 17775,
                       "other": {},
                       "note": "the whole slice, not a sample"},
                "-M": {"sampled": 20000, "formal_charge_zero": 19989,
                       "other": {"+1": 11},
                       "note": "drawn from a pool of the first 80,000 "
                               "molecules of a PARTIAL download of this "
                               "slice. The pool is a prefix of a prefix, so "
                               "this is a measurement of that pool and not of "
                               "the slice"},
            },
            "what_it_does_not_say": "a count of 0 in a sample of 20,000 is an "
                                    "observation of none, not an absence. It "
                                    "bounds the share at roughly 0.015% at "
                                    "95%, and no lower. In particular, no "
                                    "molecule drawn with a NEGATIVE formal "
                                    "charge appeared in the -M sample, which "
                                    "is a statement about that sample of that "
                                    "partial download.",
        },
        "what_would_unblock": "download the -O and -P slices of the same tranche "
                              "and screen them too, or make the slice an "
                              "explicit field of the request so it cannot be "
                              "chosen by accident",
    },
    "target_identity": {
        "why": "no dataset here records what a compound acted on. Every label "
               "found is binary active/inactive, so no setting of any knob can "
               "make a target-specific question answerable.",
        "what_would_unblock": "an assay with the target recorded per compound",
    },
    "globularity": {
        "why": "the second eNTRy condition is globularity <= 0.25, which needs a "
               "3D conformer. Nothing in this pipeline generates one, so the "
               "published rule is applied with two of its three conditions.",
        "what_would_unblock": "a conformer generator, and a decision about which "
                              "conformer counts",
        "definition_if_implemented": "Richter et al. 2017 define globularity as "
                                     "the inverse condition number of the "
                                     "covariance matrix of the atomic "
                                     "coordinates: 1 is a perfect sphere, 0 a "
                                     "flat or linear object. Benzene is 0, "
                                     "adamantane 1. Observed values in that "
                                     "paper: ampicillin 0.12, penicillin G 0.17, "
                                     "deoxynybomycin 0.02.",
        "measured_inert": {
            "library": "zinc-22x H29P240",
            "share_passing": 1.0,
            "sampled": 300,
            "median": 0.075,
            "max": 0.247,
            "threshold": 0.25,
            "what": "every molecule sampled passes, so applying this condition "
                    "changes nothing on this library. Reporting it as applied "
                    "would be a true statement about the code and a false one "
                    "about the screen.",
        },
        "note": "GramNegAccum's raw table4.csv carries a computed 'glob' column, "
                "so the training side could use it even while the ZINC side "
                "cannot. That makes it usable for fitting and unusable for "
                "screening, which is a worse trap than not having it.",
    },
}


class Retired(KeyError):
    """A record names a knob that has since been taken out of the registry.

    Raised rather than worked around. A record written under an older registry
    describes a screen this code would not run, and quietly dropping the knob
    would reinterpret what was asked -- which is the failure this whole module
    is arranged to prevent.
    """


def settings_of(knob):
    if knob in RETIRED and knob not in KNOBS:
        body = RETIRED[knob]
        raise Retired(
            f"{knob!r} was retired on {body['retired']}. {body['why']} "
            f"Where it went: {body['where_it_went']}")
    return KNOBS[knob]["settings"]


def unreadable(names):
    """Which of these knob names this registry can no longer act on."""
    return [name for name in names if name not in KNOBS]


def setting(knob, name):
    for candidate in settings_of(knob):
        if candidate["name"] == name:
            return candidate
    raise KeyError(f"{knob} has no setting {name!r}; "
                   f"available: {[s['name'] for s in settings_of(knob)]}")


def strictness(knob, name):
    """Where a setting sits in its knob's order, 0 being strictest."""
    return [s["name"] for s in settings_of(knob)].index(name)


# A FOURTH PROVENANCE, FOR CONDITIONS THE USER SUPPLIES AND NO PAPER COVERS
#
# published / relaxation / unjustified are the whole of what a PROPOSAL may
# draw on, and they all describe the eNTRy registry above, whose settings sit
# in a strict-to-loose order so a relaxation is one step along it. `exploratory`
# is none of those: it is read from a request, never emitted, and it is fenced
# from the frontier by construction (it is not a knob; it applies to every
# specification equally). The module docstring states the contract; this is
# the machinery.
#
# One bound per condition. Ranges ([lo, hi]) and disjunction (clause OR clause)
# are a SEPARATE change to the knob grammar and to what the frontier means, and
# parse_exploratory() refuses a two-bound or multi-field condition with a
# pointer to that work rather than half-implementing it here.
EXPLORATORY = "exploratory"

_COMPARATORS = {
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
}

# The descriptors a user may put an exploratory bound on. Deliberately small:
# each is a single RDKit call with a stable definition, and each is a quantity
# the eNTRy registry does NOT already own. Molecular weight is a knob, so it is
# not here -- a weight bound goes through the registry, where it is a
# relaxation with a provenance, not through this. The two Buehler (Reymond
# group) named, logP and TPSA, are exactly these.
EXPLORATORY_DESCRIPTORS = {
    "logp": {
        "label": "calculated logP (Crippen/RDKit MolLogP)",
        "unit": "logP",
        "compute": lambda mol: Descriptors.MolLogP(mol),
    },
    "tpsa": {
        "label": "topological polar surface area (RDKit CalcTPSA)",
        "unit": "A^2",
        "compute": lambda mol: rdMolDescriptors.CalcTPSA(mol),
    },
}

_EXPLORATORY_CAVEAT = ("user-supplied, no published basis, not validated; "
                       "applied to every specification and excluded from the "
                       "relaxation frontier")


class ExploratoryError(ValueError):
    """A supplied exploratory condition cannot be read. Raised, not guessed
    around -- the same discipline the prose parser follows: nothing is
    rounded, defaulted or redirected to a field it did not name."""


def parse_exploratory(raw):
    """Normalise a spec's user-supplied exploratory conditions.

    Returns a list of {descriptor, comparator, value, basis}. Raises
    ExploratoryError on anything it cannot read, naming what is allowed. An
    absent field is no conditions, not an error.
    """
    if raw in (None, ""):
        return []
    if not isinstance(raw, list):
        raise ExploratoryError(
            "the 'exploratory' field must be a list of conditions, each an "
            "object with descriptor, comparator, value and basis.")
    out = []
    for i, item in enumerate(raw):
        where = f"exploratory condition {i + 1}"
        if not isinstance(item, dict):
            raise ExploratoryError(
                f"{where} must be an object, not {type(item).__name__}.")
        extra = set(item) - {"descriptor", "comparator", "value", "basis"}
        if extra:
            raise ExploratoryError(
                f"{where} has unexpected field(s) {sorted(extra)}. A single "
                f"bound is exactly descriptor, comparator, value, basis. A "
                f"range is two bounds and disjunction is OR between clauses; "
                f"both are a separate change that is not implemented, so "
                f"neither is accepted in half-form here.")
        descriptor = item.get("descriptor")
        if descriptor not in EXPLORATORY_DESCRIPTORS:
            raise ExploratoryError(
                f"{where}: {descriptor!r} is not a descriptor an exploratory "
                f"bound can be put on. Available: "
                f"{sorted(EXPLORATORY_DESCRIPTORS)}. Molecular weight is a "
                f"registry knob, not an exploratory descriptor.")
        comparator = item.get("comparator")
        if comparator not in _COMPARATORS:
            raise ExploratoryError(
                f"{where}: comparator {comparator!r} is not one of "
                f"{sorted(_COMPARATORS)}. One bound only.")
        value = item.get("value")
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ExploratoryError(
                f"{where}: value must be a number, got {value!r}.")
        if not math.isfinite(value):
            raise ExploratoryError(
                f"{where}: value must be finite, got {value!r}.")
        basis = item.get("basis")
        if not isinstance(basis, str) or not basis.strip():
            raise ExploratoryError(
                f"{where}: a non-empty 'basis' is required. It is the user's "
                f"own stated reason for the bound, recorded verbatim and shown "
                f"with every mention of the condition. It is NOT a citation "
                f"and is not checked -- but the audit line must never be "
                f"blank, which is the whole point of the label.")
        out.append({"descriptor": descriptor, "comparator": comparator,
                    "value": float(value), "basis": basis.strip()})
    return out


def exploratory_survives(mol, conditions):
    """True if `mol` passes every exploratory condition (a conjunction).

    Empty conditions pass everything. Each condition is one bound on one
    descriptor, combined with AND -- the same way the registry knobs are.
    (OR between conditions is the disjunction change, and is not here.)
    """
    for cond in conditions:
        value = EXPLORATORY_DESCRIPTORS[cond["descriptor"]]["compute"](mol)
        if not _COMPARATORS[cond["comparator"]](value, cond["value"]):
            return False
    return True


def describe_exploratory(conditions):
    """Rows for the output and the record: each condition with its label and
    the standing caveat, so it is never shown without it."""
    rows = []
    for cond in conditions:
        body = EXPLORATORY_DESCRIPTORS[cond["descriptor"]]
        rows.append({
            "descriptor": cond["descriptor"],
            "label": body["label"],
            "comparator": cond["comparator"],
            "value": cond["value"],
            "unit": body["unit"],
            "basis": cond["basis"],
            "provenance": EXPLORATORY,
            "caveat": _EXPLORATORY_CAVEAT,
        })
    return rows


def describe():
    out = {"knobs": {}, "blocked": BLOCKED,
           "exploratory_descriptors": {
               name: {"label": body["label"], "unit": body["unit"],
                      "provenance": EXPLORATORY}
               for name, body in EXPLORATORY_DESCRIPTORS.items()}}
    for knob, body in KNOBS.items():
        out["knobs"][knob] = {
            "question": body["question"],
            "settings": [{"name": s["name"], "provenance": s["provenance"],
                          "source": s["source"]} for s in body["settings"]],
        }
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(describe(), indent=2))
