# SPDX-License-Identifier: AGPL-3.0-only
"""User-supplied exploratory conditions, and the fence around them.

Buehler (Reymond group) asked for user-defined thresholds like logP and TPSA,
on the condition that they are labelled exploratory rather than passed off as
validated criteria. Edwards (Imperial) asked, separately, for conditions that
are ranges and disjunctions. This covers the first and draws the line at the
second.

Two things are under test. The behaviour: a condition is read strictly or
refused, and it filters the population the way its bound says. And the fence:
an exploratory condition is NOT a registry knob, so it cannot enter the
strict-to-loose order the frontier and answer #3 are built on, and it applies
to every specification equally so it changes no comparison between them. The
fence is the whole reason the label is safe to offer, so it is asserted
directly and not left to inspection.
"""

import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "py"))

import knobs as knobs_mod  # noqa: E402
import propose as propose_mod  # noqa: E402
import sweep as sweep_mod  # noqa: E402

import pyarrow as pa  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import Descriptors, rdMolDescriptors  # noqa: E402

RDLogger.DisableLog("rdApp.*")

# The loosest reading of every knob: nitrogen as any basic nitrogen, no bound
# on weight, flexibility to nine. Chosen so the KNOBS keep every amine below,
# and the only thing that then removes a molecule is the exploratory bound --
# which is what isolates it for the test.
LOOSEST = {"nitrogen": "basic_nitrogen",
           "rotatable": "rotatable_le_9",
           "weight": "mw_unbounded"}


class ReadingAnExploratoryCondition(unittest.TestCase):

    def test_a_well_formed_bound_is_normalised(self):
        [cond] = knobs_mod.parse_exploratory(
            [{"descriptor": "logp", "comparator": "<", "value": 3,
              "basis": "lead-like ceiling, exploratory"}])
        self.assertEqual(cond["descriptor"], "logp")
        self.assertEqual(cond["comparator"], "<")
        # An int in, a float out: the value is a number the comparator uses,
        # not whatever JSON happened to carry it as.
        self.assertEqual(cond["value"], 3.0)
        self.assertIsInstance(cond["value"], float)
        self.assertEqual(cond["basis"], "lead-like ceiling, exploratory")

    def test_absent_is_no_conditions_not_an_error(self):
        self.assertEqual(knobs_mod.parse_exploratory(None), [])
        self.assertEqual(knobs_mod.parse_exploratory(""), [])

    def test_a_registry_descriptor_is_refused(self):
        """Molecular weight is a knob with a provenance and a published source.
        Letting it in here as an unvalidated bound would route it around the
        audit the registry exists to make possible."""
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "mw", "comparator": "<", "value": 450,
                  "basis": "x"}])

    def test_an_unknown_comparator_is_refused(self):
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "logp", "comparator": "~", "value": 3,
                  "basis": "x"}])

    def test_a_missing_basis_is_refused(self):
        """The label's whole value is that the reason is never blank."""
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "logp", "comparator": "<", "value": 3}])
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "logp", "comparator": "<", "value": 3,
                  "basis": "   "}])

    def test_a_non_numeric_value_is_refused(self):
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "logp", "comparator": "<", "value": "3",
                  "basis": "x"}])
        # A bool is an int in Python; it is not a threshold.
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "logp", "comparator": "<", "value": True,
                  "basis": "x"}])

    def test_a_range_or_extra_field_is_refused_with_a_pointer(self):
        """A second bound is a range, and a range is the separate change that
        is not implemented. It is refused whole, not read as its first half."""
        with self.assertRaises(knobs_mod.ExploratoryError):
            knobs_mod.parse_exploratory(
                [{"descriptor": "logp", "comparator": "<", "value": 3,
                  "basis": "x", "lower": 1}])


class ApplyingTheBound(unittest.TestCase):

    def test_the_conjunction_is_an_and(self):
        conds = knobs_mod.parse_exploratory([
            {"descriptor": "logp", "comparator": "<", "value": 3, "basis": "a"},
            {"descriptor": "tpsa", "comparator": ">", "value": 20, "basis": "b"},
        ])
        # Caffeine: logP ~ -1.0 (passes <3) and TPSA ~ 58 (passes >20).
        caffeine = Chem.MolFromSmiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C")
        self.assertTrue(knobs_mod.exploratory_survives(caffeine, conds))
        # Fails the second bound alone, so the conjunction fails.
        low_tpsa = knobs_mod.parse_exploratory(
            [{"descriptor": "tpsa", "comparator": ">", "value": 200,
              "basis": "b"}])
        self.assertFalse(knobs_mod.exploratory_survives(caffeine, low_tpsa))

    def test_empty_passes_everything(self):
        self.assertTrue(knobs_mod.exploratory_survives(
            Chem.MolFromSmiles("CCO"), []))


class TheFenceAroundExploratory(unittest.TestCase):
    """The properties that make the label safe to offer."""

    def test_it_is_not_a_knob(self):
        for name in knobs_mod.EXPLORATORY_DESCRIPTORS:
            self.assertNotIn(name, knobs_mod.KNOBS)
            self.assertNotIn(name, knobs_mod.ORDER)

    def test_it_never_enters_the_frontier_machinery(self):
        """strictness(), the step count and enumerate_variants() are all keyed
        on ORDER, which holds only knobs. There is nowhere for an exploratory
        descriptor to appear as a relaxation step."""
        baseline = dict(LOOSEST)
        variants_without = sweep_mod.enumerate_variants(baseline)
        # Presence of exploratory conditions changes nothing about which
        # variants exist or how far apart they are: those come from ORDER.
        self.assertEqual(knobs_mod.ORDER, tuple(knobs_mod.KNOBS))
        self.assertTrue(all(set(v.choices) == set(knobs_mod.KNOBS)
                            for v in variants_without))

    def test_descriptions_carry_the_caveat(self):
        [row] = knobs_mod.describe_exploratory(knobs_mod.parse_exploratory(
            [{"descriptor": "logp", "comparator": "<", "value": 3,
              "basis": "exploratory ceiling"}]))
        self.assertEqual(row["provenance"], knobs_mod.EXPLORATORY)
        self.assertIn("not validated", row["caveat"])
        self.assertIn("excluded from the relaxation frontier", row["caveat"])
        self.assertEqual(row["basis"], "exploratory ceiling")


# Amines chosen to straddle a logP bound: every one carries a basic nitrogen
# and sits under the loose weight and flexibility bounds, so the KNOBS keep
# them all and the exploratory logP bound is the only thing that can remove
# one. The exact logP values are not asserted -- the expectation is recomputed
# from the same descriptor the gate uses -- so the test cannot drift if RDKit's
# model is revised; it only requires that the set has members on both sides.
LIBRARY = [
    "CCN",                       # ethylamine, low logP
    "CCCCN",                     # butylamine, low logP
    "NCc1ccccc1",                # benzylamine, low-ish logP
    "NCc1ccc(-c2ccccc2)cc1",     # 4-phenylbenzylamine, higher logP
    "NCCc1ccc2ccccc2c1",         # 2-naphthylethylamine, higher logP
    "CCO",                       # ethanol: no basic nitrogen, fails the knob
]


def _write_library(directory):
    path = Path(directory) / "mini.parquet"
    pq.write_table(pa.table({"smiles": LIBRARY}), path)
    return path


def _passes_knobs(mol, choices):
    """Mirrors Variant.consider's survival test, from the public registry."""
    nit = knobs_mod.setting("nitrogen", choices["nitrogen"])["test"]
    rot_limit = knobs_mod.setting("rotatable", choices["rotatable"])["limit"]
    mw_limit = knobs_mod.setting("weight", choices["weight"])["limit"]
    return (Descriptors.MolWt(mol) < mw_limit
            and rdMolDescriptors.CalcNumRotatableBonds(mol) <= rot_limit
            and nit(mol))


class TheGateInAFullPass(unittest.TestCase):

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.path = _write_library(self._tmp.name)
        self.conds = knobs_mod.parse_exploratory(
            [{"descriptor": "logp", "comparator": "<", "value": 2.0,
              "basis": "exploratory lead-like ceiling"}])
        # The expectation, recomputed from the registry and the same
        # descriptor the gate uses -- not hard-coded counts.
        import smiles as smiles_mod
        mols = [m for m in (smiles_mod.parse(s) for s in LIBRARY) if m]
        self.parseable = len(mols)
        self.kept_by_knobs = [m for m in mols if _passes_knobs(m, LOOSEST)]
        self.kept_by_both = [m for m in self.kept_by_knobs
                             if knobs_mod.exploratory_survives(m, self.conds)]
        # The bound applied by itself, over the whole read population -- what
        # eliminating_conditions reports.
        self.kept_by_bound_alone = [
            m for m in mols if knobs_mod.exploratory_survives(m, self.conds)]

    def tearDown(self):
        self._tmp.cleanup()

    def test_the_set_exercises_the_gate_in_both_directions(self):
        # Otherwise the assertions below would pass vacuously.
        self.assertGreater(len(self.kept_by_both), 0)
        self.assertLess(len(self.kept_by_both), len(self.kept_by_knobs))

    def test_the_sweep_counts_only_what_passes_the_bound(self):
        without = sweep_mod.Variant(dict(LOOSEST))
        sweep_mod.run(str(self.path), [without])
        self.assertEqual(without.survivors, len(self.kept_by_knobs))

        with_gate = sweep_mod.Variant(dict(LOOSEST))
        summary = sweep_mod.run(str(self.path), [with_gate],
                                exploratory=self.conds)
        self.assertEqual(with_gate.survivors, len(self.kept_by_both))

        # The gated molecules are read, just not kept: the population the share
        # is a fraction of must not shrink, or every share in the output would
        # silently be taken over a different denominator.
        self.assertEqual(summary["evaluated"], self.parseable)

    def test_the_exact_recount_agrees_with_the_gated_sweep(self):
        [measured] = propose_mod.exact_scaffold_counts(
            str(self.path), [dict(LOOSEST)], None, self.conds)
        self.assertEqual(measured["survivors"], len(self.kept_by_both))

    def test_eliminating_conditions_reports_the_bound_alone(self):
        alone = sweep_mod.eliminating_conditions(
            str(self.path), dict(LOOSEST), exploratory=self.conds)
        self.assertEqual(len(alone["exploratory_alone"]), 1)
        row = alone["exploratory_alone"][0]
        self.assertEqual(row["descriptor"], "logp")
        self.assertEqual(alone["read"], self.parseable)
        # Counted alone over the whole read population, not the knob survivors.
        self.assertEqual(row["keeps"], len(self.kept_by_bound_alone))
        self.assertIn("basis", row)


if __name__ == "__main__":
    unittest.main()
