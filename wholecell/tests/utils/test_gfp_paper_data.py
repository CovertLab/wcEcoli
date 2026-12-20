"""
Tests for the GFP paper's shared data layer and panel naming.

These cover the parts that fail silently rather than loudly: decoding a
variant index into the wrong design, a ratio that divides by zero, a lineage
counted as surviving when it died, and a panel saved under the wrong label.
"""

import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from wholecell.analysis import gfp_paper_data as D
from wholecell.analysis import gfp_paper_style as style

GENE = D.GeneInfo(rna_id='NG001_RNA[c]', monomer_id='NG-GFP-MONOMER[c]',
	monomer_mass_fg=4.5e-5, length_nt=720.0, rnap_footprint_nt=50.0,
	ribosome_footprint_nt=24.0, s30_id='s30', s50_id='s50')

# The 2024-05-02 grid, whose decoding is known from its variant descriptions
OLD_GRID = {'variant': 'new_gene_internal_shift',
	'new_gene_expression_factors': [0, 7, 8, 9, 10],
	'new_gene_translation_efficiency_values': [10, 5, 1, 0.1, 0]}


class TestDesignDecoding(unittest.TestCase):
	def test_control(self):
		self.assertEqual(D.design_of('', OLD_GRID, 0), (0.0, 0.0))

	def test_known_grid_variants(self):
		# 10, 11 and 12 are medium/RBS 10, strong/RBS 5 and strong/RBS 1
		self.assertEqual(D.design_of('', OLD_GRID, 10), (8.0, 10.0))
		self.assertEqual(D.design_of('', OLD_GRID, 11), (9.0, 5.0))
		self.assertEqual(D.design_of('', OLD_GRID, 12), (9.0, 1.0))
		self.assertEqual(D.design_of('', OLD_GRID, 1), (7.0, 5.0))
		self.assertEqual(D.design_of('', OLD_GRID, 5), (7.0, 10.0))

	def test_every_grid_cell_once(self):
		factors = OLD_GRID['new_gene_expression_factors']
		efficiencies = OLD_GRID['new_gene_translation_efficiency_values']
		n = 1 + (len(factors) - 1) * len(efficiencies)
		decoded = [D.design_of('', OLD_GRID, v) for v in range(1, n)]
		expected = {(float(f), float(e)) for f in factors[1:]
			for e in efficiencies}
		self.assertEqual(set(decoded), expected)
		self.assertEqual(len(decoded), len(set(decoded)))

	def test_condition_offset_ignored(self):
		self.assertEqual(D.design_of('', OLD_GRID, 1011),
			D.design_of('', OLD_GRID, 11))

	def test_missing_metadata(self):
		# A new gene variant without its grid recorded cannot be decoded...
		with self.assertRaises(ValueError):
			D.design_of('', {'variant': 'new_gene_something'}, 3)
		# ...but a batch with no new gene designs is all no-GFP conditions.
		self.assertEqual(D.design_of('', {'variant': 'keff_estimate_scale'},
			3), (0.0, 0.0))

	def test_design_list_recorded_design_wins(self):
		from models.ecoli.sim.variants.new_gene_design_list import (
			NEW_GENE_DESIGNS)
		with tempfile.TemporaryDirectory() as batch:
			meta = os.path.join(batch, 'new_gene_design_list_000003',
				'metadata')
			os.makedirs(meta)
			expression, trl_eff = NEW_GENE_DESIGNS[3]
			with open(os.path.join(meta, 'description'), 'w') as f:
				f.write('New gene design 3: expression factor %s, translation'
					' efficiency %s, induced at generation 8'
					% (expression + 1, trl_eff))
			with self.assertWarns(UserWarning):
				self.assertEqual(D.design_of(batch,
					{'variant': 'new_gene_design_list'}, 3),
					(float(expression + 1), float(trl_eff)))
			with open(os.path.join(meta, 'description'), 'w') as f:
				f.write('New gene design 3: expression factor %s, translation'
					' efficiency %s, induced at generation 8'
					% (expression, trl_eff))
			self.assertEqual(
				D.design_of(batch, {'variant': 'new_gene_design_list'}, 3),
				(float(expression), float(trl_eff)))


class TestRatios(unittest.TestCase):
	def test_safe_ratio(self):
		out = D._safe_ratio([1.0, 2.0, 3.0, 4.0], [2.0, 0.0, -1.0, np.nan])
		np.testing.assert_array_equal(out[:1], [0.5])
		self.assertTrue(np.isnan(out[1:]).all())

	def test_derived_columns(self):
		df = pd.DataFrame({'active_ribosomes': [1000.0], 'free_ribosomes':
			[200.0], 'gfp_protein_mass_fg': [10.0], 'proteinMass': [100.0],
			'gfp_mrna': [50.0], 'all_mrna': [5000.0],
			'ribosomes_on_gfp': [400.0], 'rnap_on_gfp': [20.0],
			'gfp_promoter_copies': [2.0], 'active_rnap': [800.0],
			'ribosomes_making_gfp': [410.0], 'free_rnap': [200.0],
			'cellVolume': [1.0]})
		out = D.add_derived_columns(df, GENE).iloc[0]
		self.assertAlmostEqual(out['ribosomes_per_gfp_mrna'], 8.0)
		self.assertAlmostEqual(out['ribosome_spacing_nt'], 90.0)
		self.assertAlmostEqual(out['ribosome_ceiling_per_gfp_mrna'], 24.0)
		self.assertAlmostEqual(out['rnap_spacing_nt'], 72.0)
		# the share counts ribosomes by the protein they make, not by mRNA
		self.assertAlmostEqual(out['gfp_ribosome_share'], 0.41)
		self.assertAlmostEqual(out['total_rnap'], 1000.0)
		# 1,000 molecules in 1 fL is 1000 / (6.022e23 x 1e-15 L) M = 1.66 uM
		self.assertAlmostEqual(out['total_rnap_uM'], 1.6605, places=3)
		self.assertAlmostEqual(out['gfp_rnap_share'], 0.025)
		self.assertAlmostEqual(out['gfp_rnap_share_at_spacing_limit'],
			720 / 50 * 2 / 800)
		self.assertAlmostEqual(GENE.ribosomes_when_full, 30.0)


def _cycles():
	"""Two seeds, control plus one design; design seed 1 dies at gen 17."""
	rows = []
	for variant, promoter in ((0, 0.0), (5, 8.0)):
		for seed in (0, 1):
			last = 17 if (variant, seed) == (5, 1) else 23
			for gen in range(0, last + 1):
				growth = 1.0 if variant == 0 else 0.5 + 0.1 * seed
				rows.append(dict(variant=variant, seed=seed, generation=gen,
					promoter=promoter, rbs=promoter / 8 * 5, divided=gen < last
					or last == 23, growth_rate_per_h=growth * (1 + seed),
					doubling_time_min=60.0))
	return pd.DataFrame(rows)


class TestLineages(unittest.TestCase):
	def setUp(self):
		self.cycles = _cycles()
		self.lineages = D.lineage_table(self.cycles, GENE)

	def test_survival(self):
		survived = self.lineages.set_index(['variant', 'seed'])['survived']
		self.assertTrue(survived[(0, 0)])
		self.assertTrue(survived[(5, 0)])
		self.assertFalse(survived[(5, 1)])

	def test_window_excludes_the_cycle_that_did_not_divide(self):
		row = self.lineages.set_index(['variant', 'seed']).loc[(5, 1)]
		self.assertEqual(row['n_window_cycles'], 1)        # gen 16 only

	def test_growth_is_relative_to_the_same_seed(self):
		rel = self.lineages.set_index(['variant', 'seed'])[
			'relative_growth_rate']
		# seed 1 control grows at 2.0, its design at 1.2
		self.assertAlmostEqual(rel[(5, 1)], 0.6)
		self.assertAlmostEqual(rel[(5, 0)], 0.5)

	def test_design_uses_survivors_only(self):
		designs = D.design_table(self.lineages, GENE).set_index('variant')
		# Variant 5 lost one of two lineages, which is below the marking
		# threshold of FAILED_LINEAGE_COUNT, but its mean still uses the
		# survivor only -- marking and averaging are separate rules.
		self.assertFalse(designs.loc[5, 'failed'])
		self.assertEqual(designs.loc[5, 'n_lineages_survived'], 1)
		self.assertAlmostEqual(designs.loc[5, 'relative_growth_rate'], 0.5)
		self.assertFalse(designs.loc[0, 'failed'])

	def test_representative_seed_is_a_survivor(self):
		# Variant 5 has one surviving lineage (seed 0) and one lost (seed 1).
		self.assertEqual(D.representative_seed(self.lineages, 5), 0)
		self.assertIsNone(D.representative_seed(self.lineages, 99))

	def test_marking_threshold(self):
		from wholecell.analysis import gfp_paper_constants as C
		# A design is marked once it loses FAILED_LINEAGE_COUNT lineages.
		# The rule is a count, so it does not depend on how many seeds the
		# design ran: one loss out of 35 and one out of 5 are both unmarked,
		# two losses are marked either way. A design that lost nothing, and
		# one that was never run, are never marked.
		self.assertEqual(C.FAILED_LINEAGE_COUNT, 2)
		marked = D.lost_too_many([35, 35, 5, 5, 5, 0], [34, 33, 4, 3, 5, 0])
		self.assertEqual(list(marked),
			[False, True, False, True, False, False])
		self.assertTrue(D.lost_too_many(35, 0))


class TestPanelName(unittest.TestCase):
	def test_label_from_manifest(self):
		with tempfile.NamedTemporaryFile('w', suffix='.tsv',
				delete=False) as f:
			f.write('panel\tcontent\tscript\n')
			f.write('3F\tx\tmodels/ecoli/analysis/variant/gfp_paper_foo.py\n')
			f.write('2B\ty\tmodels/ecoli/analysis/variant/gfp_paper_bar.py\n')
			f.write('2C\ty\tmodels/ecoli/analysis/variant/gfp_paper_bar.py\n')
			manifest = f.name
		try:
			self.assertEqual(style.panel_name('/x/gfp_paper_foo.py',
				manifest=manifest), 'Figure_3F_foo')
			self.assertEqual(style.panel_name('gfp_paper_foo.py', 'growth',
				manifest=manifest), 'Figure_3F_foo_growth')
			with self.assertRaises(ValueError):
				style.panel_name('gfp_paper_bar.py', manifest=manifest)
			with self.assertRaises(ValueError):
				style.panel_name('gfp_paper_missing.py', manifest=manifest)
		finally:
			os.remove(manifest)

	def test_every_figure_3_script_is_in_the_real_manifest(self):
		for script in ('gfp_paper_transcriptome_scatter.py',
				'gfp_paper_gfp_mrna_growth_rbs_0.py',
				'gfp_paper_rnap_spacing_on_gfp.py',
				'gfp_paper_ribosome_spacing.py',
				'gfp_paper_ribosomes_per_gfp_mrna_vs_pool_ceiling.py',
				'gfp_paper_share_of_active_rnap_vs_ribosomes.py',
				'gfp_paper_growth_vs_gfp_ribosome_share_per_cycle.py'):
			self.assertTrue(style.panel_name(script).startswith('Figure_3'))


class TestAssemblerLineage(unittest.TestCase):
	"""assemble_figures defaults 5A and 6A to 1B's representative lineage."""

	def _sidecar(self, directory, content):
		import json
		with open(os.path.join(directory, 'Figure_1B_x.json'), 'w') as f:
			json.dump(content, f)

	def test_field_then_notes(self):
		from runscripts.gfp_paper import assemble_figures as A
		manifest = {'1B': ('variant', 'x')}
		with tempfile.TemporaryDirectory() as d:
			self.assertIsNone(A.representative_lineage(manifest, [d]))
			self._sidecar(d, {'notes': 'Showcase = variant 6 (GFP 0.349 of'
				' proteome); representative lineage seed 5. 40 bins.'})
			self.assertEqual(A.representative_lineage(manifest, [d]),
				'v000006_s000005')
			self._sidecar(d, {'representative': {'variant': 4, 'seed': 12},
				'notes': 'Showcase = variant 6; representative lineage seed 5'})
			self.assertEqual(A.representative_lineage(manifest, [d]),
				'v000004_s000012')


class TestAssemblerBatches(unittest.TestCase):
	"""Each panel is taken from its own batch's directory first."""

	def test_panel_dirs(self):
		from runscripts.gfp_paper import assemble_figures as A
		tagged = A.parse_panel_dirs(['B2=b2/pf', 'B1=b1/pf', 'other/pf'])
		self.assertEqual(tagged, [('B2', 'b2/pf'), ('B1', 'b1/pf'),
			(None, 'other/pf')])
		batches = {'1B': ['B2'], '2B': ['B1'], '4H': ['M1', 'B1'], '1A': []}
		self.assertEqual(A.panel_dirs('1B', tagged, batches),
			(['b2/pf', 'other/pf', 'b1/pf'], 'B2'))
		self.assertEqual(A.panel_dirs('2B', tagged, batches),
			(['b1/pf', 'other/pf', 'b2/pf'], 'B1'))
		self.assertEqual(A.panel_dirs('4H', tagged, batches)[0][0], 'b1/pf')
		self.assertEqual(A.panel_dirs('1A', tagged, batches),
			(['other/pf', 'b2/pf', 'b1/pf'], None))


class TestRbsColour(unittest.TestCase):
	def test_fixed_per_value(self):
		self.assertEqual(style.rbs_color(5), style.rbs_color(5.0))
		self.assertNotEqual(style.rbs_color(1), style.rbs_color(10))
		self.assertEqual(style.rbs_color(0), style.RBS_ZERO_COLOR)


if __name__ == '__main__':
	unittest.main()


class TestFigure5Helpers(unittest.TestCase):
	def test_ties_split_credit(self):
		# step 1: protein 0, rRNA 0 (tie); step 2: rRNA alone limits;
		# step 3: protein alone (needs 2 copies, has 2 -> 1 per copy)
		free = np.array([[0, 0], [5, 1], [2, 3]])
		credit, tied = D.split_limiting_credit(free, [2, 1])
		np.testing.assert_allclose(credit, [(0.5 + 0 + 1) / 3,
			(0.5 + 1 + 0) / 3])
		self.assertAlmostEqual(tied, 1 / 3)
		self.assertAlmostEqual(credit.sum(), 1.0)

	def test_replichore_fraction(self):
		class Stub:
			pass
		sim = Stub()
		sim.process = Stub()
		sim.process.replication = Stub()
		sim.process.replication.replichore_lengths = (100, 50)
		np.testing.assert_allclose(D.replichore_fraction(sim,
			[0, 50, 100, -25, -50]), [0, 0.5, 1, 0.5, 1])

	def test_seed_matched_ratio_skips_unmatched_and_dead(self):
		lineages = pd.DataFrame({'variant': [0, 0, 5, 5, 5],
			'seed': [0, 1, 0, 1, 2], 'survived': [True, True, True, False,
			True], 'x': [2.0, 4.0, 1.0, 1.0, 9.0]})
		r = D.seed_matched_ratio(lineages, 5, 'x')
		self.assertEqual(r['n'], 1)           # seed 1 died, seed 2 unmatched
		self.assertAlmostEqual(r['mean'], 0.5)

	def test_nearest_design(self):
		designs = pd.DataFrame({'variant': [0, 1, 2, 3], 'promoter':
			[0, 8, 8, 9], 'n_lineages_survived': [5, 5, 5, 0],
			'gfp_proteome_share': [0.0, 0.10, 0.30, 0.35]})
		self.assertEqual(D.nearest_design(designs, 0.35)['variant'], 2)
		self.assertEqual(D.nearest_design(designs, 0.0)['variant'], 1)

	def test_pooled_response(self):
		rows = []
		for seed in (0, 1):
			for event in (0, 1):
				rows.append(dict(seed=seed, generation=16, event=event,
					window='pre', window_lo=-2, window_hi=0, n_steps=100,
					x=1.0))
				rows.append(dict(seed=seed, generation=16, event=event,
					window='post_0_2', window_lo=0, window_hi=2,
					n_steps=50, x=1.0 + seed))
		r = D.pooled_response(pd.DataFrame(rows), 'x', n_boot=200).iloc[0]
		# pre rate 4/400; post rate (2 + 4)/200 -> ratio 3
		self.assertAlmostEqual(r['ratio'], 3.0)
		self.assertEqual(r['n_events'], 4)
		self.assertLessEqual(r['lo'], r['ratio'])
		self.assertGreaterEqual(r['hi'], r['ratio'])


class TestGridAgreement(unittest.TestCase):
	def test_paper_constants_match_the_variant_that_runs(self):
		"""The analysis grid must be the grid the B1 variant actually runs."""
		from models.ecoli.sim.variants import new_gene_internal_shift as N
		from wholecell.analysis import gfp_paper_constants as C
		self.assertEqual(C.NEW_GENE_EXPRESSION_FACTORS,
			N.NEW_GENE_EXPRESSION_FACTORS)
		self.assertEqual(C.NEW_GENE_TRANSLATION_EFFICIENCY_VALUES,
			N.NEW_GENE_TRANSLATION_EFFICIENCY_VALUES)

	def test_keff_variant_index_layout(self):
		"""M2 lays out GFP designs x k_eff settings and decodes back."""
		from models.ecoli.sim.variants import (
			new_gene_internal_shift_with_keff as M2)
		self.assertEqual(M2.N_VARIANTS,
			len(M2.GFP_DESIGNS) * len(M2.KEFF_SETTINGS))
		seen = set()
		for index in range(M2.N_VARIANTS):
			gfp_index, keff_index = M2.decode(index)
			self.assertEqual(
				index, gfp_index * len(M2.KEFF_SETTINGS) + keff_index)
			seen.add((gfp_index, keff_index))
		self.assertEqual(len(seen), M2.N_VARIANTS)
		for bad in (-1, M2.N_VARIANTS):
			with self.assertRaises(ValueError):
				M2.decode(bad)
		# Variant 0 must be the plain control: no GFP and no k_eff bound.
		self.assertEqual(M2.decode(0), (0, 0))
		self.assertEqual(M2.GFP_DESIGNS[0], (0, 0))
		self.assertIsNone(M2.KEFF_SETTINGS[0])

	def test_keff_arms_are_comparable(self):
		"""M2's tightness levels must be a subset of M1's, or Figure 4H
		would be comparing the wildtype and GFP arms at different bounds."""
		from models.ecoli.sim.variants import keff_estimate_scale as M1
		from models.ecoli.sim.variants import (
			new_gene_internal_shift_with_keff as M2)
		bounded = [m for m in M2.KEFF_SETTINGS if m is not None]
		self.assertTrue(set(bounded) <= set(M1.MULTIPLIERS),
			'M2 settings %s are not all in M1 %s'
			% (bounded, M1.MULTIPLIERS))

	def test_keff_gfp_designs_hold_the_promoter_fixed(self):
		"""Figure 4 is about translational demand, so only RBS may vary."""
		from models.ecoli.sim.variants import (
			new_gene_internal_shift_with_keff as M2)
		promoters = {expression for expression, _ in M2.GFP_DESIGNS[1:]}
		self.assertEqual(promoters, {8})

	def test_keff_applies_its_own_gfp_designs(self):
		"""
		M2 must induce from its own GFP_DESIGNS, not by handing the index to
		new_gene_design_list.induce_new_gene_design.

		The two ladders differ from index 2 on, and both the variant's
		description string and gfp_paper_data.design_of read GFP_DESIGNS, so
		delegating would run one design while reporting another -- a silently
		mislabelled batch rather than a visibly wrong one.
		"""
		import inspect
		from models.ecoli.sim.variants import (
			new_gene_design_list as DL,
			new_gene_internal_shift_with_keff as M2)

		# The premise: the ladders really are different, so the distinction
		# matters. If they are ever reconciled this assert should be revisited.
		shared = min(len(M2.GFP_DESIGNS), len(DL.NEW_GENE_DESIGNS))
		self.assertNotEqual(
			list(M2.GFP_DESIGNS[:shared]), list(DL.NEW_GENE_DESIGNS[:shared]),
			'GFP_DESIGNS and NEW_GENE_DESIGNS now agree; this test assumed'
			' they differ')

		# Check code tokens, not raw text: the docstrings legitimately explain
		# why the delegating call is not used, and naming it there is fine.
		import ast
		tree = ast.parse(inspect.getsource(M2))
		names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
		names |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
		for node in ast.walk(tree):
			if isinstance(node, ast.ImportFrom):
				names |= {a.asname or a.name for a in node.names}
		self.assertNotIn(
			'induce_new_gene_design', names,
			'M2 must not delegate induction to new_gene_design_list')
		self.assertIn('_induce_design', names)

		# The scheduled callable reads GFP_DESIGNS, not the other ladder.
		induce = ast.parse(inspect.getsource(M2._induce_design))
		induce_names = {n.id for n in ast.walk(induce)
			if isinstance(n, ast.Name)}
		self.assertIn('GFP_DESIGNS', induce_names)
		self.assertNotIn('NEW_GENE_DESIGNS', induce_names)
