"""
GFP designs crossed with kcat upper bounds (batch M2).

Figure 4 asks whether enzyme supply is what slows GFP cells. Answering that
needs both arms of two axes: a ladder of GFP levels, and a ladder of kcat
tightness including an untightened arm. The earlier version of this variant
crossed the whole GFP grid with a single kcat setting, which cannot show that
tightening changes the answer, so the trade is reversed here -- fewer GFP
designs, a tightening ladder.

The grid is 6 GFP designs x 4 kcat settings = 24 variants, laid out as

	index = gfp_index * len(KCAT_SETTINGS) + kcat_index

so each GFP design's four kcat settings sit next to each other.

GFP designs hold the promoter at expression factor 8 (10x the weakest) and
move only the ribosome binding site, because Figure 4 is about translational
demand and moving transcription at the same time would confound it. The
designs are listed explicitly rather than taken from the factorial grid, as
in new_gene_design_list, so this batch does not depend on the state of
NEW_GENE_TRANSLATION_EFFICIENCY_VALUES.

kcat settings are the untightened control plus max(v2_gap, v2_smoothed_max)
at 100%, 60% and 20%. Those three are a subset of the M1 ladder, so the GFP
and wildtype arms are directly comparable at the same tightness, which is
what Figure 4H plots.

This batch carries its own untightened arm and its own no-GFP control
because the Figure 4F analysis pairs every design against a seed-matched
control; keeping that inside one batch avoids depending on two batches
sharing seed numbering.

Modifies:
	sim_data.condition
	sim_data.external_state.current_timeline_id
	sim_data.process.metabolism.selected_kcat_estimates (when bounded)

Modifies (after shift):
	as new_gene_design_list.induce_new_gene_design

Expected variant indices (int, non-negative):
	0-23, decoded as above. A media condition may be selected as in
	new_gene_internal_shift, by adding 1000 * condition_index.
"""

from models.ecoli.sim.variants.kcat_estimate_scale import (
	ESTIMATOR_NAME,
	recommended_estimates,
)
from models.ecoli.sim.variants.new_gene_design_list import (
	induce_new_gene_design,
)
from models.ecoli.sim.variants.new_gene_internal_shift import (
	CONTROL_OUTPUT,
	NEW_GENE_INDUCTION_GEN,
	condition,
)

# (expression factor, translation efficiency), same meanings as
# new_gene_internal_shift: expression is multiplied by 10 ** (factor - 1).
# Index 0 is the no-GFP control. Predicted GFP share of proteome, from the
# B1 scan: 0, 5.4, 12.7, 22.6, 36.6, 52.7%. RBS 20 is kept because the
# high-burden end is where enzyme limitation is most likely to bite, so it is
# the strongest test of Figure 4F's null; RBS 0 is left out because it is a
# second design at 0% GFP and adds nothing to that panel's x axis.
GFP_DESIGNS = [
	(0, 0),         # 0: no GFP control
	(8, 1),         # 1: GFP ~5%
	(8, 2.5),       # 2: GFP ~13%
	(8, 5),         # 3: GFP ~23%
	(8, 10),        # 4: GFP ~37%
	(8, 20),        # 5: GFP ~53%
]

# None is the untightened arm; the rest are multipliers on the recommended
# estimator. Subset of kcat_estimate_scale.MULTIPLIERS.
KCAT_SETTINGS = [None, 1.00, 0.60, 0.20]

assert GFP_DESIGNS[0] == (0, 0), (
	'GFP design 0 must be the no-GFP control')
assert all(expression > 0 for expression, _ in GFP_DESIGNS[1:]), (
	'only design 0 may have an expression factor of 0; a second'
	' zero-expression entry would silently duplicate the control')
assert KCAT_SETTINGS[0] is None, (
	'kcat setting 0 must be the untightened arm, so that variant 0 is the'
	' plain no-GFP control')

N_VARIANTS = len(GFP_DESIGNS) * len(KCAT_SETTINGS)


def decode(index):
	"""
	Map a variant index to (gfp_index, kcat_index).

	Raises before anything is modified, so a bad index fails at variant
	creation rather than part-way through a generation.
	"""
	if index < 0 or index >= N_VARIANTS:
		raise ValueError(
			'variant index %s is outside this variant, which defines %d'
			' indices (%d GFP designs x %d kcat settings)'
			% (index, N_VARIANTS, len(GFP_DESIGNS), len(KCAT_SETTINGS)))
	return divmod(index, len(KCAT_SETTINGS))


def get_new_gene_internal_shift_with_kcat_total_indices(sim_data):
	"""Number of variant indices this variant defines."""
	return N_VARIANTS


def new_gene_internal_shift_with_kcat_print_variant(index):
	"""One-line description of a variant index, for logs and metadata."""
	gfp_index, kcat_index = decode(index)
	expression, trl_eff = GFP_DESIGNS[gfp_index]
	multiplier = KCAT_SETTINGS[kcat_index]
	gfp = ('no GFP' if gfp_index == 0
		else 'expression factor %s, translation efficiency %s'
		% (expression, trl_eff))
	kcat = ('no kcat bound' if multiplier is None
		else '%s at %d%%' % (ESTIMATOR_NAME, round(multiplier * 100)))
	return '%s, %s' % (gfp, kcat)


def _apply_kcat(sim_data, multiplier):
	"""Set the kcat upper bounds, or leave sim_data untouched if unbounded."""
	if multiplier is None:
		return 0
	metabolism = sim_data.process.metabolism
	base_estimates = recommended_estimates(metabolism)
	metabolism.kcat_estimate_quantile = ESTIMATOR_NAME
	metabolism.kcat_estimate_multiplier = multiplier
	metabolism.selected_kcat_estimates = {
		key: value * multiplier for key, value in base_estimates.items()
	}
	return len(metabolism.selected_kcat_estimates)


def new_gene_internal_shift_with_kcat(sim_data, index):
	"""
	Apply one (GFP design, kcat setting) pair.

	The GFP design is held knocked out through the wildtype generations and
	induced at NEW_GENE_INDUCTION_GEN, as in new_gene_design_list. The kcat
	bound, when there is one, applies from the first generation, so the
	cells are at steady state under it before induction.
	"""
	condition_index = index // 1000
	condition(sim_data, condition_index)
	gfp_index, kcat_index = decode(index - condition_index * 1000)
	multiplier = KCAT_SETTINGS[kcat_index]

	n_bounds = _apply_kcat(sim_data, multiplier)

	setattr(sim_data, 'internal_shift_dict', {})
	if gfp_index != 0 and NEW_GENE_INDUCTION_GEN != -1:
		sim_data.internal_shift_dict[NEW_GENE_INDUCTION_GEN] = [
			(induce_new_gene_design, gfp_index)]

	if gfp_index == 0 and multiplier is None:
		return CONTROL_OUTPUT, sim_data

	expression, trl_eff = GFP_DESIGNS[gfp_index]
	kcat_tag = ('nokcat' if multiplier is None
		else 'kcat%d' % round(multiplier * 100))
	gfp_tag = 'control' if gfp_index == 0 else 'gfp%d' % gfp_index
	kcat_desc = ('no kcat bound' if multiplier is None
		else '%s scaled by %.2f, %d bounded pairs'
		% (ESTIMATOR_NAME, multiplier, n_bounds))
	gfp_desc = ('no GFP' if gfp_index == 0
		else 'expression factor %s, translation efficiency %s, induced at'
		' generation %s' % (expression, trl_eff, NEW_GENE_INDUCTION_GEN))
	return dict(
		shortName='%s_%s' % (gfp_tag, kcat_tag),
		desc='%s; %s.' % (gfp_desc, kcat_desc),
	), sim_data
