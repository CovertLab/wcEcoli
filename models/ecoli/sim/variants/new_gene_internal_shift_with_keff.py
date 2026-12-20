"""
GFP designs crossed with k_eff upper bounds (batch M2).

Figure 4 asks whether enzyme supply is what slows GFP cells. Answering that
needs both arms of two axes: a ladder of GFP levels, and a ladder of k_eff
tightness including an untightened arm. The earlier version of this variant
crossed the whole GFP grid with a single k_eff setting, which cannot show that
tightening changes the answer, so the trade is reversed here -- fewer GFP
designs, a tightening ladder.

The grid is 6 GFP designs x 4 k_eff settings = 24 variants, laid out as

	index = gfp_index * len(KEFF_SETTINGS) + keff_index

so each GFP design's four k_eff settings sit next to each other.

GFP designs hold the promoter at expression factor 8 (10x the weakest) and
move only the ribosome binding site, because Figure 4 is about translational
demand and moving transcription at the same time would confound it. The
designs are listed explicitly rather than taken from the factorial grid, as
in new_gene_design_list, so this batch does not depend on the state of
NEW_GENE_TRANSLATION_EFFICIENCY_VALUES. They are also APPLIED from this
module's own list, by _induce_design -- an index handed to
new_gene_design_list.induce_new_gene_design would be read against
NEW_GENE_DESIGNS, a different ladder, and the batch would run designs its
own metadata did not describe.

k_eff settings are the untightened control plus max(v2_gap, v2_smoothed_max)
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
	sim_data.process.metabolism.selected_keff_estimates (when bounded)

Modifies (after shift), via _induce_design:
	sim_data.adjust_new_gene_final_expression
	sim_data.process.translation.translation_efficiencies_by_monomer

Expected variant indices (int, non-negative):
	0-23, decoded as above. A media condition may be selected as in
	new_gene_internal_shift, by adding 1000 * condition_index.
"""

from models.ecoli.sim.variants.keff_estimate_scale import (
	ESTIMATOR_NAME,
	recommended_estimates,
)
from models.ecoli.sim.variants.new_gene_internal_shift import (
	CONTROL_OUTPUT,
	NEW_GENE_INDUCTION_GEN,
	condition,
	determine_new_gene_ids_and_indices,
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
# estimator. Subset of keff_estimate_scale.MULTIPLIERS.
KEFF_SETTINGS = [None, 1.00, 0.60, 0.20]

assert GFP_DESIGNS[0] == (0, 0), (
	'GFP design 0 must be the no-GFP control')
assert all(expression > 0 for expression, _ in GFP_DESIGNS[1:]), (
	'only design 0 may have an expression factor of 0; a second'
	' zero-expression entry would silently duplicate the control')
assert KEFF_SETTINGS[0] is None, (
	'k_eff setting 0 must be the untightened arm, so that variant 0 is the'
	' plain no-GFP control')

N_VARIANTS = len(GFP_DESIGNS) * len(KEFF_SETTINGS)


def decode(index):
	"""
	Map a variant index to (gfp_index, keff_index).

	Raises before anything is modified, so a bad index fails at variant
	creation rather than part-way through a generation.
	"""
	if index < 0 or index >= N_VARIANTS:
		raise ValueError(
			'variant index %s is outside this variant, which defines %d'
			' indices (%d GFP designs x %d k_eff settings)'
			% (index, N_VARIANTS, len(GFP_DESIGNS), len(KEFF_SETTINGS)))
	return divmod(index, len(KEFF_SETTINGS))


def get_new_gene_internal_shift_with_keff_total_indices(sim_data):
	"""Number of variant indices this variant defines."""
	return N_VARIANTS


def new_gene_internal_shift_with_keff_print_variant(index):
	"""One-line description of a variant index, for logs and metadata."""
	gfp_index, keff_index = decode(index)
	expression, trl_eff = GFP_DESIGNS[gfp_index]
	multiplier = KEFF_SETTINGS[keff_index]
	gfp = ('no GFP' if gfp_index == 0
		else 'expression factor %s, translation efficiency %s'
		% (expression, trl_eff))
	keff = ('no k_eff bound' if multiplier is None
		else '%s at %d%%' % (ESTIMATOR_NAME, round(multiplier * 100)))
	return '%s, %s' % (gfp, keff)


def _induce_design(sim_data, gfp_index):
	"""
	Apply GFP_DESIGNS[gfp_index] at the induction generation.

	Deliberately NOT new_gene_design_list.induce_new_gene_design: that takes
	an index into NEW_GENE_DESIGNS, which is a different ladder. Delegating to
	it would run that list's design while this module's description string and
	gfp_paper_data.design_of both reported GFP_DESIGNS -- the batch would be
	silently mislabelled rather than merely different.
	"""
	expression, trl_eff = GFP_DESIGNS[gfp_index]
	expression_factor = 0 if gfp_index == 0 else 10 ** (expression - 1)

	(_mRNA_ids, new_gene_indices, _monomer_ids,
		new_gene_monomer_indices) = determine_new_gene_ids_and_indices(sim_data)

	for gene_index, monomer_index in zip(
			new_gene_indices, new_gene_monomer_indices):
		sim_data.adjust_new_gene_final_expression(
			[gene_index], [expression_factor])
		sim_data.process.translation.translation_efficiencies_by_monomer[
			monomer_index] = trl_eff


def _apply_keff(sim_data, multiplier):
	"""Set the k_eff upper bounds, or leave sim_data untouched if unbounded."""
	if multiplier is None:
		return 0
	metabolism = sim_data.process.metabolism
	base_estimates = recommended_estimates(metabolism)
	metabolism.keff_estimate_quantile = ESTIMATOR_NAME
	metabolism.keff_estimate_multiplier = multiplier
	metabolism.selected_keff_estimates = {
		key: value * multiplier for key, value in base_estimates.items()
	}
	return len(metabolism.selected_keff_estimates)


def new_gene_internal_shift_with_keff(sim_data, index):
	"""
	Apply one (GFP design, k_eff setting) pair.

	The GFP design is held knocked out through the wildtype generations and
	induced at NEW_GENE_INDUCTION_GEN by _induce_design. The k_eff
	bound, when there is one, applies from the first generation, so the
	cells are at steady state under it before induction.
	"""
	condition_index = index // 1000
	condition(sim_data, condition_index)
	gfp_index, keff_index = decode(index - condition_index * 1000)
	multiplier = KEFF_SETTINGS[keff_index]

	n_bounds = _apply_keff(sim_data, multiplier)

	setattr(sim_data, 'internal_shift_dict', {})
	if gfp_index != 0 and NEW_GENE_INDUCTION_GEN != -1:
		sim_data.internal_shift_dict[NEW_GENE_INDUCTION_GEN] = [
			(_induce_design, gfp_index)]

	if gfp_index == 0 and multiplier is None:
		return CONTROL_OUTPUT, sim_data

	expression, trl_eff = GFP_DESIGNS[gfp_index]
	keff_tag = ('nokeff' if multiplier is None
		else 'keff%d' % round(multiplier * 100))
	gfp_tag = 'control' if gfp_index == 0 else 'gfp%d' % gfp_index
	keff_desc = ('no k_eff bound' if multiplier is None
		else '%s scaled by %.2f, %d bounded pairs'
		% (ESTIMATOR_NAME, multiplier, n_bounds))
	gfp_desc = ('no GFP' if gfp_index == 0
		else 'expression factor %s, translation efficiency %s, induced at'
		' generation %s' % (expression, trl_eff, NEW_GENE_INDUCTION_GEN))
	return dict(
		shortName='%s_%s' % (gfp_tag, keff_tag),
		desc='%s; %s.' % (gfp_desc, keff_desc),
	), sim_data
