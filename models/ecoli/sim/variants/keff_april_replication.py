"""
Wildtype with the k_eff ceilings the 2026-04-16 sweep used (probe, not a batch).

This variant exists to answer one question: can the current model reproduce the
April 2026 result at all? That sweep produced a graded doubling-time ramp over
about seven rungs, holding 100% completion down to a multiplier of 0.25. The
December runs produce a threshold with two or three usable rungs and lose
lineages immediately below it. Two things changed in between -- the k_eff
configuration (estimator and scope) and the model itself -- and nothing so far
distinguishes them.

So this reproduces April's configuration exactly and changes only the model:

	estimator   plain max, NOT max(v2_gap, v2_smoothed_max)
	ceilings    the recovered 505-cell table, read as 'max_april2026'
	scope       whatever that table contains above MIN_KEFF_ESTIMATE,
	            which is 306 pairs over 294 reactions -- the number on the
	            April slide. No further filtering is applied, because the
	            April selection is already baked into which pairs the table
	            holds.
	ladder      1.00 to 0.05 in 0.05 steps, April's geometry

Why the recovered file rather than current estimates for the same reactions:
the current max is LOWER than April's for 54% of these pairs, median ratio
0.86, geometric mean 0.66, with 15 pairs having no usable estimate at all. A
maximum cannot fall when four times as many cells are sampled, so the fluxes
themselves differ between the builds. That difference is the quantity under
test, so using current estimates would confound the experiment. Holding the
ceilings fixed makes any difference in outcome attributable to the model.

Reading the result:
	reproduces April (completion holds to ~0.25, a graded ramp)
		-> the model is fine and the December configuration explains the
		   difference; choose a scope and estimator closer to April's.
	dies early, as December did
		-> the model changed. Candidates, both after 2026-04-16 and both in
		   this branch: EcoCyc 30.0 (870722a8d) and DIRECTIONAL_MRNA_DECAY.
		   No k_eff configuration would then reproduce the April panel, and
		   the paper has to say the earlier sweep used a different build.

Run this UNMODIFIED. The RnaMaturation allocation change is deliberately not in
the build: with it applied, a probe that reproduces April cannot be attributed
to the configuration rather than to the fix. If this dies early, apply it and
repeat -- that is the clean second step.

Modifies:
	sim_data.condition
	sim_data.external_state.current_timeline_id
	sim_data.process.metabolism.selected_keff_estimates (when bounded)
	sim_data.process.metabolism.keff_estimate_quantile
	sim_data.process.metabolism.keff_estimate_multiplier

Expected variant indices (int, non-negative):
	0:     wildtype control, no k_eff bounds
	1-20:  MULTIPLIERS[index - 1] x the April ceiling
"""

# April's ladder geometry: 1.00 down to 0.05 in 0.05 steps. Uniform, because
# the transition moved by a wide margin the last two times it was predicted.
MULTIPLIERS = [round(1.00 - 0.05 * i, 2) for i in range(20)]

# The preserved 505-cell table, registered in knowledge_base_raw and loaded by
# Metabolism._load_keff_estimates. Not the current 'max'.
ESTIMATOR_NAME = 'max_april2026'


def april_estimates(metabolism):
	"""The April ceilings, as loaded (already filtered by MIN_KEFF_ESTIMATE)."""
	table = metabolism.keff_estimates.get(ESTIMATOR_NAME)
	if not table:
		raise ValueError(
			'k_eff estimate table %r is empty or missing; expected'
			' reconstruction/ecoli/flat/keff_estimates/'
			'keff_estimates_max_april2026.tsv to be present and registered'
			% ESTIMATOR_NAME)
	return dict(table)


def get_keff_april_replication_total_indices(sim_data):
	"""Number of variant indices this variant defines."""
	return 1 + len(MULTIPLIERS)


def keff_april_replication_print_variant(index):
	"""One-line description of a variant index, for logs and metadata."""
	if index == 0:
		return 'wildtype control, no k_eff bounds'
	return 'April ceilings at %d%%' % round(MULTIPLIERS[index - 1] * 100)


def keff_april_replication(sim_data, index):
	if index == 0:
		return dict(
			shortName='wildtype_control',
			desc='No k_eff bounds applied; matches wildtype behavior.',
		), sim_data

	if index > len(MULTIPLIERS):
		raise ValueError(
			'keff_april_replication index %d is out of range; expected 0'
			' (control) through %d' % (index, len(MULTIPLIERS)))

	multiplier = MULTIPLIERS[index - 1]
	multiplier_pct = int(round(multiplier * 100))

	metabolism = sim_data.process.metabolism
	base_estimates = april_estimates(metabolism)

	metabolism.keff_estimate_quantile = ESTIMATOR_NAME
	metabolism.keff_estimate_multiplier = multiplier
	metabolism.selected_keff_estimates = {
		key: value * multiplier for key, value in base_estimates.items()
	}

	return dict(
		shortName='april_x%dpct' % multiplier_pct,
		desc=(
			'April 2026 k_eff ceilings (505-cell plain max, %d pairs) scaled'
			' by %.2f (%d%%); %d bounded pairs.'
			% (len(base_estimates), multiplier, multiplier_pct,
				len(metabolism.selected_keff_estimates))
		),
	), sim_data
