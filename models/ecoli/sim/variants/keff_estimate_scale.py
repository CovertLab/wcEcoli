"""
Wildtype with k_eff upper bounds at a ladder of tightness (batch M1).

The bound for each (reaction, catalyst) pair is the recommended estimator,
max(v2_gap, v2_smoothed_max), scaled by a multiplier. Taking the larger of
the two is deliberate: smoothed_max alone drives about a quarter of pairs
below 1% of their observed maximum, some to zero, which pins those reactions
shut; v2_gap only trims where there is a genuine order-of-magnitude spike and
otherwise returns the maximum unchanged. The larger of the two keeps the
trimming that reflects a real spike and lets gap veto the pathological cases.

Expected variant indices:
	0: wildtype control, no k_eff bounds
	1: 100% of max(gap, smoothed_max)
	2:  80%
	3:  60%
	4:  40%
	5:  20%

An even ladder in percent because Figure 4E plots against
100 x (1 - multiplier). Variants 0 and 1 are the gate for the whole k_eff arm:
a trimmed estimate sits below a flux the wildtype actually reached, so it can
bind even at 100%. If variant 1's doubling time differs from variant 0's, the
trims are too deep and the estimator should fall back to v2_gap alone.
"""

# Tightness levels, as a fraction of the recommended estimate.
MULTIPLIERS = [1.00, 0.80, 0.60, 0.40, 0.20]

# The two tables combined into the recommended estimator, and the name
# recorded on sim_data so gfp_paper_data.keff_conditions can report it.
ESTIMATOR_SOURCES = ('v2_gap', 'v2_smoothed_max')
ESTIMATOR_NAME = 'v2_recommended'


def recommended_estimates(metabolism):
	"""
	max(v2_gap, v2_smoothed_max) per (reaction, catalyst) pair.

	A pair present in only one table keeps that table's value, since the
	larger of the available estimates is the looser bound.
	"""
	tables = []
	for name in ESTIMATOR_SOURCES:
		table = metabolism.keff_estimates.get(name)
		if not table:
			raise ValueError(
				'k_eff estimate table %r is empty or missing; the flat files in'
				' reconstruction/ecoli/flat/keff_estimates must be generated'
				' before this variant can run' % name)
		tables.append(table)
	keys = set()
	for table in tables:
		keys.update(table)
	return {key: max(table.get(key, 0.0) for table in tables) for key in keys}


def keff_estimate_scale(sim_data, index):
	if index == 0:
		return dict(
			shortName='wildtype_control',
			desc='No k_eff bounds applied; matches wildtype behavior.',
		), sim_data

	if index > len(MULTIPLIERS):
		raise ValueError(
			'keff_estimate_scale index %d is out of range; expected 0 (control)'
			' through %d' % (index, len(MULTIPLIERS)))

	multiplier = MULTIPLIERS[index - 1]
	multiplier_pct = int(round(multiplier * 100))

	metabolism = sim_data.process.metabolism
	base_estimates = recommended_estimates(metabolism)

	metabolism.keff_estimate_quantile = ESTIMATOR_NAME
	metabolism.keff_estimate_multiplier = multiplier
	metabolism.selected_keff_estimates = {
		key: value * multiplier for key, value in base_estimates.items()
	}

	return dict(
		shortName=f'{ESTIMATOR_NAME}_x{multiplier_pct}pct',
		desc=(
			f'k_eff upper bounds from {ESTIMATOR_NAME}'
			f' = max({", ".join(ESTIMATOR_SOURCES)}),'
			f' scaled by {multiplier:.2f} ({multiplier_pct}%);'
			f' {len(metabolism.selected_keff_estimates)} bounded pairs.'
		),
	), sim_data
