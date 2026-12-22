"""
Wildtype with k_eff upper bounds at a ladder of tightness (batch M1).

The bound for each (reaction, catalyst) pair is the recommended estimator,
max(v2_gap, v2_smoothed_max), scaled by a multiplier. Taking the larger of
the two is deliberate: smoothed_max alone drives about a quarter of pairs
below 1% of their observed maximum, some to zero, which pins those reactions
shut; v2_gap only trims where there is a genuine order-of-magnitude spike and
otherwise returns the maximum unchanged. The larger of the two keeps the
trimming that reflects a real spike and lets gap veto the pathological cases.

Bounds are applied only to reactions whose catalysts are all essential; see
MULTIPLIERS and in_scope_pairs below for why both the ladder and the scope
changed after the December 2026 run.

Expected variant indices:
	0:     wildtype control, no k_eff bounds
	1-20:  MULTIPLIERS[index - 1] x max(gap, smoothed_max),
	       i.e. 1.00, 0.95, 0.90 ... 0.10, 0.05

An even ladder in percent because Figure 4E plots against 100 x (1 - multiplier).

What the ladder is for. Figure 4E must show that forcing enzymes to look
scarcer does slow growth -- the positive control for the whole k_eff arm,
without which "bounding metabolism does not change growth" cannot be told
apart from "the bounds never did anything". Growth is expected to be flat over
the first several rungs and then to fall; the ladder exists to locate that
transition and to show the decline is graded rather than a cliff.

Three seeds per variant is deliberate and shapes the analysis: no single rung
can resolve a few percent, so the ladder is read as a trend across rungs with a
change point, not as twenty pairwise comparisons against variant 0. Report
growth rate per cell as well as doubling time -- doubling time is only defined
for a cell that divided, which discards exactly the cells near the transition.
"""

import csv
import os

# Tightness levels, as a fraction of the recommended estimate. Twenty rungs at
# 0.05, the geometry of the 2026-04-16 sweep, which is the only configuration so
# far that produced a traceable ramp rather than a cliff. Uniform rather than
# concentrated near the expected transition: the December M1 ladder used 0.20
# steps and stepped straight over the interesting region, and the prediction of
# where the transition sits (around 0.75 on this scope) is a rescaling argument,
# not a measurement.
MULTIPLIERS = [round(1.00 - 0.05 * i, 2) for i in range(20)]

# Scope. Bounds are applied only to reactions whose catalysts are ALL in
# ESSENTIAL_CATALYST_IDS -- catalysts that are, or contain, a protein from
# validation/ecoli/flat/essential_genes.tsv.
#
# Two filters, and both matter:
#   * essential only. The December M1 run bounded every reaction with an
#     estimate (1,733 bounds, 1,342 reactions) and lost seven of eight lineages
#     at the first rung past the transition, with 89% of binding bounds on
#     catalysts the widening had added. The April run bounded 294 reactions and
#     held 100% completion nine rungs further down.
#   * whole reactions only. A reaction that can also be run by a non-essential
#     enzyme would be bounded by the capacity of its essential catalyst alone,
#     which understates its real ceiling and makes the constraint artificially
#     tight. The 2026-04 sweep applied the same rule.
#
# Expect roughly 330 reactions / 346 bounds, against April's 294 reactions.
_CATALYST_IDS_PATH = os.path.join(
	os.path.dirname(os.path.abspath(__file__)),
	'..', '..', '..', '..', 'reconstruction', 'ecoli', 'scripts',
	'essential_catalyst_ids', 'essential_catalyst_ids.csv')


def essential_catalyst_ids(path=_CATALYST_IDS_PATH):
	"""Bare catalyst IDs (no compartment tag) from the generated CSV."""
	with open(path) as fh:
		rows = csv.reader(line for line in fh if not line.startswith('#'))
		next(rows)  # header
		return {row[0].strip() for row in rows if row and row[0].strip()}


def in_scope_pairs(metabolism):
	"""
	The (reaction, catalyst) pairs this variant is allowed to bound.

	A reaction qualifies only when every catalyst the model lists for it is
	essential, so partially covered reactions are left unbounded rather than
	bounded too tightly.
	"""
	essential = essential_catalyst_ids()
	is_ess = lambda cid: cid.split('[')[0] in essential
	pairs = set()
	for reaction_id, catalysts in metabolism.reaction_catalysts.items():
		if not catalysts or not all(is_ess(c) for c in catalysts):
			continue
		for catalyst_id in catalysts:
			pairs.add((reaction_id, catalyst_id))
	if not pairs:
		raise ValueError(
			'no reaction passed the essential-catalyst filter; check that'
			' %s exists and that its IDs match'
			' sim_data.process.metabolism.reaction_catalysts'
			% os.path.basename(_CATALYST_IDS_PATH))
	return pairs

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
	keys &= in_scope_pairs(metabolism)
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
