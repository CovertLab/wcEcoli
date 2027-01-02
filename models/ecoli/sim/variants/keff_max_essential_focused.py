"""
M1e's ladder with the budget moved from rungs into seeds (batch M1f).

Identical to keff_max_essential in estimator (raw max), scope (reactions whose
catalysts are all essential) and ceilings -- only the rung set differs, so
every rung here is directly comparable to the same rung of M1e.

Why the rungs were thinned. M1e ran 21 rungs at 3 seeds. With ~27% of lineages
lost to the RnaMaturation/ProteinDegradation allocation bug (which has no
gradient in the multiplier -- see the brief 13 close-out), a 3-seed rung has
only a 39% chance of retaining three lineages. M1e's summary shows the
consequence: blank confidence intervals throughout, several rungs resting on a
single lineage, and 0.45x -- the breakpoint itself -- wiped out entirely. The
uniform 21-rung ladder existed because the transition location was unknown and
had been mispredicted twice; three configurations now agree it sits at 0.45x,
so uniform coverage no longer earns its cost.

The ladder keeps three points across the flat region (1.00, 0.80, 0.60) so the
figure can demonstrate flatness from its own data, and full 0.05 resolution
from 0.50 down to 0.25. 0.25 is kept deliberately: it is where this model
matches the April 2026 sweep at 1.80x against April's 1.82x, the strongest
validation point in the panel.

At 12 seeds each rung is expected to retain ~8.8 lineages and ~70 window
cells, which also makes two analyses possible that 3 seeds could not support:
a per-rung lineage death rate with a real interval, and a survivorship check
on this batch rather than inherited from M1b.

	A separate variant rather than a subset of keff_max_essential's indices
	because fw_queue.py builds VARIANTS_TO_RUN as a contiguous
	range(FIRST_VARIANT_INDEX, LAST_VARIANT_INDEX + 1), so a non-contiguous
	rung set cannot be requested. keff_max_essential is left untouched so M1e
	stays reproducible.

Modifies:
	sim_data.process.metabolism.selected_keff_estimates (when bounded)
	sim_data.process.metabolism.keff_estimate_quantile
	sim_data.process.metabolism.keff_estimate_multiplier

Expected variant indices (int, non-negative):
	0:     wildtype control, no k_eff bounds
	1-10:  MULTIPLIERS[index - 1] x the raw max ceiling
"""

from models.ecoli.sim.variants.keff_max_essential import (
	ESTIMATOR_NAME, max_estimates)

# One NON-BINDING rung first, then the transition at 0.05 resolution.
#
# 1000x exists to separate "bounds applied" from "bounds biting", which no
# previous arm could do. Every bounded rung of M1b, M1c and M1e lost
# 20-30% of its lineages with no gradient in the multiplier, while the
# unbounded control lost none -- and batch B2, 245 lineages over the same 24
# generations with no k_eff bounds at all, lost 3.3%. Same exposure, six to
# nine times the failure rate, so the constraints are implicated even though
# tightness is not. A flat rate across tightness is the signature of a
# switch, not a dose: adding constraint rows changes which vertex the LP
# solver lands on among degenerate optima, which changes the metabolite
# trajectory and the exposure to the allocation fault.
#
# At 1000x the observed max no flux can reach the ceiling, so this rung
# carries the constraint machinery with no possibility of constraining. A large
# finite multiplier is deliberate rather than np.inf, which a solver may
# special-case as "no bound" and so drop the row -- the row is the thing under
# test.
#
#   failures persist at 1000x  -> applying bounds at all is the trigger
#   failures vanish at 1000x   -> tightness matters after all and 1.00x is
#                                 already past a threshold; locating it would
#                                 need a follow-up rung between the two
MULTIPLIERS = [
	1000.0,
	1.00, 0.80, 0.60, 0.50, 0.45, 0.40, 0.35, 0.30, 0.25]


def get_keff_max_essential_focused_total_indices(sim_data):
	"""Number of variant indices this variant defines."""
	return 1 + len(MULTIPLIERS)


def keff_max_essential_focused_print_variant(index):
	"""One-line description of a variant index, for logs and metadata."""
	if index == 0:
		return 'wildtype control, no k_eff bounds'
	multiplier = MULTIPLIERS[index - 1]
	if multiplier > 1:
		return ('raw max ceilings x%g (non-binding control)' % multiplier)
	return 'raw max ceilings at %d%%' % round(multiplier * 100)


def keff_max_essential_focused(sim_data, index):
	if index == 0:
		return dict(
			shortName='wildtype_control',
			desc='No k_eff bounds applied; matches wildtype behavior.',
		), sim_data

	if index > len(MULTIPLIERS):
		raise ValueError(
			'keff_max_essential_focused index %d is out of range; expected 0'
			' (control) through %d' % (index, len(MULTIPLIERS)))

	multiplier = MULTIPLIERS[index - 1]
	multiplier_pct = int(round(multiplier * 100))

	metabolism = sim_data.process.metabolism
	base_estimates = max_estimates(metabolism)


	metabolism.keff_estimate_quantile = ESTIMATOR_NAME
	metabolism.keff_estimate_multiplier = multiplier
	metabolism.selected_keff_estimates = {
		key: value * multiplier for key, value in base_estimates.items()
	}

	return dict(
		# '%g' rather than a percentage: the non-binding rungs would otherwise
		# read x100000pct.
		shortName='max_ess_x%g' % multiplier,
		desc=(
			'Raw max k_eff ceilings (%d pairs, whole-essential scope) scaled'
			' by %.2f (%d%%); %d bounded pairs.'
			% (len(base_estimates), multiplier, multiplier_pct,
				len(metabolism.selected_keff_estimates))
		),
	), sim_data
