"""
v2-with-estimators: v2 distribution analysis plus two candidate k_eff
estimators overlaid on each k_eff panel.

Same per-cell read + accumulation pipeline as keff_estimates_v2.py, with the
following additions:

  1. Top-K gap estimator.  Keeps a larger top-K of k_eff samples per pair
     (cap 5000; effective K = max(100, min(5000, 0.002 * n_samples)) so
     resolution scales with cohort size).  Sorts descending, finds the
     largest log-gap between adjacent samples; if it exceeds the threshold
     (~2x ratio), returns the value just below the gap, else returns max.
     Trims spike-shaped distributions; falls back to max on well-behaved
     ones, so it is never more punishing than the existing max estimator.

  2. Smoothed-max estimator (short window).  Per cell, masks k_eff <= 0
     to NaN, runs a scipy median_filter with W=5 timesteps, then takes the
     nanmax.  Aggregates across cells with nanmax.  W=5 kills 1-2-sample
     numerical glitches but preserves any spike sustained for >= 3
     consecutive samples -- much less aggressive than the old W=100.

  3. Recommended estimator: max(gap, smoothed_max).  Each of the two
     above is conservative in a different dimension (gap can't see modes
     larger than K; smoothed can't see scattered modes), so taking the max
     gives the benefit of the doubt -- if either estimator believes a
     value is real, the recommended estimate keeps it.

PDF pages are sorted by max / recommended descending so the reactions
where the estimator most aggressively trims max appear first.  All three
estimator values are written to the k_eff subplot's suptitle and drawn as
distinct dashed vertical lines (purple = gap, green = smoothed_max,
black solid = recommended).

Outputs in plotOutDir (two parallel "views" of the data):
  default view -- each quantity filtered to its own positive-finite samples
    (enzyme distributions include every timestep where the enzyme exists).
  active view -- every quantity restricted to timesteps where the k_eff
    estimate is finite and > 0 (no zeros, infs, or NaNs).

  Per-view CSVs (always produced):
	* keff_estimates_v2_with_estimators_summary.csv  -- four rows per pair,
	      one per quantity, plus three estimator columns on the k_eff row
	      (keff_gap_estimate, keff_smoothed_max_estimate, keff_recommended)
	      and six spike columns (spike_events, spike_single_step,
	      spike_steps, spike_max_run_steps, spike_max_run_seconds,
	      spike_time_frac).  Rows sorted by k_eff max/recommended descending.
	* keff_estimates_v2_with_estimators_summary_active.csv

  Per-view PDFs (controlled by PLOT_STYLES_ENABLED; rug is on by default).
  Each is unchanged from before -- one page per pair, a 2x2 grid of
  distributions -- with a small spike caption added to the k_eff panel:
	* keff_estimates_v2_with_estimators_dist_logy{,_active}.pdf
	* keff_estimates_v2_with_estimators_dist_ecdf{,_active}.pdf
	* keff_estimates_v2_with_estimators_dist_logy_rug{,_active}.pdf

  Cohort-level PDF (produced once; spike stats are not view-specific):
	* keff_estimates_v2_with_estimators_spike_summary.pdf -- a 2x2 overview
	      aggregating spike statistics across all reactions (see SPIKE_FACTOR).

Toggle MAKE_DISTRIBUTION_PDFS = False to produce only the CSVs.

Memory: log-spaced histograms (20 bins/decade) per pair plus running
min/max/sum/n and two top-K accumulators (small one for the rug, larger
one for the gap detector).  Resident footprint scales with n_pairs, not
with the number of cells.
"""

import contextlib
import csv
import datetime
import os
import pickle

import numpy as np
from scipy.ndimage import median_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from models.ecoli.analysis import cohortAnalysisPlot
from models.ecoli.analysis.AnalysisPaths import AnalysisPaths
from models.ecoli.processes.metabolism import (
	COUNTS_UNITS, VOLUME_UNITS, TIME_UNITS, MASS_UNITS)
from wholecell.io.tablereader import TableReader
from wholecell.utils import units


# ============================================================================
# Configuration
# ============================================================================

IGNORE_FIRST_N_GENS = 4

# Toggle off to skip plotting and produce only the CSV (much faster).
MAKE_DISTRIBUTION_PDFS = True

# When True (and _select_keff returns a value), emit a second set of three
# PDFs with the chosen k_eff overlaid as a dashed vertical line.  Stays off
# until the v2 estimator below is implemented.
MAKE_KEFF_OVERLAY_PDFS = False

# When True, pickle the per-pair top-K k_eff samples + n/max/p99 alongside
# the CSV so threshold-sweep tooling (see keff_v2_gap_threshold_compare.py)
# can recompute gap_estimate at arbitrary thresholds without re-running
# this full analysis.
SAVE_TOP_K_GAP_DUMP = False

# Number of largest sample values to retain per (pair, quantity) for the rug
# plot in the "_dist_logy_rug" PDF.
TOP_K_RUG = 20

# ---------------------------------------------------------------------------
# Estimator parameters
# ---------------------------------------------------------------------------
# Top-K gap detector: keep up to TOP_K_GAP_CAP largest k_eff samples per pair.
# At estimation time the effective K used is
#   k_depth = max(TOP_K_GAP_FLOOR, min(TOP_K_GAP_CAP, int(TOP_K_GAP_FRACTION * n)))
# which gives 100-sample minimum resolution for rare reactions and scales
# proportionally for cohorts with millions of samples.
TOP_K_GAP_CAP = 5000
TOP_K_GAP_FLOOR = 100
TOP_K_GAP_FRACTION = 0.002

# Log10 ratio threshold for "this is a gap, not a continuation of the tail".
# 0.3 corresponds to a ~2x jump between adjacent sorted samples; anything
# below this is treated as part of the same tail.  Lowered from 0.5 (~3x) so
# the detector catches real spikes that hide behind a sub-3x gap (e.g.
# ISOCITHASE, GLUTRACE), at the cost of trimming a few more borderline pairs.
GAP_THRESHOLD_LOG10 = 0.3

# Minimum positive-finite k_eff samples required to trust the gap detector.
# Below this we fall back to max (sparse data => no reliable gap inference).
GAP_MIN_SAMPLES = 100

# Median-filter window (timesteps) for the smoothed-max estimator.  W=5
# kills any 1-2-sample numerical spike but preserves anything sustained
# for >=3 consecutive samples.  The old keff_estimations.py used W=100,
# which erased real metabolic transients of 10-50 s -- avoid going long.
SMOOTH_WINDOW = 5

# ---------------------------------------------------------------------------
# Spike characterization
# ---------------------------------------------------------------------------
# A "spike" is a maximal run of consecutive timesteps where a pair's k_eff
# exceeds SPIKE_FACTOR x that cell's median k_eff (its typical operating value).
# Counting these per pair answers the question the estimators can't: are the
# high tail values one sustained demand event or scattered single-timestep
# glitches?  A pair whose spikes are almost all single-step is being driven by
# numerical noise; one with long runs has a real transient.  Reported per pair:
# event count, single-timestep-event count, longest run (timesteps + seconds),
# and the fraction of valid time spent in spikes.
SPIKE_FACTOR = 10.0
# Minimum valid k_eff samples a cell must have before its median is a
# trustworthy baseline; cells below this are skipped for spike counting.
SPIKE_MIN_CELL_SAMPLES = 20

# Which plot styles to emit (per view).  The full set of available styles is
# {'logy', 'ecdf', 'logy_rug'}; trim or extend this list to control which
# PDFs are produced.  The rug variant carries the most information for the
# v2 estimator (it shows whether the max is one outlier or a real high mode),
# so it is the only style on by default.  Each style is emitted for every
# view that is enabled, so 'logy_rug' here produces both
# keff_estimates_v2_dist_logy_rug.pdf and ..._dist_logy_rug_active.pdf.
PLOT_STYLES_AVAILABLE = ('logy', 'ecdf', 'logy_rug')
PLOT_STYLES_ENABLED = ('logy_rug',)

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
	os.path.dirname(os.path.abspath(__file__))))))
# Which catalysts get a k_eff estimate. True reproduces the original scope --
# the below-line essential subset. False, the default since 2026-12-18,
# estimates for every catalyst the FBA listener reports.
RESTRICT_TO_BELOW_LINE_ESSENTIAL = False

below_line_directory = os.path.join(
	_REPO_ROOT, "reconstruction", "ecoli", "scripts",
	"new_gene_below_line_proteome_ids")
below_line_essential_monomer_ids_filepath = os.path.join(
	below_line_directory, "below_line_essential_monomer_ids_variant16.csv")
below_line_essential_complex_ids_filepath = os.path.join(
	below_line_directory, "below_line_essential_complex_ids_variant16.csv")


def _logbins(lo_decade, hi_decade, per_decade=20):
	"""Log-spaced bin edges spanning [10**lo_decade, 10**hi_decade]."""
	n_edges = (hi_decade - lo_decade) * per_decade + 1
	return np.logspace(lo_decade, hi_decade, n_edges)


# Per-quantity bin edges and axis labels.  Ranges are chosen wide enough to
# cover plausible values for E. coli at this scale; values outside the range
# are clipped into the edge bins so the spike is still represented.  20 bins
# per decade leaves single-sample maxima distinguishable from the bulk.
QUANTITY_BINS = {
	'keff':          (_logbins(-3, 8),   'k_eff estimate (1/s)'),
	'flux':          (_logbins(-6, 4),   'flux (mmol/g DCW/h)'),
	'enzyme_conc':   (_logbins(-10, -1), 'enzyme concentration (M)'),
	'enzyme_counts': (_logbins(0, 7),    'enzyme counts'),
}
QUANTITY_ORDER = ['keff', 'flux', 'enzyme_conc', 'enzyme_counts']
# 2x2 grid position (row, col) for each quantity in the per-pair figure.
SUBPLOT_POSITIONS = {
	'keff':          (0, 0),
	'flux':          (0, 1),
	'enzyme_conc':   (1, 0),
	'enzyme_counts': (1, 1),
}

PERCENTILES = [
	('p05', 0.05), ('p25', 0.25), ('median', 0.50),
	('p75', 0.75), ('p95', 0.95), ('p99', 0.99),
]

# Two parallel views of the data:
#   * 'default'      -- each quantity is filtered to its own positive-finite
#                       samples (current behavior; conc/counts include all
#                       timesteps where the enzyme exists).
#   * 'active_only'  -- every quantity is restricted to timesteps where flux
#                       is finite and > 0, so the enzyme distributions reflect
#                       only when the reaction is actually active.
VIEW_DEFAULT = 'default'
VIEW_ACTIVE = 'active'
VIEWS = [VIEW_DEFAULT, VIEW_ACTIVE]
VIEW_SUFFIX = {VIEW_DEFAULT: '', VIEW_ACTIVE: '_active'}


# ============================================================================
# Helpers
# ============================================================================

def _read_csv_ids(filepath):
	"""Read the first column of a CSV, skipping the header row."""
	ids = []
	with open(filepath, 'r') as f:
		reader = csv.reader(f)
		next(reader)
		for row in reader:
			ids.append(row[0])
	return ids


def _percentile_from_hist(hist, edges, q):
	"""Recover a percentile from a log-binned histogram by linear-in-log interp.

	Used to derive median/p25/p75/p95/p99 without retaining raw samples.
	Returns NaN if the histogram is empty.
	"""
	total = hist.sum()
	if total == 0:
		return np.nan
	target = q * total
	cum = np.cumsum(hist)
	i = int(np.searchsorted(cum, target, side='left'))
	if i >= len(hist):
		return edges[-1]
	prev_cum = cum[i - 1] if i > 0 else 0
	bin_count = cum[i] - prev_cum
	frac = (target - prev_cum) / bin_count if bin_count > 0 else 0.0
	log_lo = np.log10(edges[i])
	log_hi = np.log10(edges[i + 1])
	return 10.0 ** (log_lo + frac * (log_hi - log_lo))


def _merge_topk(existing, new_vals, k):
	"""Merge two arrays of candidate top-K samples, keep the k largest."""
	if existing.size == 0:
		combined = np.asarray(new_vals, dtype=float)
	elif np.asarray(new_vals).size == 0:
		combined = existing
	else:
		combined = np.concatenate([existing, np.asarray(new_vals, dtype=float)])
	if combined.size <= k:
		combined.sort()
		return combined
	out = np.partition(combined, -k)[-k:]
	out.sort()
	return out


def _gap_estimate(top_k_largest, n_samples, max_val, p99_floor=None,
		threshold_log10=GAP_THRESHOLD_LOG10):
	"""Top-K gap estimator for k_eff.

	`top_k_largest` is a 1-D array of up to TOP_K_GAP_CAP largest positive
	k_eff samples observed across all cells (ascending or unsorted).  Sort
	descending, compute log10 ratios between adjacent samples, and find the
	largest gap.  If the largest gap exceeds `threshold_log10`, return the
	value just below the gap (i.e. trim the spike).  Otherwise return
	`max_val` unchanged so the estimator is never more punishing than max.

	Safeguards (so the detector cannot recommend values below the bulk):
	  * Requires n_samples >= GAP_MIN_SAMPLES; below that, return max_val.
	  * If a candidate trimmed value sits below `p99_floor` (the bulk's
	    high end), return max_val -- a "trim" that drops below p99 is
	    almost certainly a sparse-data artifact, not a real spike-vs-bulk
	    boundary.

	k_depth = max(TOP_K_GAP_FLOOR, min(top_k_largest.size,
	                                   int(TOP_K_GAP_FRACTION * n_samples)))
	scales detector depth with cohort size: small cohorts get the floor,
	million-sample cohorts use thousands of top values.
	"""
	if not np.isfinite(max_val):
		return np.nan
	if n_samples < GAP_MIN_SAMPLES:
		return float(max_val)
	if top_k_largest is None or top_k_largest.size < 5:
		return float(max_val)

	k_depth = max(
		TOP_K_GAP_FLOOR,
		min(int(top_k_largest.size),
			int(TOP_K_GAP_FRACTION * n_samples)),
	)
	k_depth = min(k_depth, int(top_k_largest.size))

	desc = np.sort(top_k_largest)[::-1][:k_depth]
	desc = desc[np.isfinite(desc) & (desc > 0)]
	if desc.size < 2:
		return float(max_val)

	log_desc = np.log10(desc)
	gaps = log_desc[:-1] - log_desc[1:]  # length k_depth - 1
	max_gap_idx = int(np.argmax(gaps))
	if gaps[max_gap_idx] <= threshold_log10:
		return float(max_val)
	trimmed = float(desc[max_gap_idx + 1])
	# Bulk-floor safeguard: never drop below p99.
	if (p99_floor is not None
			and np.isfinite(p99_floor)
			and trimmed < p99_floor):
		return float(max_val)
	return trimmed


# Number of largest samples discarded by the drop_top_K estimator
# ("throw out the top K samples and return the new max").  This is the
# *non-percentage* version: a fixed integer regardless of the cohort sample
# count.  Fall back to max if the pair has fewer than this many
# positive-finite samples so rare reactions are not punished.
DROP_TOP_K = 20


def _drop_top_20_estimate(top_k_largest, n_samples, max_val,
		k_to_drop=DROP_TOP_K):
	"""Fixed-K trimmed-max estimator.

	Sort the positive-finite k_eff samples descending and return the
	(k_to_drop + 1)-th value (i.e. drop the K largest, take the next one).
	Reads from the existing `top_k_gap` accumulator (cap TOP_K_GAP_CAP),
	which always retains far more than k_to_drop samples per pair when the
	pair has any meaningful data.  Falls back to `max_val` if the pair has
	fewer than k_to_drop + 1 samples total so sparse pairs are never
	punished.
	"""
	if not np.isfinite(max_val):
		return np.nan
	if n_samples < k_to_drop + 1:
		return float(max_val)
	if top_k_largest is None or top_k_largest.size < k_to_drop + 1:
		return float(max_val)
	desc = np.sort(top_k_largest)[::-1]
	desc = desc[np.isfinite(desc) & (desc > 0)]
	if desc.size < k_to_drop + 1:
		return float(max_val)
	return float(desc[k_to_drop])


def _select_keff(pair_entry):
	"""Return the recommended k_eff estimate (1/s) for this pair.

	Recommended = max(gap_estimate, smoothed_max_estimate).  Each underlying
	estimator is conservative in a different dimension (gap can't see modes
	larger than K; smoothed can't see scattered modes), so taking the max
	gives the benefit of the doubt: if either estimator believes a value is
	real, keep it.  Returns None if neither estimator produced a finite
	value.
	"""
	kc = pair_entry.get('quantities', {}).get('keff')
	if kc is None:
		return None
	candidates = [
		kc.get('gap_estimate'),
		kc.get('smoothed_max_estimate'),
	]
	finite = [c for c in candidates
		if c is not None and np.isfinite(c) and c > 0]
	if finite:
		return max(finite)
	# Both estimators declined; fall back to max so downstream code never
	# inherits a zero / NaN "estimate".
	max_val = kc.get('max')
	return float(max_val) if (max_val is not None and np.isfinite(max_val)) else None


# ============================================================================
# Per-cell accumulation
# ============================================================================

def _update_accumulators(arr, edges, hist_acc, top_k_acc, stats_acc,
		external_mask=None):
	"""Update histogram + running stats + top-K from one cell's samples.

	`arr` is shape (T, n_pairs).  Only positive, finite samples are counted.
	If `external_mask` (same shape as arr) is provided, it is AND-ed with the
	per-quantity positivity check -- used by the "active-only" view to
	restrict every quantity to timesteps where the reaction flux was nonzero.
	Vectorized across pairs for speed.
	"""
	valid = np.isfinite(arr) & (arr > 0)
	if external_mask is not None:
		valid = valid & external_mask
	# Per-pair scalar stats
	n_per_pair = valid.sum(axis=0)
	any_valid = n_per_pair > 0

	if not np.any(any_valid):
		return

	masked_for_sum = np.where(valid, arr, 0.0)
	sum_per_pair = masked_for_sum.sum(axis=0)
	masked_for_max = np.where(valid, arr, -np.inf)
	max_per_pair = masked_for_max.max(axis=0)
	masked_for_min = np.where(valid, arr, np.inf)
	min_per_pair = masked_for_min.min(axis=0)

	stats_acc['n'] += n_per_pair
	stats_acc['sum'] += sum_per_pair
	stats_acc['n_cells'] += any_valid.astype(np.int64)
	stats_acc['min'] = np.minimum(stats_acc['min'], min_per_pair)
	stats_acc['max'] = np.maximum(stats_acc['max'], max_per_pair)

	# Histogram update via np.add.at over the flattened (sample, pair) grid.
	n_pairs = arr.shape[1]
	n_bins = len(edges) - 1
	clipped = np.clip(arr, edges[0], edges[-1])
	bin_idx = np.searchsorted(edges, clipped, side='right') - 1
	bin_idx = np.clip(bin_idx, 0, n_bins - 1)
	flat_pair = np.broadcast_to(np.arange(n_pairs), arr.shape)
	mask = valid.ravel()
	np.add.at(
		hist_acc,
		(flat_pair.ravel()[mask], bin_idx.ravel()[mask]),
		1,
	)

	# Top-K per pair from this cell.
	if arr.shape[0] >= TOP_K_RUG:
		# argpartition along time axis, then take_along_axis to pull values.
		part = np.argpartition(masked_for_max, -TOP_K_RUG, axis=0)[-TOP_K_RUG:, :]
		cell_top = np.take_along_axis(masked_for_max, part, axis=0)  # (K, n_pairs)
	else:
		cell_top = masked_for_max  # (T, n_pairs)
	for p in np.where(any_valid)[0]:
		col = cell_top[:, p]
		col = col[np.isfinite(col)]
		if col.size:
			top_k_acc[p] = _merge_topk(top_k_acc[p], col, TOP_K_RUG)


# ============================================================================
# Main analysis
# ============================================================================

class Plot(cohortAnalysisPlot.CohortAnalysisPlot):
	def do_plot(self, variantDir, plotOutDir, plotOutFileName, simDataFile,
				validationDataFile, metadata):
		with open(simDataFile, 'rb') as f:
			sim_data = pickle.load(f)

		# --- Below-line essential catalyst set (same as keff_estimations.py) ---
		below_line_essential_monomer_ids = _read_csv_ids(
			below_line_essential_monomer_ids_filepath)
		below_line_essential_complex_ids = _read_csv_ids(
			below_line_essential_complex_ids_filepath)
		below_line_essential_ids = set(
			below_line_essential_monomer_ids + below_line_essential_complex_ids)

		ap = AnalysisPaths(variantDir, cohort_plot=True)
		cell_paths = ap.get_cells(
			generation=np.arange(IGNORE_FIRST_N_GENS, ap.n_generation),
			only_successful=True)

		if len(cell_paths) == 0:
			print('Skipping analysis -- not enough simulations run.')
			return

		# --- Reaction-catalyst pair identification ---
		fba_reader = TableReader(
			os.path.join(cell_paths[0], 'simOut', 'FBAResults'))
		listener_fba_reaction_ids = fba_reader.readAttribute('reactionIDs')
		listener_catalyst_ids = fba_reader.readAttribute('catalyst_ids')

		reaction_id_to_catalyst_ids_dict = (
			sim_data.process.metabolism.reaction_catalysts)
		catalyst_id_to_reaction_ids_dict = {}
		for reaction_id, cat_ids in reaction_id_to_catalyst_ids_dict.items():
			for cid in cat_ids:
				catalyst_id_to_reaction_ids_dict.setdefault(cid, []).append(
					reaction_id)

		# Either the below-line essential subset or every catalyst the FBA
		# listener reports; see RESTRICT_TO_BELOW_LINE_ESSENTIAL.
		if RESTRICT_TO_BELOW_LINE_ESSENTIAL:
			selected_catalyst_ids = set(below_line_essential_ids) & set(
				listener_catalyst_ids)
		else:
			selected_catalyst_ids = set(listener_catalyst_ids)
		print(f"Estimating k_eff values for {len(selected_catalyst_ids)} catalysts "
			f"({'below-line essential only' if RESTRICT_TO_BELOW_LINE_ESSENTIAL else 'all listener catalysts'}).")

		pair_reaction_ids = []
		pair_catalyst_ids = []
		for catalyst_id in sorted(selected_catalyst_ids):
			if catalyst_id not in catalyst_id_to_reaction_ids_dict:
				print(f"Warning: catalyst {catalyst_id} not in "
					f"reaction_catalysts mapping.")
				continue
			for reaction_id in catalyst_id_to_reaction_ids_dict[catalyst_id]:
				pair_reaction_ids.append(reaction_id)
				pair_catalyst_ids.append(catalyst_id)

		# Drop reactions whose catalyst set is only partly covered -- the
		# flux through them cannot be cleanly attributed to a single enzyme.
		# Measured against the selected set, so widening the selection widens
		# coverage here too.
		reaction_id_to_idx = {r: i for i, r in enumerate(listener_fba_reaction_ids)}
		catalyst_id_to_idx = {c: i for i, c in enumerate(listener_catalyst_ids)}

		reactions_to_filter_out = set()
		for reaction_id in set(pair_reaction_ids):
			all_cats = reaction_id_to_catalyst_ids_dict.get(reaction_id, [])
			covered = sum(1 for c in all_cats if c in selected_catalyst_ids)
			if len(all_cats) > 1 and covered < len(all_cats):
				reactions_to_filter_out.add(reaction_id)
		print(f"Reactions with mixed catalyst sets (filtered out): "
			f"{len(reactions_to_filter_out)}")

		rxn_indexes = []
		cat_indexes = []
		valid_pair_reaction_ids = []
		valid_pair_catalyst_ids = []
		for rxn_id, cat_id in zip(pair_reaction_ids, pair_catalyst_ids):
			if rxn_id in reactions_to_filter_out:
				continue
			if rxn_id not in reaction_id_to_idx:
				print(f"Warning: reaction {rxn_id} not in FBA reaction IDs.")
				continue
			if cat_id not in catalyst_id_to_idx:
				print(f"Warning: catalyst {cat_id} not in catalyst IDs.")
				continue
			rxn_indexes.append(reaction_id_to_idx[rxn_id])
			cat_indexes.append(catalyst_id_to_idx[cat_id])
			valid_pair_reaction_ids.append(rxn_id)
			valid_pair_catalyst_ids.append(cat_id)

		rxn_indexes = np.array(rxn_indexes)
		cat_indexes = np.array(cat_indexes)
		n_pairs = len(rxn_indexes)
		print(f"{n_pairs} valid reaction-catalyst pairs across {len(cell_paths)} cells.")

		if n_pairs == 0:
			print('No valid reaction-catalyst pairs found.')
			return

		cell_density = sim_data.constants.cell_density
		cell_density_value = cell_density.asNumber(MASS_UNITS / VOLUME_UNITS)

		# --- Allocate accumulators (one independent set per view) ---
		accumulators = {v: {} for v in VIEWS}
		top_k = {v: {} for v in VIEWS}
		running_stats = {v: {} for v in VIEWS}
		for view in VIEWS:
			for q in QUANTITY_ORDER:
				edges = QUANTITY_BINS[q][0]
				accumulators[view][q] = np.zeros(
					(n_pairs, len(edges) - 1), dtype=np.int64)
				top_k[view][q] = [
					np.empty(0, dtype=float) for _ in range(n_pairs)]
				running_stats[view][q] = {
					'min':     np.full(n_pairs, np.inf),
					'max':     np.full(n_pairs, -np.inf),
					'sum':     np.zeros(n_pairs),
					'n':       np.zeros(n_pairs, dtype=np.int64),
					'n_cells': np.zeros(n_pairs, dtype=np.int64),
				}

		# Extra k_eff-only accumulators for the estimators.  Both are global
		# across views (k_eff distribution itself is the same in default and
		# active views; the estimators are time-series / value-set properties
		# of the raw nonzero k_eff samples, not of a view-specific filter).
		top_k_gap = [np.empty(0, dtype=float) for _ in range(n_pairs)]
		per_pair_smoothed_max = np.full(n_pairs, -np.inf, dtype=float)

		# Spike characterization accumulators (global across views, per pair):
		# a spike is a run of consecutive timesteps above SPIKE_FACTOR x the
		# cell median k_eff.  See SPIKE_FACTOR.
		spike_events = np.zeros(n_pairs, dtype=np.int64)
		spike_single_step = np.zeros(n_pairs, dtype=np.int64)
		spike_steps = np.zeros(n_pairs, dtype=np.int64)
		spike_max_run_steps = np.zeros(n_pairs, dtype=np.int64)
		spike_max_run_seconds = np.zeros(n_pairs, dtype=float)
		spike_valid_steps = np.zeros(n_pairs, dtype=np.int64)

		# --- Per-cell read + accumulate ---
		cells_processed = 0
		for cell_path in cell_paths:
			sim_out = os.path.join(cell_path, 'simOut')
			try:
				counts_to_molar = TableReader(
					os.path.join(sim_out, 'EnzymeKinetics')
				).readColumn('countsToMolar', squeeze=False)[1:]
				cell_mass = TableReader(
					os.path.join(sim_out, 'Mass')
				).readColumn('cellMass', squeeze=True)[1:]
				dry_mass = TableReader(
					os.path.join(sim_out, 'Mass')
				).readColumn('dryMass', squeeze=True)[1:]
				catalyst_counts = TableReader(
					os.path.join(sim_out, 'FBAResults')
				).readColumn('catalyst_counts',
					indices=cat_indexes, squeeze=False)[1:]
				reaction_fluxes = TableReader(
					os.path.join(sim_out, 'FBAResults')
				).readColumn('reactionFluxes',
					indices=rxn_indexes, squeeze=False)[1:]
				time_step_sec = TableReader(
					os.path.join(sim_out, 'Main')
				).readColumn('timeStepSec', squeeze=True)[1:]
			except Exception as e:
				print(f"Ignored exception reading {sim_out}: {e!r}")
				continue

			conversion_coeffs = (
				dry_mass / cell_mass * cell_density_value
			)  # shape (T,)
			fluxes = (
				(COUNTS_UNITS / MASS_UNITS / TIME_UNITS)
				* (reaction_fluxes / conversion_coeffs[:, np.newaxis])
			).asNumber(units.mmol / units.g / units.h)
			fluxes[~np.isfinite(fluxes)] = np.nan

			if counts_to_molar.ndim > 1:
				conc = catalyst_counts * counts_to_molar
			else:
				conc = catalyst_counts * counts_to_molar[:, np.newaxis]

			with np.errstate(divide='ignore', invalid='ignore'):
				keff = fluxes / conc
			keff[~np.isfinite(keff)] = np.nan

			sample_arrays = {
				'keff':          keff,
				'flux':          fluxes,
				'enzyme_conc':   conc,
				'enzyme_counts': catalyst_counts.astype(float),
			}
			# Joint mask for the active-only view: timesteps where the k_eff
			# estimate itself is finite and > 0 (so flux > 0 AND conc > 0,
			# no infs or NaNs from divide-by-zero).  Same shape as the
			# per-quantity arrays so it AND-s in cleanly.
			active_mask = np.isfinite(keff) & (keff > 0)
			for view in VIEWS:
				mask = None if view == VIEW_DEFAULT else active_mask
				for q in QUANTITY_ORDER:
					_update_accumulators(
						sample_arrays[q],
						QUANTITY_BINS[q][0],
						accumulators[view][q],
						top_k[view][q],
						running_stats[view][q],
						external_mask=mask,
					)

			# --- Estimator accumulators (k_eff only, global across views) ---
			keff_valid = np.isfinite(keff) & (keff > 0)
			n_t = keff.shape[0]
			# Top-K for the gap detector: per pair, merge this cell's top
			# samples into the global top-K (cap TOP_K_GAP_CAP).
			masked_keff = np.where(keff_valid, keff, -np.inf)
			if n_t >= TOP_K_GAP_CAP:
				part = np.argpartition(
					masked_keff, -TOP_K_GAP_CAP, axis=0)[-TOP_K_GAP_CAP:, :]
				cell_top = np.take_along_axis(masked_keff, part, axis=0)
			else:
				cell_top = masked_keff
			for p in range(n_pairs):
				col = cell_top[:, p]
				col = col[np.isfinite(col)]
				if col.size:
					top_k_gap[p] = _merge_topk(
						top_k_gap[p], col, TOP_K_GAP_CAP)

			# Smoothed max: per-pair median filter (W=5) on the k_eff time
			# series with non-positive / non-finite samples zeroed out so
			# they pull the median down for isolated spikes.  Result is
			# masked back to NaN at originally-invalid positions and the
			# nanmax taken across the cell, then merged into the global
			# per-pair smoothed max via np.maximum.
			keff_for_filter = np.where(keff_valid, keff, 0.0)
			# Cumulative elapsed seconds (length T+1) so a run spanning
			# timesteps [start, end) lasts cum_sec[end] - cum_sec[start],
			# correct even with variable timestep widths.
			cum_sec = np.concatenate(([0.0], np.cumsum(time_step_sec)))
			for p in range(n_pairs):
				valid_p = keff_valid[:, p]
				if not np.any(valid_p):
					continue
				smoothed = median_filter(
					keff_for_filter[:, p], size=SMOOTH_WINDOW,
					mode='nearest')
				smoothed[~valid_p] = np.nan
				if np.any(~np.isnan(smoothed)):
					cell_max = float(np.nanmax(smoothed))
				else:
					cell_max = -np.inf
				# smoothed = 0 means "no k_eff value persisted for >= 3
				# consecutive timesteps" (the filter erased every spike).
				# Treat that as "no signal" so it won't pollute the
				# recommended estimate downstream.
				if cell_max <= 0:
					cell_max = -np.inf
				if cell_max > per_pair_smoothed_max[p]:
					per_pair_smoothed_max[p] = cell_max

				# Spike characterization: maximal runs of timesteps where this
				# pair's k_eff exceeds SPIKE_FACTOR x the cell's median k_eff.
				n_valid = int(valid_p.sum())
				if n_valid < SPIKE_MIN_CELL_SAMPLES:
					continue
				spike_valid_steps[p] += n_valid
				baseline = float(np.median(keff[valid_p, p]))
				if baseline <= 0:
					continue
				is_spike = valid_p & (keff[:, p] > SPIKE_FACTOR * baseline)
				# Run boundaries via a padded first-difference: +1 marks a run
				# start, -1 a run end (exclusive).
				edges = np.diff(np.concatenate(
					([0], is_spike.astype(np.int8), [0])))
				starts = np.where(edges == 1)[0]
				ends = np.where(edges == -1)[0]
				if starts.size == 0:
					continue
				run_lengths = ends - starts
				run_seconds = cum_sec[ends] - cum_sec[starts]
				spike_events[p] += int(starts.size)
				spike_single_step[p] += int(np.count_nonzero(run_lengths == 1))
				spike_steps[p] += int(run_lengths.sum())
				spike_max_run_steps[p] = max(
					int(spike_max_run_steps[p]), int(run_lengths.max()))
				spike_max_run_seconds[p] = max(
					float(spike_max_run_seconds[p]), float(run_seconds.max()))

			cells_processed += 1

		if cells_processed == 0:
			print('No cells successfully processed.')
			return
		print(f"Processed {cells_processed} cells.")

		# --- Build per-pair summary stats (per view) ---
		def _ratio(numer, denom):
			if denom is None or not np.isfinite(denom) or denom <= 0:
				return np.nan
			return numer / denom

		pair_stats_by_view = {}
		sorted_indices_by_view = {}
		for view in VIEWS:
			view_stats = []
			for p in range(n_pairs):
				entry = {
					'reaction_id': valid_pair_reaction_ids[p],
					'catalyst_id': valid_pair_catalyst_ids[p],
					'quantities':  {},
				}
				for q in QUANTITY_ORDER:
					stats = running_stats[view][q]
					n = int(stats['n'][p])
					if n == 0:
						entry['quantities'][q] = None
						continue
					edges = QUANTITY_BINS[q][0]
					hist = accumulators[view][q][p]
					mean_val = stats['sum'][p] / n
					percentiles = {
						label: _percentile_from_hist(hist, edges, qval)
						for label, qval in PERCENTILES
					}
					max_val = float(stats['max'][p])
					min_val = float(stats['min'][p])
					p99 = percentiles['p99']
					median = percentiles['median']
					entry['quantities'][q] = {
						'n':       n,
						'n_cells': int(stats['n_cells'][p]),
						'min':     min_val,
						'max':     max_val,
						'mean':    float(mean_val),
						**{k: float(v) for k, v in percentiles.items()},
						'max_over_p99':    _ratio(max_val, p99),
						'max_over_median': _ratio(max_val, median),
						'max_over_mean':   _ratio(max_val, mean_val),
					}
					if q == 'keff':
						p99_for_floor = (percentiles['p99']
							if np.isfinite(percentiles['p99']) else None)
						gap_est = _gap_estimate(
							top_k_gap[p], n, max_val,
							p99_floor=p99_for_floor)
						sm_raw = per_pair_smoothed_max[p]
						sm_est = (float(sm_raw)
							if np.isfinite(sm_raw) and sm_raw > 0
							else np.nan)
						# drop_top_20: throw out the top 20 samples and return
						# the next-largest value.  Reads from the same
						# top_k_gap accumulator (cap 5000) -- the 21st
						# largest sample is always present so long as the
						# pair has at least 21 positive-finite samples.
						# Falls back to max_val for sparser pairs so a low-
						# sample reaction is never punished.
						dt20_est = _drop_top_20_estimate(
							top_k_gap[p], n, max_val)
						entry['quantities'][q]['gap_estimate'] = gap_est
						entry['quantities'][q][
							'smoothed_max_estimate'] = sm_est
						entry['quantities'][q][
							'drop_top_20_estimate'] = dt20_est
						# Recommended = max of valid positive estimators;
						# fall back to max if neither produced a usable
						# value, so sparse pairs are never punished.
						finite = [v for v in (gap_est, sm_est)
							if v is not None and np.isfinite(v) and v > 0]
						if finite:
							rec = max(finite)
						elif np.isfinite(max_val):
							rec = float(max_val)
						else:
							rec = np.nan
						entry['quantities'][q]['recommended_estimate'] = rec
						entry['quantities'][q]['max_over_recommended'] = (
							_ratio(max_val, rec))
						# Sort key: max/gap_estimate surfaces every pair
						# where the gap detector flagged a bimodality,
						# even when smoothed_max disagreed and kept the
						# spike in `recommended`.  Falls back to 1.0
						# when gap == max (no trim).
						entry['quantities'][q]['max_over_gap'] = (
							_ratio(max_val, gap_est))
						entry['quantities'][q]['max_over_drop_top_20'] = (
							_ratio(max_val, dt20_est))
						# Spike characterization (global across views).
						v_steps = int(spike_valid_steps[p])
						entry['quantities'][q]['spike_events'] = int(
							spike_events[p])
						entry['quantities'][q]['spike_single_step'] = int(
							spike_single_step[p])
						entry['quantities'][q]['spike_steps'] = int(
							spike_steps[p])
						entry['quantities'][q]['spike_max_run_steps'] = int(
							spike_max_run_steps[p])
						entry['quantities'][q]['spike_max_run_seconds'] = float(
							spike_max_run_seconds[p])
						entry['quantities'][q]['spike_time_frac'] = (
							spike_steps[p] / v_steps if v_steps > 0
							else np.nan)
				view_stats.append(entry)
			pair_stats_by_view[view] = view_stats

			def _sort_key(p, _stats=view_stats):
				kc = _stats[p]['quantities'].get('keff')
				if kc is None:
					return -np.inf
				r = kc.get('max_over_gap')
				return r if (r is not None and np.isfinite(r)) else -np.inf

			sorted_indices_by_view[view] = sorted(
				range(n_pairs), key=_sort_key, reverse=True)

		# --- Write summary CSVs (one per view) ---
		timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
		n_gens_used = ap.n_generation - IGNORE_FIRST_N_GENS
		view_note = {
			VIEW_DEFAULT: 'per-quantity positive-finite filter',
			VIEW_ACTIVE:  'active-only: all quantities restricted to timesteps where the k_eff estimate is finite and > 0',
		}

		def _fmt(x):
			return f"{x:.6g}" if (x is not None and np.isfinite(x)) else ''

		for view in VIEWS:
			provenance = (
				f'# Generated by models/ecoli/analysis/cohort/keff_estimates_v2_with_estimators.py'
				f' on {timestamp}.'
				f' View: {view} ({view_note[view]}).'
				f' {ap.n_seed} seed(s), gens {IGNORE_FIRST_N_GENS}-{ap.n_generation - 1}'
				f' ({n_gens_used} gens used),'
				f' {cells_processed}/{len(cell_paths)} cells processed.\n'
			)
			csv_path = os.path.join(
				plotOutDir,
				f'keff_estimates_v2_with_estimators_summary'
				f'{VIEW_SUFFIX[view]}.csv')
			pair_stats = pair_stats_by_view[view]
			sorted_indices = sorted_indices_by_view[view]
			with open(csv_path, 'w', newline='', encoding='utf-8') as fh:
				fh.write(provenance)
				fh.write(
					f'# keff_gap_estimate: top-K gap detector '
					f'(depth k_depth up to {TOP_K_GAP_CAP}, scaled to sample count;'
					f' gap threshold {GAP_THRESHOLD_LOG10:.2f} log10;'
					f' falls back to max if n<{GAP_MIN_SAMPLES} or'
					f' trim < p99).\n'
					f'# keff_smoothed_max_estimate: median filter W='
					f'{SMOOTH_WINDOW} timesteps on nonzero k_eff,'
					f' nanmax across cells (empty when no k_eff persists'
					f' for >=3 consecutive samples).\n'
					f'# keff_drop_top_20_estimate: drop the largest'
					f' {DROP_TOP_K} positive-finite k_eff samples per'
					f' pair, return the next-largest; falls back to max'
					f' when n < {DROP_TOP_K + 1}.\n'
					f'# keff_recommended: max(gap, smoothed_max), falling'
					f' back to max if neither estimator produced a'
					f' valid positive value.\n'
					f'# spike_*: a spike is a run of consecutive timesteps'
					f' where a pair k_eff exceeds {SPIKE_FACTOR:g}x that'
					f' cell median k_eff (its typical value); cells with'
					f' < {SPIKE_MIN_CELL_SAMPLES} valid samples are skipped.'
					f' spike_events counts runs across all cells,'
					f' spike_single_step counts isolated 1-timestep runs,'
					f' spike_steps is total timesteps in spikes,'
					f' spike_max_run_steps/seconds is the longest single run,'
					f' spike_time_frac = spike_steps / valid timesteps.\n'
					f'# Sort: rows sorted by k_eff max/gap_estimate'
					f' descending, so pairs the gap detector trimmed'
					f' appear first regardless of what smoothed_max did.\n')
				writer = csv.writer(fh)
				writer.writerow([
					'reaction_id', 'catalyst_id', 'quantity',
					'n_samples', 'n_cells_with_data',
					'min', 'p05', 'p25', 'median', 'mean',
					'p75', 'p95', 'p99', 'max',
					'max_over_p99', 'max_over_median', 'max_over_mean',
					'keff_gap_estimate', 'keff_smoothed_max_estimate',
					'keff_drop_top_20_estimate',
					'keff_recommended',
					'max_over_gap', 'max_over_drop_top_20',
					'max_over_recommended',
					'spike_events', 'spike_single_step', 'spike_steps',
					'spike_max_run_steps', 'spike_max_run_seconds',
					'spike_time_frac',
				])
				for p in sorted_indices:
					entry = pair_stats[p]
					for q in QUANTITY_ORDER:
						s = entry['quantities'].get(q)
						if s is None:
							writer.writerow([
								entry['reaction_id'], entry['catalyst_id'], q,
								0, 0,
								'', '', '', '', '', '', '', '', '',
								'', '', '',
								'', '', '', '', '', '', '',
								'', '', '', '', '', '',
							])
							continue
						extra_cols = ['', '', '', '', '', '', '',
							'', '', '', '', '', '']
						if q == 'keff':
							extra_cols = [
								_fmt(s.get('gap_estimate')),
								_fmt(s.get('smoothed_max_estimate')),
								_fmt(s.get('drop_top_20_estimate')),
								_fmt(s.get('recommended_estimate')),
								_fmt(s.get('max_over_gap')),
								_fmt(s.get('max_over_drop_top_20')),
								_fmt(s.get('max_over_recommended')),
								s.get('spike_events', 0),
								s.get('spike_single_step', 0),
								s.get('spike_steps', 0),
								s.get('spike_max_run_steps', 0),
								_fmt(s.get('spike_max_run_seconds')),
								_fmt(s.get('spike_time_frac')),
							]
						writer.writerow([
							entry['reaction_id'], entry['catalyst_id'], q,
							s['n'], s['n_cells'],
							_fmt(s['min']), _fmt(s['p05']), _fmt(s['p25']),
							_fmt(s['median']), _fmt(s['mean']),
							_fmt(s['p75']), _fmt(s['p95']), _fmt(s['p99']),
							_fmt(s['max']),
							_fmt(s['max_over_p99']), _fmt(s['max_over_median']),
							_fmt(s['max_over_mean']),
							*extra_cols,
						])
			print(f"Wrote {csv_path}")

		# --- Top-K dump for offline gap-threshold sweeps ---
		# Pickle the per-pair raw top-K k_eff samples (cap TOP_K_GAP_CAP)
		# plus the n/max/p99 metadata _gap_estimate needs, so
		# keff_v2_gap_threshold_compare.py can recompute gap estimates at
		# arbitrary thresholds without rerunning this whole analysis.
		if SAVE_TOP_K_GAP_DUMP:
			default_stats = pair_stats_by_view[VIEW_DEFAULT]
			dump_payload = {
				'pair_ids': list(zip(
					valid_pair_reaction_ids, valid_pair_catalyst_ids)),
				'top_k_gap': [
					np.asarray(top_k_gap[p], dtype=float)
					for p in range(n_pairs)
				],
				'n_samples': np.array(
					[(default_stats[p]['quantities'].get('keff') or {}).get('n', 0)
						for p in range(n_pairs)], dtype=np.int64),
				'max': np.array(
					[(default_stats[p]['quantities'].get('keff') or {})
						.get('max', np.nan)
						for p in range(n_pairs)], dtype=float),
				'p99': np.array(
					[(default_stats[p]['quantities'].get('keff') or {})
						.get('p99', np.nan)
						for p in range(n_pairs)], dtype=float),
				'config': {
					'TOP_K_GAP_CAP':      TOP_K_GAP_CAP,
					'TOP_K_GAP_FLOOR':    TOP_K_GAP_FLOOR,
					'TOP_K_GAP_FRACTION': TOP_K_GAP_FRACTION,
					'GAP_THRESHOLD_LOG10': GAP_THRESHOLD_LOG10,
					'GAP_MIN_SAMPLES':    GAP_MIN_SAMPLES,
				},
			}
			dump_path = os.path.join(
				plotOutDir, 'keff_estimates_v2_top_k_gap.pkl')
			with open(dump_path, 'wb') as fh:
				pickle.dump(dump_payload, fh)
			print(f"Wrote {dump_path}")

		# --- PDF generation (per view) ---
		# v2_with_estimators always draws the three estimator lines on the
		# k_eff panel directly, so the legacy MAKE_KEFF_OVERLAY_PDFS path
		# from v2 is unused here.
		if MAKE_DISTRIBUTION_PDFS:
			for view in VIEWS:
				self._make_pdfs(
					plotOutDir,
					sorted_indices_by_view[view],
					pair_stats_by_view[view],
					accumulators[view], top_k[view],
					chosen_keffs=None, suffix=VIEW_SUFFIX[view])
			# One cohort-level spike summary.  Spike stats are global (not
			# view-specific), so produce it once from the default view.
			self._make_spike_summary_pdf(
				plotOutDir, pair_stats_by_view[VIEW_DEFAULT])

	# ------------------------------------------------------------------------
	# Plotting
	# ------------------------------------------------------------------------

	def _make_spike_summary_pdf(self, plotOutDir, pair_stats):
		"""Aggregate per-reaction spike statistics into one overview figure.

		Reads the k_eff spike fields attached in do_plot and renders a 2x2
		cohort-level summary: the longest sustained spike per reaction, how
		single-timestep-dominated each reaction is, the fraction of time spent
		in spikes, and how hard the gap estimator trims versus the longest
		spike.  Answers the question the per-reaction pages can't -- across all
		reactions, are high k_eff tails driven by isolated numerical glitches or
		by sustained demand events?
		"""
		max_run, single_frac, time_frac, max_over_gap = [], [], [], []
		for entry in pair_stats:
			kc = entry['quantities'].get('keff')
			if kc is None:
				continue
			ev = int(kc.get('spike_events', 0) or 0)
			if ev <= 0:
				continue
			max_run.append(int(kc.get('spike_max_run_steps', 0) or 0))
			single_frac.append(int(kc.get('spike_single_step', 0) or 0) / ev)
			tf = kc.get('spike_time_frac')
			time_frac.append(tf if (tf is not None and np.isfinite(tf))
				else np.nan)
			mog = kc.get('max_over_gap')
			max_over_gap.append(mog if (mog is not None and np.isfinite(mog))
				else np.nan)

		n_pairs_keff = sum(
			1 for e in pair_stats if e['quantities'].get('keff') is not None)
		n_with_spikes = len(max_run)
		out_path = os.path.join(
			plotOutDir,
			'keff_estimates_v2_with_estimators_spike_summary.pdf')

		fig, axes = plt.subplots(2, 2, figsize=(13, 9))
		if n_with_spikes == 0:
			for ax in axes.ravel():
				ax.axis('off')
			axes[0, 0].text(0.5, 0.5,
				f'no >={SPIKE_FACTOR:g}x-median spikes detected '
				f'across {n_pairs_keff} reactions',
				ha='center', va='center', fontsize=12, color='grey')
			with PdfPages(out_path) as pdf:
				pdf.savefig(fig)
			plt.close(fig)
			print(f"Wrote {out_path}")
			return

		max_run = np.array(max_run)
		single_frac = np.array(single_frac)
		time_frac = np.array(time_frac, dtype=float)
		max_over_gap = np.array(max_over_gap, dtype=float)
		cap = 30
		n_single_only = int(np.count_nonzero(max_run == 1))

		# Panel A: longest sustained spike per reaction (timesteps).  A bar at
		# x=1 that dominates means most reactions' worst spike is one glitch.
		axA = axes[0, 0]
		axA.hist(np.clip(max_run, 1, cap),
			bins=np.arange(0.5, cap + 1.5, 1), color='#7e1ec6', alpha=0.8)
		axA.set_xlabel(f'longest sustained spike (timesteps, clipped at {cap})')
		axA.set_ylabel('reactions')
		axA.set_title('Longest spike run per reaction')
		axA.text(0.97, 0.95,
			f'{n_single_only}/{n_with_spikes} peak at a single timestep',
			transform=axA.transAxes, ha='right', va='top', fontsize=8)

		# Panel B: fraction of a reaction's spike events that are one timestep.
		axB = axes[0, 1]
		axB.hist(single_frac, bins=np.linspace(0, 1, 21),
			color='#1f77b4', alpha=0.8)
		axB.set_xlabel('fraction of spike events lasting a single timestep')
		axB.set_ylabel('reactions')
		axB.set_title('How blip-dominated is each reaction?')

		# Panel C: fraction of valid time spent in spikes (log x).
		axC = axes[1, 0]
		tf_pos = time_frac[np.isfinite(time_frac) & (time_frac > 0)]
		if tf_pos.size:
			lo = np.floor(np.log10(tf_pos.min()))
			axC.hist(tf_pos,
				bins=np.logspace(lo, 0, int((0 - lo) * 4) + 1),
				color='#2ca02c', alpha=0.8)
			axC.set_xscale('log')
		axC.set_xlabel('fraction of valid time in spikes')
		axC.set_ylabel('reactions')
		axC.set_title('Time spent in spikes per reaction')

		# Panel D: how hard the gap estimator trims vs longest spike.  Points
		# high on y with a short x (and light color = single-step) are spikes
		# the gap detector rightly trimmed; high y with long x warrants a look.
		axD = axes[1, 1]
		finite = np.isfinite(max_over_gap)
		if np.any(finite):
			sc = axD.scatter(
				np.clip(max_run[finite], 1, cap),
				np.clip(max_over_gap[finite], 1, None),
				c=single_frac[finite], cmap='viridis', vmin=0, vmax=1,
				s=18, alpha=0.8, edgecolors='none')
			cb = fig.colorbar(sc, ax=axD)
			cb.set_label('single-step fraction', fontsize=8)
		axD.set_yscale('log')
		axD.set_xlabel(f'longest sustained spike (timesteps, clipped at {cap})')
		axD.set_ylabel('max / gap estimate')
		axD.set_title('Gap trim vs longest spike')
		axD.axhline(1.0, color='grey', ls='--', lw=0.8)

		fig.suptitle(
			f'k_eff spike summary -- {n_with_spikes}/{n_pairs_keff} reactions '
			f'with >={SPIKE_FACTOR:g}x-median spikes; '
			f'{n_single_only} peak at a single timestep; '
			f'median longest run {int(np.median(max_run))} timestep(s).',
			fontsize=11)
		fig.tight_layout(rect=[0, 0, 1, 0.96])
		with PdfPages(out_path) as pdf:
			pdf.savefig(fig)
		plt.close(fig)
		print(f"Wrote {out_path}")

	def _make_pdfs(self, plotOutDir, sorted_indices, pair_stats,
				   accumulators, top_k, chosen_keffs=None, suffix=''):
		# Honor module-level enable list, but preserve the canonical style
		# order so output ordering is deterministic regardless of how the
		# user wrote PLOT_STYLES_ENABLED.
		styles = [s for s in PLOT_STYLES_AVAILABLE if s in PLOT_STYLES_ENABLED]
		if not styles:
			print("No plot styles enabled; skipping PDF generation.")
			return
		paths = {
			s: os.path.join(
				plotOutDir,
				f'keff_estimates_v2_with_estimators_dist_{s}{suffix}.pdf')
			for s in styles
		}
		with contextlib.ExitStack() as stack:
			pdfs = {s: stack.enter_context(PdfPages(paths[s]))
				for s in styles}
			for p in sorted_indices:
				entry = pair_stats[p]
				kc = entry['quantities'].get('keff')
				if kc is None:
					continue
				chosen = chosen_keffs[p] if chosen_keffs is not None else None
				for s in styles:
					fig = self._render_figure(
						entry, accumulators, top_k, p, s, chosen)
					pdfs[s].savefig(fig, bbox_inches='tight')
					plt.close(fig)
		for path in paths.values():
			print(f"Wrote {path}")

	def _render_figure(self, entry, accumulators, top_k, p, style, chosen_keff):
		fig, axes = plt.subplots(2, 2, figsize=(13, 8))

		kc = entry['quantities']['keff']
		def _fmt_ratio(x):
			return f"{x:.3g}" if (x is not None and np.isfinite(x)) else "n/a"
		gap_est = kc.get('gap_estimate')
		sm_est = kc.get('smoothed_max_estimate')
		dt20_est = kc.get('drop_top_20_estimate')
		rec_est = kc.get('recommended_estimate')
		suptitle = (
			f"{entry['reaction_id']}\n"
			f"catalyst: {entry['catalyst_id']}   |   "
			f"k_eff max/p99 = {_fmt_ratio(kc['max_over_p99'])},  "
			f"max/median = {_fmt_ratio(kc['max_over_median'])},  "
			f"max/mean = {_fmt_ratio(kc['max_over_mean'])}\n"
			f"gap = {_fmt_ratio(gap_est)},  "
			f"smoothed_max = {_fmt_ratio(sm_est)},  "
			f"drop_top_20 = {_fmt_ratio(dt20_est)},  "
			f"recommended = {_fmt_ratio(rec_est)}\n"
			f"(max/gap = {_fmt_ratio(kc.get('max_over_gap'))},  "
			f"max/drop_top_20 = {_fmt_ratio(kc.get('max_over_drop_top_20'))},  "
			f"max/recommended = {_fmt_ratio(kc.get('max_over_recommended'))})"
		)
		fig.suptitle(suptitle, fontsize=10)

		for q in QUANTITY_ORDER:
			r, c = SUBPLOT_POSITIONS[q]
			ax = axes[r, c]
			edges, xlabel = QUANTITY_BINS[q]
			hist = accumulators[q][p]
			s = entry['quantities'].get(q)

			ax.set_xscale('log')
			ax.set_xlabel(xlabel)

			if s is None or hist.sum() == 0:
				ax.text(0.5, 0.5, 'no data', ha='center', va='center',
					transform=ax.transAxes, fontsize=10, color='grey')
				ax.set_title(q, fontsize=10)
				continue

			centers = np.sqrt(edges[:-1] * edges[1:])
			widths = edges[1:] - edges[:-1]

			if style == 'ecdf':
				ax.bar(centers, hist, width=widths, align='center',
					color='#1f77b4', alpha=0.7, edgecolor='none')
				ax.set_ylabel('count')
				ax2 = ax.twinx()
				cum = np.cumsum(hist) / hist.sum()
				ax2.step(edges[1:], cum, where='post',
					color='#d62728', lw=1.2)
				ax2.set_ylim(0, 1.02)
				ax2.set_ylabel('ECDF', color='#d62728')
				ax2.tick_params(axis='y', colors='#d62728')
			else:
				# logy and logy_rug share the histogram body.
				ax.bar(centers, hist, width=widths, align='center',
					color='#1f77b4', alpha=0.7, edgecolor='none')
				ax.set_yscale('log')
				ax.set_ylabel('count (log)')
				if style == 'logy_rug':
					tk = top_k[q][p]
					if tk.size:
						ymin, ymax = ax.get_ylim()
						y_rug = ymax / 1.4
						ax.scatter(tk, np.full(tk.size, y_rug),
							marker='|', s=120, c='k', linewidths=1.0)
						ax.text(0.99, 0.97, f'top {tk.size} values',
							transform=ax.transAxes, ha='right', va='top',
							fontsize=7, color='k')

			ax.set_title(
				f"{q} -- n={s['n']:,}, max/p99={_fmt_ratio(s['max_over_p99'])}",
				fontsize=9)

			# Reference / estimator lines sit at zorder 0.5 so the
			# histogram bars (default zorder 1) are drawn on top -- the
			# distribution stays readable even where the recommended line
			# crosses a populated bin.  The bars use alpha=0.7 so the line
			# colors still show through in the populated regions.
			LINE_Z = 0.5
			if np.isfinite(s['median']):
				ax.axvline(s['median'], color='grey',
					ls='--', lw=0.8, label='median', zorder=LINE_Z)
			if np.isfinite(s['p99']):
				ax.axvline(s['p99'], color='orange',
					ls='--', lw=0.8, label='p99', zorder=LINE_Z)
			if np.isfinite(s['max']):
				ax.axvline(s['max'], color='red',
					ls='--', lw=0.8, label='max', zorder=LINE_Z)

			if q == 'keff':
				# Estimator overlays: purple = top-K gap, green = smoothed
				# max (W=5), orange = drop_top_20 (fixed-K trimmed max).
				# `recommended` (= max of gap + smoothed_max) is kept in the
				# CSV but is no longer drawn on the plot.
				if gap_est is not None and np.isfinite(gap_est):
					ax.axvline(gap_est, color='#7e1ec6', ls='--', lw=1.0,
						label='gap est.', zorder=LINE_Z)
				if sm_est is not None and np.isfinite(sm_est):
					ax.axvline(sm_est, color='#2ca02c', ls='--', lw=1.0,
						label='smoothed_max', zorder=LINE_Z)
				if dt20_est is not None and np.isfinite(dt20_est):
					ax.axvline(dt20_est, color='#ff7f0e', ls=':', lw=1.0,
						label='drop_top_20', zorder=LINE_Z)

				# Spike summary: are the high tail values one sustained event
				# or scattered single-timestep glitches?  Anchored upper-right
				# under the rug caption.
				sp_events = s.get('spike_events', 0)
				sp_single = s.get('spike_single_step', 0)
				sp_max_steps = s.get('spike_max_run_steps', 0)
				sp_max_sec = s.get('spike_max_run_seconds', 0.0) or 0.0
				ax.text(0.99, 0.88,
					f">{SPIKE_FACTOR:g}x-median spikes: {sp_events:,}\n"
					f"  single-step: {sp_single:,}\n"
					f"  longest: {sp_max_steps} steps ({sp_max_sec:.0f}s)",
					transform=ax.transAxes, ha='right', va='top',
					fontsize=6.5, color='#7e1ec6')

			if q == 'keff':
				# On the rug variant, the rug + caption sit in the upper-right
				# corner; push the legend to upper-left to avoid overlap.
				legend_loc = 'upper left' if style == 'logy_rug' else 'upper right'
				ax.legend(loc=legend_loc, fontsize=6, framealpha=0.85,
					ncol=2)

		# Slightly more top margin than v2 (extra suptitle line for estimators).
		fig.tight_layout(rect=[0, 0, 1, 0.90])
		return fig


if __name__ == '__main__':
	Plot().cli()
