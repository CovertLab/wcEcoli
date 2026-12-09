"""
mRNA and monomer count traces, for three gene sets, on two x axes.

The same per-timestep traces are rendered under two x transforms:

  generation  x(t) = gen_number + (t - t_start) / (t_end - t_start), so every
              generation spans unit width. Shows per-generation behaviour: did
              the gene fire in this cell cycle at all, and did the burst carry
              over into the daughters.
  time        x(t) = (t - t_first) / 60, in minutes, rebased so the first
              plotted generation starts at 0. Shows kinetics: accumulation
              slope, degradation, and how long a protein persists after its
              mRNA stops.

Gene sets, all plotted in one run, with the set name in every output filename:

  anaerobic   the fixed anaerobic-respiration panel, one subunit per complex
              (sc.curated_panel('anaerobic')), over SEEDS_ANAEROBIC.
  curated10   the 10-gene panel shared with subgen_peak_counts.py and
              subgen_protein_distribution.py (sc.curated_panel('curated10')),
              over seeds chosen by gene coverage (see _coverage_ranked_seeds).
  subgen_top  the subgenerational genes with the highest
              Definition-5 mean, from the extraction cache, over the first
              N_SEEDS_TO_PLOT strict-successful seeds.
  araB_single araB alone, over seeds whose plotted window holds exactly
              SINGLE_TRANSCRIPT_TARGET completed araB transcripts in total
              (see _single_transcript_seeds), so the trace shows one
              isolated burst. "Completed" is the Def-5 count
              (countRnaCistronSynthesized); an mRNA made before the burn-in
              cutoff, or still elongating at either end of the window, can
              still appear in the trace, so the plotted mRNA trace is checked
              for a single nonzero run and a warning is printed if not.

Every gene gets its own single-panel figure. 

Writes everything under plotOut/<plotOutFileName>/, one folder per gene set,
seed and plot type, so a set's hundreds of per-gene figures stay browsable:
  run_metadata.json                                  provenance
  <set>/seed<SSSSSS>/traces.tsv                      plotted traces
  <set>/seed<SSSSSS>/{monomer,mRNA}_generation/<gene>.pdf   generation axis
  <set>/seed<SSSSSS>/{monomer,mRNA}_time/<gene>.pdf         minutes axis
exportFigure also puts low_res_plots/ and svg_plots/ copies in each plot-type
folder.

The trace TSV carries both molecule types, so every figure this script draws
can be redrawn downstream without simOut.

Definition 5 always means the CI form (sc.classify_def5_ci). The `subgen_top`
set and curated10's coverage-based seed ranking both read subgen_extract.py's
cache, and each degrades on its own if it is missing: subgen_top is skipped with
a message, curated10 falls back to the first N strict-successful seeds.

Time-series traces always come from simOut, since dynamics need the full
within-generation trace; only gene SELECTION and seed RANKING are cached.
"""

import csv
import os
import pickle
import re

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from models.ecoli.analysis import cohortAnalysisPlot
from models.ecoli.analysis.cohort import subgen_helper_functions as sc
from wholecell.analysis.analysis_tools import (
	exportFigure, read_stacked_columns, stacked_cell_identification)
from wholecell.io.tablereader import TableReader

IGNORE_FIRST_N_GENS = sc.IGNORE_FIRST_N_GENS
SEEDS_ANAEROBIC = np.arange(20, 25)
N_SUBGEN_TO_PLOT = 12
N_SEEDS_TO_PLOT = 3
COLOR_LINE = 'mediumseagreen'  # 'skyblue'
PANEL = 'anaerobic'
PANEL_CURATED = 'curated10'
SEEDS_CURATED10 = None
N_SEEDS_CURATED10 = 3
SINGLE_SET_NAME = 'araB_single'
SINGLE_TRANSCRIPT_GENES = ('RIBULOKIN-MONOMER[c]',)  # araB
SINGLE_TRANSCRIPT_TARGET = 1  # completed transcripts over the plotted window
N_SEEDS_SINGLE = 3
FIG_SIZE_PER_GENE = (16, 6)  # inches, one gene per figure
MAX_GEN_XTICKS = 12  # cap on generation-axis tick labels
X_AXES = ('generation', 'time')
SHADE_ZERO = True
ZERO_SHADE_ALPHA = 0.15
WRITE_TRACE_TSV = True


def _gene_slugs(names):
	"""Filename-safe, collision-free stems, one per gene, in panel order.

	The curated panels hold clean symbols, but subgen_top's names come from the
	extraction's gene_ids, which carry no such guarantee; a slug that collided
	would silently overwrite another gene's figure, so duplicates fall back to
	the column index.
	"""
	slugs, seen = [], set()
	for i, name in enumerate(names):
		slug = re.sub(r'[^A-Za-z0-9._-]', '_', str(name))
		if slug in seen:
			slug = '%s_%d' % (slug, i)
		seen.add(slug)
		slugs.append(slug)
	return slugs


class Plot(cohortAnalysisPlot.CohortAnalysisPlot):
	def do_plot(self, variantDir, plotOutDir, plotOutFileName, simDataFile,
			validationDataFile, metadata):
		with open(simDataFile, 'rb') as f:
			sim_data = pickle.load(f)
		# Ignore data from predefined number of generations per seed
		if self.ap.n_generation <= IGNORE_FIRST_N_GENS:
			print('Skipping analysis - not enough generations run.')
			return

		# Strict-successful seeds
		success = sc.compute_seed_success(self.ap, self.ap.n_generation)
		successful = success['successful_seeds']
		if not len(successful):
			print('No strict-successful seeds found. Skipping.')
			return

		gene_sets = [
			self._anaerobic_gene_set(sim_data, successful),
			self._curated_gene_set(sim_data, successful, plotOutDir),
			]
		subgen_set = self._subgen_gene_set(plotOutDir, successful)
		if subgen_set is not None:
			gene_sets.append(subgen_set)
		single_set, single_totals = self._single_transcript_gene_set(
			sim_data, plotOutDir, successful)
		if single_set is not None:
			gene_sets.append(single_set)

		# All outputs go under one folder; the extraction cache this script
		# READS stays in plotOutDir.
		out_root = os.path.join(plotOutDir, plotOutFileName)
		os.makedirs(out_root, exist_ok=True)

		plotted = {}
		for set_name, names, cistron_ids, monomer_ids, seeds in gene_sets:
			if not len(seeds):
				print('[%s] No strict-successful seeds to plot. Skipping.'
					% set_name)
				continue
			print('[%s] %d genes over seeds %s: %s'
				% (set_name, len(names),
					', '.join(str(s) for s in seeds), ', '.join(names)))
			self._plot_gene_set(out_root, metadata,
				set_name, names, cistron_ids, monomer_ids, seeds)
			plotted[set_name] = {
				'n_genes': len(names),
				'genes': list(names),
				'seeds': [int(s) for s in seeds],
				}

		sim_metadata_path, sim_metadata = sc.load_sim_metadata(variantDir)
		sc.write_run_metadata(
			os.path.join(out_root, 'run_metadata.json'),
			'subgen_monomer_dynamics.py',
			{
				'ignore_first_n_gens': IGNORE_FIRST_N_GENS,
				'x_axes': list(X_AXES),
				'shade_zero': SHADE_ZERO,
				'n_subgen_to_plot': N_SUBGEN_TO_PLOT,
				'n_seeds_curated10': N_SEEDS_CURATED10,
				'panels': [PANEL, PANEL_CURATED],
				'one_fig_per_gene': True,
				'fig_size_per_gene': list(FIG_SIZE_PER_GENE),
				'max_gen_xticks': MAX_GEN_XTICKS,
				'single_transcript_genes': list(SINGLE_TRANSCRIPT_GENES),
				'single_transcript_target': SINGLE_TRANSCRIPT_TARGET,
				'n_seeds_single': N_SEEDS_SINGLE,
				},
			sim_metadata_path=sim_metadata_path,
			sim_metadata=sim_metadata,
			extra={'gene_sets': plotted,
				'n_successful_seeds': len(successful),
				'single_transcript_totals_per_seed': single_totals},
			)

	# gene sets

	def _anaerobic_gene_set(self, sim_data, successful):
		"""The fixed anaerobic panel, ordered by monomer id."""
		monomers_of_interest, name_dict = sc.curated_panel(PANEL)
		cistron_ids = self._cistrons_for(sim_data, monomers_of_interest)
		names = [name_dict[m] for m in monomers_of_interest]
		seeds = [int(s) for s in SEEDS_ANAEROBIC if s in successful]
		if len(seeds) < len(SEEDS_ANAEROBIC):
			print('[%s] Plotting %d of %d requested seeds; the rest are not '
				'strict-successful seeds. This is the only reason the figure '
				'count differs between cohorts.'
				% (PANEL, len(seeds), len(SEEDS_ANAEROBIC)))
		return (PANEL, names, cistron_ids, list(monomers_of_interest), seeds)

	def _curated_gene_set(self, sim_data, successful, plotOutDir):
		monomers_of_interest, name_dict = sc.curated_panel(PANEL_CURATED)
		cistron_ids = self._cistrons_for(sim_data, monomers_of_interest)
		names = [name_dict[m] for m in monomers_of_interest]
		if SEEDS_CURATED10 is not None:
			seeds = [int(s) for s in SEEDS_CURATED10 if s in successful]
			if len(seeds) < len(SEEDS_CURATED10):
				print('[%s] Plotting %d of %d pinned seeds; the rest are not '
					'strict-successful.'
					% (PANEL_CURATED, len(seeds), len(SEEDS_CURATED10)))
		else:
			seeds = self._coverage_ranked_seeds(
				plotOutDir, monomers_of_interest, successful,
				N_SEEDS_CURATED10)
		return (PANEL_CURATED, names, cistron_ids,
			list(monomers_of_interest), seeds)

	def _cistrons_for(self, sim_data, monomer_ids):
		protein_id_to_cistron_id = {
			protein['id']: protein['cistron_id']
			for protein in sim_data.process.translation.monomer_data
			}
		return [protein_id_to_cistron_id[m] for m in monomer_ids]

	def _coverage_ranked_seeds(self, plotOutDir, monomer_ids, successful, n):
		"""Seeds ranked by how many of these genes are ever present.

		`sorted(successful)[:n]` is the right rule for subgen_top, which picks
		the HIGHEST-expressed subgen genes, but wrong for a fixed panel holding
		rarely expressed ones: on sim set 1 it returns seeds 1, 2, 3, and lacZ
		is zero in every generation of seeds 2 and 3, so two of three figures
		would carry a dead flat lacZ panel. Rank instead by how many of the
		panel's genes are ever nonzero across the generations actually plotted,
		breaking ties on the total number of gene-generations with signal.

		Ranking on the plotted window matters: a seed can otherwise rank highly
		on bursts that fall outside it. Reads the extraction cache (one small
		TSV); falls back to the default rule with a message when it is absent.
		"""
		fallback = sorted(int(s) for s in successful)[:n]
		try:
			seeds_arr, generations, is_succ, gene_ids, matrix = sc.load_raw_max(
				plotOutDir, 'protein')
			raw_gene_ids, _, raw_monomer_ids = sc.load_raw_genes(plotOutDir)
		except FileNotFoundError:
			print('[%s] No extraction in %s, so seeds fall back to the first %d '
				'strict-successful seeds (%s). Run subgen_extract.py to rank '
				'seeds by panel coverage instead.'
				% (PANEL_CURATED, plotOutDir, n,
					', '.join(str(s) for s in fallback)))
			return fallback

		# The extraction matrix is keyed by gene_id; the panel is monomer ids.
		monomer_to_gene = dict(zip(raw_monomer_ids, raw_gene_ids))
		gene_index = {g: i for i, g in enumerate(gene_ids)}
		cols, missing = [], []
		for m in monomer_ids:
			gene_id = monomer_to_gene.get(m)
			if gene_id is None or gene_id not in gene_index:
				missing.append(m)
				continue
			cols.append(gene_index[gene_id])
		if missing:
			print('[%s] %d panel monomers are absent from the extraction and do '
				'not count toward coverage: %s'
				% (PANEL_CURATED, len(missing), ', '.join(missing)))
		if not cols:
			return fallback

		keep = is_succ & (generations >= IGNORE_FIRST_N_GENS)
		if not keep.any():
			return fallback
		present = matrix[np.ix_(keep, np.array(cols))] > 0
		kept_seeds = seeds_arr[keep]

		eligible = {int(s) for s in successful}
		ranked = []
		for seed in sorted({int(s) for s in kept_seeds} & eligible):
			rows = present[kept_seeds == seed]
			if not rows.size:
				continue
			per_gene = rows.sum(axis=0)
			ranked.append(
				(int((per_gene > 0).sum()), int(per_gene.sum()), seed))
		if not ranked:
			return fallback
		# Most genes with signal first, then most gene-generations, then seed.
		ranked.sort(key=lambda t: (-t[0], -t[1], t[2]))
		chosen = [seed for _, _, seed in ranked[:n]]
		print('[%s] Seeds ranked by panel coverage over generations >= %d: '
			'chose %s (genes with signal / gene-generations -- %s).'
			% (PANEL_CURATED, IGNORE_FIRST_N_GENS,
				', '.join(str(s) for s in chosen),
				'; '.join('seed %d: %d of %d / %d' % (seed, n_genes, len(cols),
					total) for n_genes, total, seed in ranked[:n])))
		return chosen

	def _subgen_gene_set(self, plotOutDir, successful):
		"""The top-N def5_CI subgen genes, or None if the extraction is absent.
		"""
		try:
			clf = sc.canonical_def5_classification(plotOutDir)
		except FileNotFoundError:
			print('[subgen_top] No extraction in %s, so the subgen gene set is '
				'skipped. Run subgen_extract.py to include it.' % plotOutDir)
			return None
		if clf['n_seeds'] == 0:
			print('[subgen_top] No successful seeds in the extraction. Skipping.')
			return None
		gene_ids, cistron_ids, monomer_ids = sc.load_raw_genes(plotOutDir)
		cat = clf['stats']['cat']
		mean = clf['stats']['mean']

		# Select the N subgen genes with the highest Def-5 mean.
		subgen_idx = np.where(cat == 'subgen')[0]
		if subgen_idx.size == 0:
			print('[subgen_top] No subgenerational genes under Definition 5. '
				'Skipping.')
			return None
		subgen_idx = subgen_idx[np.argsort(mean[subgen_idx])[::-1]]
		chosen = subgen_idx[:N_SUBGEN_TO_PLOT]
		seeds = sorted(int(s) for s in successful)[:N_SEEDS_TO_PLOT]
		return ('subgen_top',
			[gene_ids[i] for i in chosen],
			[cistron_ids[i] for i in chosen],
			[monomer_ids[i] for i in chosen],
			seeds)

	def _single_transcript_gene_set(self, sim_data, plotOutDir, successful):
		"""araB over seeds with exactly SINGLE_TRANSCRIPT_TARGET transcripts.

		Returns (gene_set or None, {seed: total transcripts}).
		"""
		_, name_dict = sc.curated_panel(PANEL_CURATED)
		monomer_ids = list(SINGLE_TRANSCRIPT_GENES)
		names = [name_dict.get(m, m) for m in monomer_ids]
		seeds, totals = self._single_transcript_seeds(
			plotOutDir, monomer_ids[0], successful, N_SEEDS_SINGLE)
		if not seeds:
			return None, totals
		cistron_ids = self._cistrons_for(sim_data, monomer_ids)
		return (SINGLE_SET_NAME, names, cistron_ids, monomer_ids, seeds), totals

	def _single_transcript_seeds(self, plotOutDir, monomer_id, successful, n):
		"""Seeds whose plotted window holds exactly SINGLE_TRANSCRIPT_TARGET
		completed transcripts of this gene, summed over every generation
		>= IGNORE_FIRST_N_GENS.

		Reads the per-cell completed-transcript matrix (the Def-5 source) from
		the extraction cache. If no seed hits the target exactly, falls back to
		the seeds with the smallest nonzero total and says so. Returns
		(chosen seeds, {seed: total}); ([], {}) if the cache is missing.
		"""
		try:
			seeds_arr, generations, is_succ, gene_ids, matrix = \
				sc.load_raw_synth(plotOutDir)
			raw_gene_ids, _, raw_monomer_ids = sc.load_raw_genes(plotOutDir)
		except FileNotFoundError:
			print('[%s] No extraction in %s, so this set is skipped. Run '
				'subgen_extract.py to include it.' % (SINGLE_SET_NAME, plotOutDir))
			return [], {}

		gene_id = dict(zip(raw_monomer_ids, raw_gene_ids)).get(monomer_id)
		gene_index = {g: i for i, g in enumerate(gene_ids)}
		if gene_id is None or gene_id not in gene_index:
			print('[%s] %s is absent from the extraction. Skipping.'
				% (SINGLE_SET_NAME, monomer_id))
			return [], {}
		col = gene_index[gene_id]

		eligible = {int(s) for s in successful}
		keep = (is_succ & (generations >= IGNORE_FIRST_N_GENS)
			& np.isin(seeds_arr, list(eligible)))
		totals = {}
		for seed in sorted({int(s) for s in seeds_arr[keep]}):
			rows = keep & (seeds_arr == seed)
			totals[seed] = int(round(matrix[rows, col].sum()))
		if not totals:
			print('[%s] No strict-successful seeds in the extraction. Skipping.'
				% SINGLE_SET_NAME)
			return [], totals

		exact = [s for s, t in totals.items() if t == SINGLE_TRANSCRIPT_TARGET]
		if exact:
			chosen = exact[:n]
			print('[%s] %d of %d seeds have exactly %d completed %s transcript(s) '
				'over generations >= %d: %s. Plotting %s.'
				% (SINGLE_SET_NAME, len(exact), len(totals),
					SINGLE_TRANSCRIPT_TARGET, monomer_id, IGNORE_FIRST_N_GENS,
					', '.join(str(s) for s in exact),
					', '.join(str(s) for s in chosen)))
			return chosen, totals

		nonzero = sorted(
			(t, s) for s, t in totals.items() if t > 0)
		if not nonzero:
			print('[%s] %s has no completed transcripts in any seed. Skipping.'
				% (SINGLE_SET_NAME, monomer_id))
			return [], totals
		chosen = [s for _, s in nonzero[:n]]
		print('[%s] No seed has exactly %d completed %s transcript(s); falling '
			'back to the smallest nonzero totals: %s.'
			% (SINGLE_SET_NAME, SINGLE_TRANSCRIPT_TARGET, monomer_id,
				'; '.join('seed %d: %d' % (s, t) for t, s in nonzero[:n])))
		return chosen, totals

	# plotting

	def _plot_gene_set(self, out_root, metadata, set_name,
			names, cistron_ids, monomer_ids, seeds):
		probe = self.ap.get_cells(
			seed=[seeds[0]],
			generation=np.arange(IGNORE_FIRST_N_GENS, self.ap.n_generation),
			only_successful=True)
		if len(probe) == 0:
			print('[%s] No cells for probe seed %d. Skipping.'
				% (set_name, seeds[0]))
			return

		# Map the chosen genes into the listener subcolumns (from a real cell).
		mRNA_indices, monomer_indices = self._index_maps(
			probe[0], cistron_ids, monomer_ids)
		# One figure per gene, so the gene name goes in the filename.
		slugs = _gene_slugs(names)

		for seed in seeds:
			cell_paths_per_seed = self.ap.get_cells(
				generation=np.arange(
					IGNORE_FIRST_N_GENS, self.ap.n_generation),
				seed=[seed], only_successful=True)
			if len(cell_paths_per_seed) == 0:
				continue
			seed_dir = os.path.join(out_root, set_name, 'seed%06d' % seed)

			monomer_counts = read_stacked_columns(
				cell_paths_per_seed, 'MonomerCounts', 'monomerCounts'
				)[:, monomer_indices]
			cistron_counts = read_stacked_columns(
				cell_paths_per_seed, 'RNACounts', 'mRNA_cistron_counts'
				)[:, mRNA_indices]
			(time, start_generation_indices,
				end_generation_indices) = self._extract_doubling_times(
				cell_paths_per_seed)

			if set_name == SINGLE_SET_NAME:
				self._check_single_run(seed, names, cistron_counts)

			for counts, molecule_type in (
					(monomer_counts, 'monomer'), (cistron_counts, 'mRNA')):
				for x_axis in X_AXES:
					self._plot_counts_dynamics(
						seed_dir, metadata, counts, names, slugs,
						molecule_type, time, start_generation_indices,
						end_generation_indices, x_axis)

			if WRITE_TRACE_TSV:
				self._write_trace_tsv(
					seed_dir, names, monomer_counts, cistron_counts, time, cell_paths_per_seed,
					start_generation_indices, end_generation_indices)

	def _check_single_run(self, seed, names, cistron_counts):
		"""Warn if a gene's mRNA trace is not exactly one contiguous nonzero
		stretch, since the completed-transcript count can miss an mRNA made
		before the window or still elongating at its edges."""
		for i, name in enumerate(names):
			nonzero = (cistron_counts[:, i] > 0).astype(np.int8)
			n_runs = int((np.diff(np.concatenate(([0], nonzero))) == 1).sum())
			peak = int(cistron_counts[:, i].max()) if len(nonzero) else 0
			if n_runs != 1 or peak != 1:
				print('  WARNING [%s] seed %d: %s mRNA trace has %d nonzero '
					'run(s), peak count %d (expected 1 run, peak 1).'
					% (SINGLE_SET_NAME, seed, name, n_runs, peak))
			else:
				print('  [%s] seed %d: %s mRNA trace is a single run with '
					'peak count 1.' % (SINGLE_SET_NAME, seed, name))

	def _index_maps(self, cell_path, cistron_ids, monomer_ids):
		"""Column indices for these genes in RNACounts and MonomerCounts."""
		rna_reader = TableReader(os.path.join(cell_path, 'simOut', 'RNACounts'))
		mRNA_ids = rna_reader.readAttribute('mRNA_cistron_ids')
		rna_reader.close()
		mRNA_id_to_index = {c: i for i, c in enumerate(mRNA_ids)}

		monomer_reader = TableReader(
			os.path.join(cell_path, 'simOut', 'MonomerCounts'))
		monomer_ids_table = monomer_reader.readAttribute('monomerIds')
		monomer_reader.close()
		monomer_id_to_index = {m: i for i, m in enumerate(monomer_ids_table)}

		return (np.array([mRNA_id_to_index[c] for c in cistron_ids]),
			np.array([monomer_id_to_index[m] for m in monomer_ids]))

	def _extract_doubling_times(self, cell_paths):
		time = read_stacked_columns(cell_paths, 'Main', 'time').squeeze()
		# Per-generation row boundaries from actual row counts.
		# read_stacked_columns stacks one cell (= one generation) per block, so
		# labeling each row by its source cell segments generations exactly,
		# with no assumption that a row is 1 s and no boundary-duplicate drift.
		cell_ids = stacked_cell_identification(
			cell_paths, 'Main', 'time').squeeze().astype(int)
		n_cells = len(cell_paths)
		start_generation_indices = np.searchsorted(
			cell_ids, np.arange(n_cells), side='left')
		# Inclusive last row of each generation; callers slice time[start:end + 1].
		end_generation_indices = np.append(
			start_generation_indices[1:], len(cell_ids)) - 1
		return time, start_generation_indices, end_generation_indices

	def _shade_zero_runs(self, ax, x, counts):
		"""Shade contiguous stretches where the count is zero."""
		zero = np.asarray(counts) == 0
		if not zero.any():
			return
		# Run boundaries from the 0/1 mask, zero-padded so runs touching either
		# end are closed.
		edges = np.diff(np.concatenate(
			([0], zero.astype(np.int8), [0])))
		for start, end in zip(np.where(edges == 1)[0],
				np.where(edges == -1)[0] - 1):
			ax.axvspan(x[start], x[end], color=sc.MUTED,
				alpha=ZERO_SHADE_ALPHA, linewidth=0, zorder=0)

	def _plot_counts_dynamics(self, seed_dir, metadata, counts, names, slugs,
			molecule_type, time, start_generation_indices,
			end_generation_indices, x_axis):
		"""One single-panel figure per gene.

		A grid packed the whole set into one figure, which left each gene a
		panel too narrow for its axis labels. Each gene now gets the full
		canvas.
		"""
		fig_dir = os.path.join(seed_dir, '%s_%s' % (molecule_type, x_axis))
		for i, name in enumerate(names):
			fig, ax = plt.subplots(figsize=FIG_SIZE_PER_GENE)
			self._draw_gene_trace(
				ax, counts[:, i], time, start_generation_indices,
				end_generation_indices, name, molecule_type, x_axis)
			plt.tight_layout()
			# Keep text as editable text in SVG/PDF output.
			with plt.rc_context({'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42}):
				exportFigure(plt, fig_dir, slugs[i], metadata)
			plt.close(fig)

	def _draw_gene_trace(self, ax, interest_counts, time,
			start_generation_indices, end_generation_indices, name,
			molecule_type, x_axis):
		gen_number = 0
		# Iterate over each generation and plot the segment separately, so
		# the lines stay disconnected across divisions.
		for start_idx, end_idx in zip(
				start_generation_indices, end_generation_indices):
			# end_idx + 1 to include the last point of the generation
			gen_time = time[start_idx:end_idx + 1]
			gen_counts = interest_counts[start_idx:end_idx + 1]
			if len(gen_time) < 2:
				gen_number += 1
				continue
			if x_axis == 'generation':
				duration = gen_time[-1] - gen_time[0]
				x = gen_number + (gen_time - gen_time[0]) / duration
			else:
				x = (gen_time - time[0]) / 60.
			ax.plot(x, gen_counts, color=COLOR_LINE, linewidth=6)
			if SHADE_ZERO:
				self._shade_zero_runs(ax, x, gen_counts)
			gen_number += 1

		ax.set_ylabel('%s counts' % molecule_type, fontsize=30)
		ax.set_title(name, fontsize=30)
		ax.tick_params(axis='x', labelsize=30)
		ax.tick_params(axis='y', labelsize=30)
		ax.spines['right'].set_visible(False)
		ax.spines['top'].set_visible(False)

		if x_axis == 'generation':
			ax.set_xlabel('Generation number', fontsize=30)
			max_gen = len(start_generation_indices)
			# A tick per generation collides at this font size once the window
			# is more than a handful of generations wide, so thin them to at
			# most MAX_GEN_XTICKS. Unit width still means one generation.
			step = max(1, -(-(max_gen + 1) // MAX_GEN_XTICKS))
			ax.set_xticks(range(0, max_gen + 1, step))
			# Set limit from 0 to the total number of generations
			ax.set_xlim(0, max_gen)
		else:
			ax.set_xlabel('Time (min)', fontsize=30)
			# Minutes on a MINUTES axis: this is the correct form of the
			# line removed from the generation axis above, not a regression.
			for end_idx in end_generation_indices[:-1]:
				ax.axvline((time[end_idx] - time[0]) / 60.,
					color=sc.GRID, linewidth=2, zorder=0)

	def _write_trace_tsv(self, seed_dir, names, monomer_counts, cistron_counts,
			time, cell_paths, start_generation_indices, end_generation_indices):
		"""Dump the plotted traces, so every figure can be redrawn locally
		without simOut.

		One row per timestep: the absolute generation number, absolute time in
		seconds, minutes rebased to the first plotted generation, the
		within-generation fraction (the generation axis's x, minus the integer
		part), then a <gene>_monomer column per gene followed by a <gene>_mRNA
		column per gene, in both cases in panel order.
		"""
		os.makedirs(seed_dir, exist_ok=True)
		path = os.path.join(seed_dir, 'traces.tsv')
		n_rows = len(time)
		generation = np.full(n_rows, -1, dtype=int)
		gen_fraction = np.zeros(n_rows)
		for cell_path, start_idx, end_idx in zip(
				cell_paths, start_generation_indices, end_generation_indices):
			generation[start_idx:end_idx + 1] = sc.parse_cell_id(cell_path)[1]
			span = time[end_idx] - time[start_idx]
			if span > 0:
				gen_fraction[start_idx:end_idx + 1] = (
					time[start_idx:end_idx + 1] - time[start_idx]) / span

		t0 = time[0]
		with open(path, 'w') as f:
			writer = csv.writer(f, delimiter='\t')
			writer.writerow(
				['generation', 'time_s', 'time_min', 'gen_fraction']
				+ ['%s_monomer' % n for n in names]
				+ ['%s_mRNA' % n for n in names])
			for r in range(n_rows):
				writer.writerow([
					generation[r],
					'%.3f' % time[r],
					'%.5f' % ((time[r] - t0) / 60.),
					'%.6f' % gen_fraction[r],
					] + [int(v) for v in monomer_counts[r]]
					+ [int(v) for v in cistron_counts[r]])
		print('  wrote %s' % path)


if __name__ == '__main__':
	Plot().cli()
