"""
Pseudo sampling cells by taking 10k timepoints divided by the number of seeds 
avaialble in the sims. For each side takes (seed number)/10000 time points per seed 
where each snapshot takes completed mRNA counts and protein monomer counts. Also 
records seed number, generation, and time of initiation and division per cell to 
calculate cell age downstream. Ignores the first 8 generation for initiation effects 
and uses only strictly successful seeds 


  <script_name>_mrna.tsv       seed, generation, time_step, cell_birth_time,
                        cell_division_time, then one column per gene holding
                        RNACounts/full_mRNA_cistron_counts (completed
                        transcripts present at that timepoint).

  <script_name>_monomers.tsv   the same five leading columns, then one column per
                        monomer holding MonomerCounts/monomerCounts.

  <script_name>_cell_state.tsv  the same five leading columns, then per-timepoint
                        cell_mass_fg, dry_mass_fg (Mass/cellMass, dryMass),
                        cell_volume_fL (Mass/cellVolume), active/inactive/total
                        ribosomes and active/inactive/total RNAP. Active counts
                        come from UniqueMoleculeCounts; inactive ribosomes are
                        min(30S, 50S) and inactive RNAP is full_RNAP from
                        BulkMolecules.

  <script_name>_gene_copy_number.tsv  the same five leading columns, then one
                        column per gene (same order as _mrna.tsv) holding
                        RnaSynthProb/gene_copy_number. Copy number varies over
                        time: it doubles when a replication fork passes the
                        gene and is split at division.

  <script_name>_gene_translation.tsv  static, one row per gene (same order as
                        _mrna.tsv): gene_id, monomer_id, te_raw, te_was_imputed,
                        te_fit, te_adjusted, te_normalized. Translation
                        efficiency (TE) is the model's stand-in for RBS
                        strength (there is no separate RBS parameter); ribosome
                        initiation probability is proportional to
                        mRNA count x TE. TE is set by ParCa and does not change
                        over time, generations or seeds. te_raw is Li et al.
                        2014 (flat/translation_efficiency.tsv), empty when NA;
                        imputed genes get the mean of the known values. te_fit
                        is sim_data.process.translation.
                        translation_efficiencies_by_monomer after the ParCa
                        adjustments (te_adjusted marks genes ParCa changed);
                        te_normalized = te_fit / sum over ALL monomers, the
                        weight the sim actually uses.

  <script_name>_run_metadata.json

cell_birth_time is Main/time[0] of the containing cell (its true initial
state) and cell_division_time is Main/time[-1], so
cell_division_time - cell_birth_time equals the doubling time All times are in seconds. 
Sampled timesteps never include a cell's row 0 (tables are stacked 
with remove_first=True), so cell_birth_time < time_step <= cell_division_time.
"""

import csv
import os
import pickle

import numpy as np

from models.ecoli.analysis import cohortAnalysisPlot
from models.ecoli.analysis.cohort import subgen_helper_functions as sc
from models.ecoli.analysis.cohort.subgen_subsample_mrna_protein_10k import (
	_sampled_rows, BATCH_SIZE)
from reconstruction.ecoli.knowledge_base_raw import FLAT_DIR
from reconstruction.spreadsheets import read_tsv
from wholecell.analysis.analysis_tools import (
	read_stacked_bulk_molecules, read_stacked_columns)
from wholecell.io.tablereader import TableReader

IGNORE_FIRST_N_GENS = sc.IGNORE_FIRST_N_GENS
SEED_RANGE = sc.SEED_RANGE
TIMEPOINTS_TO_SAMPLE = sc.TIMEPOINTS_TO_SAMPLE
NUMPY_SEED = 0

META_COLS = [
	'seed', 'generation', 'time_step', 'cell_birth_time', 'cell_division_time']


CELL_STATE_COLS = [
	'cell_mass_fg', 'dry_mass_fg', 'cell_volume_fL',
	'active_ribosomes', 'inactive_ribosomes', 'total_ribosomes',
	'active_RNAP', 'inactive_RNAP', 'total_RNAP']
# Columns of CELL_STATE_COLS written as floats; the rest are integer counts.
CELL_STATE_FLOAT_COLS = 3


def _write_table(path, id_cols, meta, counts, n_float_cols=0):
	"""Write the five metadata columns followed by value columns.

	The first `n_float_cols` value columns are written as floats; the rest are
	rounded to integers.
	"""
	print('Writing %s' % path)
	floats = counts[:, :n_float_cols]
	ints = np.rint(counts[:, n_float_cols:]).astype(np.int64)
	with open(path, 'w', newline='') as f:
		writer = csv.writer(f, delimiter='\t', lineterminator='\n')
		writer.writerow(META_COLS + list(id_cols))
		for i in range(counts.shape[0]):
			writer.writerow(
				[row[i] for row in meta] + floats[i].tolist()
				+ ints[i].tolist())


TE_RAW_FILE = os.path.join(FLAT_DIR, 'translation_efficiency.tsv')
GENE_TRANSLATION_COLS = [
	'gene_id', 'monomer_id', 'te_raw', 'te_was_imputed', 'te_fit',
	'te_adjusted', 'te_normalized']


def _write_gene_translation(path, sim_data, gene_ids, monomer_ids):
	"""Write the static per-gene translation efficiency table.

	te_raw mirrors Translation._build_translation_efficiency: Li et al. values
	that are floats count as known; the rest are imputed with the mean of the
	known values over all monomers. te_adjusted flags genes whose fitted TE
	differs from that pre-ParCa value (translation_efficiencies_adjustments or
	balanced_translation_efficiencies in fit_sim_data_1.py).
	"""
	print('Writing %s' % path)
	translation = sim_data.process.translation
	all_te_fit = np.asarray(
		translation.translation_efficiencies_by_monomer, dtype=float)
	all_monomer_ids = translation.monomer_data['id']
	monomer_id_to_index = {m: i for i, m in enumerate(all_monomer_ids)}

	gene_id_to_raw_te = {
		row['geneId']: row['translationEfficiency']
		for row in read_tsv(TE_RAW_FILE)
		if isinstance(row['translationEfficiency'], float)}

	# Imputation mean over all monomers, as in the reconstruction.
	cistron_id_to_gene_id = {
		c['id']: c['gene_id']
		for c in sim_data.process.transcription.cistron_data}
	all_raw = np.array([
		gene_id_to_raw_te.get(cistron_id_to_gene_id[c], np.nan)
		for c in translation.monomer_data['cistron_id']])
	impute_value = np.nanmean(all_raw)
	te_total = all_te_fit.sum()

	with open(path, 'w', newline='') as f:
		writer = csv.writer(f, delimiter='\t', lineterminator='\n')
		writer.writerow(GENE_TRANSLATION_COLS)
		for gene_id, monomer_id in zip(gene_ids, monomer_ids):
			te_fit = all_te_fit[monomer_id_to_index[monomer_id]]
			te_raw = gene_id_to_raw_te.get(gene_id)
			imputed = te_raw is None
			pre_fit = impute_value if imputed else te_raw
			writer.writerow([
				gene_id, monomer_id, '' if imputed else te_raw, imputed,
				te_fit, not np.isclose(te_fit, pre_fit), te_fit / te_total])


def _sampled_bulk_rows(cell_paths, mol_ids, row_indices, offsets):
	"""Bulk-molecule analogue of _sampled_rows.

	Reads only `mol_ids` from BulkMolecules (via readColumn indices), one
	BATCH_SIZE block at a time, at just the sampled rows. Returns
	(len(row_indices), len(mol_ids)).
	"""
	out = np.empty((len(row_indices), len(mol_ids)))
	for b in range(0, len(cell_paths), BATCH_SIZE):
		batch = cell_paths[b:b + BATCH_SIZE]
		row_start = offsets[b]
		row_end = offsets[b + len(batch)]
		mask = (row_indices >= row_start) & (row_indices < row_end)
		if not mask.any():
			continue
		local_idx = row_indices[mask] - row_start
		(block,) = read_stacked_bulk_molecules(
			batch, (list(mol_ids),), remove_first=True)
		out[mask] = block.reshape(-1, len(mol_ids))[local_idx]
	return out


class Plot(cohortAnalysisPlot.CohortAnalysisPlot):
	def do_plot(self, variantDir, plotOutDir, plotOutFileName, simDataFile,
			validationDataFile, metadata):
		with open(simDataFile, 'rb') as f:
			sim_data = pickle.load(f)
		if self.ap.n_generation <= IGNORE_FIRST_N_GENS:
			print('Skipping analysis - not enough generations run.')
			return
		cell_paths = self.ap.get_cells(
			generation=np.arange(IGNORE_FIRST_N_GENS, self.ap.n_generation),
			seed=SEED_RANGE, only_successful=True)
		if len(cell_paths) == 0:
			print('No cells found. Skipping.')
			return

		# Strict-successful seeds
		success = sc.compute_seed_success(self.ap, self.ap.n_generation)
		seed_range_set = set(SEED_RANGE.tolist())
		seeds_to_sample = sorted(
			s for s in success['successful_seeds'] if s in seed_range_set)
		if not seeds_to_sample:
			print('No successful seeds found. Skipping.')
			return
		sample_per_seed = sc.sample_per_seed(len(seeds_to_sample))
		print('Sampling %d timepoints from each of %d successful seeds '
			'(target %d total).'
			% (sample_per_seed, len(seeds_to_sample), TIMEPOINTS_TO_SAMPLE))

		# Gene set: protein-coding mRNA cistrons, in cistron order.
		cistron_data = sim_data.process.transcription.cistron_data
		cistron_id_to_protein_id = {
			protein['cistron_id']: protein['id']
			for protein in sim_data.process.translation.monomer_data
			}
		mRNA_cistron_ids = [
			cistron_id for cistron_id in cistron_data['id']
			if cistron_id in cistron_id_to_protein_id]
		cistron_id_to_gene_id = {
			cistron['id']: cistron['gene_id'] for cistron in cistron_data}
		gene_ids = [cistron_id_to_gene_id[c] for c in mRNA_cistron_ids]
		monomer_ids = [cistron_id_to_protein_id[c] for c in mRNA_cistron_ids]
		n_genes = len(gene_ids)

		# Static per-gene translation efficiency (no RNG use, so sampling is
		# unaffected).
		_write_gene_translation(
			os.path.join(plotOutDir, plotOutFileName + '_gene_translation.tsv'),
			sim_data, gene_ids, monomer_ids)

		# Subcolumn indices into the RNACounts and MonomerCounts tables.
		RNA_reader = TableReader(
			os.path.join(cell_paths[0], 'simOut', 'RNACounts'))
		mRNA_ids_counts_table = RNA_reader.readAttribute('mRNA_cistron_ids')
		RNA_reader.close()
		mRNA_cistron_id_to_index = {
			cistron_id: i for i, cistron_id in enumerate(mRNA_ids_counts_table)}
		mRNA_cistron_indices = np.array([
			mRNA_cistron_id_to_index[c] for c in mRNA_cistron_ids])

		monomer_reader = TableReader(
			os.path.join(cell_paths[0], 'simOut', 'MonomerCounts'))
		monomer_ids_counts_table = monomer_reader.readAttribute('monomerIds')
		monomer_reader.close()
		monomer_id_to_index = {
			monomer_id: i for i, monomer_id in enumerate(monomer_ids_counts_table)}
		monomer_indexes = np.array([
			monomer_id_to_index[m] for m in monomer_ids])

		# Active ribosome / RNAP subcolumns of UniqueMoleculeCounts.
		unique_reader = TableReader(
			os.path.join(cell_paths[0], 'simOut', 'UniqueMoleculeCounts'))
		unique_molecule_ids = unique_reader.readAttribute('uniqueMoleculeIds')
		unique_reader.close()
		unique_indices = np.array([
			unique_molecule_ids.index('active_ribosome'),
			unique_molecule_ids.index('active_RNAP')])

		# Inactive machinery in BulkMolecules: 30S, 50S, free RNAP holoenzyme.
		bulk_ids = [
			sim_data.molecule_ids.s30_full_complex,
			sim_data.molecule_ids.s50_full_complex,
			sim_data.molecule_ids.full_RNAP]

		# Gene copy number subcolumns, aligned to the mRNA gene order.
		ok, copy_number_indices = sc.cistron_index_map(
			cell_paths[0], 'RnaSynthProb', mRNA_cistron_ids)
		if not ok:
			raise RuntimeError(
				'Could not align RnaSynthProb/gene_copy_number to mRNA cistrons.')

		total_seed_ids = []
		total_generation_ids = []
		total_time_steps = []
		total_birth_times = []
		total_division_times = []
		mrna_blocks = []
		monomer_blocks = []
		cell_state_blocks = []
		copy_number_blocks = []

		# Seed the RNG once (not per seed) so each seed draws independently.
		# Keep this exactly where subgen_subsample_mrna_protein_10k.py has it,
		# with subsample_seed_timepoints as the only RNG consumer, so the
		# sampled timepoints match that script's.
		np.random.seed(NUMPY_SEED)
		for seed in SEED_RANGE:
			cell_paths_per_seed = self.ap.get_cells(
				generation=np.arange(IGNORE_FIRST_N_GENS, self.ap.n_generation),
				seed=[seed], only_successful=True)
			if seed not in success['successful_seeds']:
				continue
			if len(cell_paths_per_seed) == 0:
				continue

			sample = sc.subsample_seed_timepoints(
				cell_paths_per_seed, sample_per_seed)
			if sample is None:
				continue
			random_time_indices = sample['time_indices']
			gen_index = sample['gen_index']

			generation_ids = np.array([
				sc.parse_cell_id(cp)[1] for cp in cell_paths_per_seed
				])[gen_index]

			# True birth (row 0) and division (last row) of each cell; no
			# remove_first, since row 0 IS the birth state.
			birth_times = read_stacked_columns(
				cell_paths_per_seed, 'Main', 'time',
				fun=lambda x: x[0]).flatten()
			division_times = read_stacked_columns(
				cell_paths_per_seed, 'Main', 'time',
				fun=lambda x: x[-1]).flatten()

			# Per-cell row counts (remove_first) map global sampled indices
			# back into per-batch reads of the heavy tables.
			per_cell_rows = read_stacked_columns(
				cell_paths_per_seed, 'Main', 'time', remove_first=True,
				fun=lambda x: len(x)).flatten().astype(int)
			cell_row_offsets = np.concatenate([[0], np.cumsum(per_cell_rows)])

			full_mRNA_counts = _sampled_rows(
				cell_paths_per_seed, 'RNACounts', 'full_mRNA_cistron_counts',
				random_time_indices, cell_row_offsets, n_genes,
				mRNA_cistron_indices)
			monomer_counts = _sampled_rows(
				cell_paths_per_seed, 'MonomerCounts', 'monomerCounts',
				random_time_indices, cell_row_offsets, n_genes,
				monomer_indexes)

			mass_cols = [
				_sampled_rows(
					cell_paths_per_seed, 'Mass', col, random_time_indices,
					cell_row_offsets, 1)
				for col in ('cellMass', 'dryMass', 'cellVolume')]
			active = _sampled_rows(
				cell_paths_per_seed, 'UniqueMoleculeCounts',
				'uniqueMoleculeCounts', random_time_indices, cell_row_offsets,
				2, unique_indices)
			bulk = _sampled_bulk_rows(
				cell_paths_per_seed, bulk_ids, random_time_indices,
				cell_row_offsets)
			active_ribosomes = active[:, 0]
			active_rnap = active[:, 1]
			inactive_ribosomes = bulk[:, :2].min(axis=1)
			inactive_rnap = bulk[:, 2]
			cell_state_blocks.append(np.column_stack(
				mass_cols + [
					active_ribosomes, inactive_ribosomes,
					active_ribosomes + inactive_ribosomes,
					active_rnap, inactive_rnap, active_rnap + inactive_rnap]))
			copy_number_blocks.append(_sampled_rows(
				cell_paths_per_seed, 'RnaSynthProb', 'gene_copy_number',
				random_time_indices, cell_row_offsets, n_genes,
				copy_number_indices))

			n = len(random_time_indices)
			total_seed_ids.extend([int(seed)] * n)
			total_generation_ids.extend(generation_ids.tolist())
			total_time_steps.extend(sample['time_steps'].tolist())
			total_birth_times.extend(birth_times[gen_index].tolist())
			total_division_times.extend(division_times[gen_index].tolist())
			mrna_blocks.append(full_mRNA_counts)
			monomer_blocks.append(monomer_counts)

		if not mrna_blocks:
			print('No timepoints sampled. Skipping.')
			return

		meta = [total_seed_ids, total_generation_ids, total_time_steps,
			total_birth_times, total_division_times]
		_write_table(
			os.path.join(plotOutDir, plotOutFileName + '_mrna.tsv'),
			gene_ids, meta, np.vstack(mrna_blocks))
		_write_table(
			os.path.join(plotOutDir, plotOutFileName + '_monomers.tsv'),
			monomer_ids, meta, np.vstack(monomer_blocks))
		_write_table(
			os.path.join(plotOutDir, plotOutFileName + '_cell_state.tsv'),
			CELL_STATE_COLS, meta, np.vstack(cell_state_blocks),
			n_float_cols=CELL_STATE_FLOAT_COLS)
		_write_table(
			os.path.join(plotOutDir, plotOutFileName + '_gene_copy_number.tsv'),
			gene_ids, meta, np.vstack(copy_number_blocks))

		n_rows = len(total_time_steps)
		sim_metadata_path, sim_metadata = sc.load_sim_metadata(variantDir)
		sc.write_run_metadata(
			os.path.join(plotOutDir, plotOutFileName + '_run_metadata.json'),
			script=os.path.basename(__file__),
			parameters={
				'ignore_first_n_gens': IGNORE_FIRST_N_GENS,
				'max_doubling_min': sc.MAX_DOUBLING_MIN,
				'timepoints_to_sample': TIMEPOINTS_TO_SAMPLE,
				'sample_per_seed': sample_per_seed,
				'batch_size': BATCH_SIZE,
				'numpy_seed': NUMPY_SEED,
				'mrna_column': 'RNACounts/full_mRNA_cistron_counts',
				'monomer_column': 'MonomerCounts/monomerCounts',
				'cell_birth_time': 'Main/time[0]',
				'cell_division_time': 'Main/time[-1]',
				'cell_mass_column': 'Mass/cellMass (fg)',
				'dry_mass_column': 'Mass/dryMass (fg)',
				'cell_volume_column': 'Mass/cellVolume (fL)',
				'active_ribosome_column':
					'UniqueMoleculeCounts/uniqueMoleculeCounts[active_ribosome]',
				'active_rnap_column':
					'UniqueMoleculeCounts/uniqueMoleculeCounts[active_RNAP]',
				'inactive_ribosome_bulk_ids': bulk_ids[:2],
				'inactive_ribosome_rule': 'min(30S, 50S)',
				'inactive_rnap_bulk_id': bulk_ids[2],
				'gene_copy_number_column': 'RnaSynthProb/gene_copy_number',
				'translation_efficiency_source': 'sim_data.process.translation'
					'.translation_efficiencies_by_monomer',
				'translation_efficiency_raw_file':
					'reconstruction/ecoli/flat/translation_efficiency.tsv',
				},
			sim_metadata_path=sim_metadata_path,
			sim_metadata=sim_metadata,
			extra={
				'seeds': {
					'n_successful': len(seeds_to_sample),
					'successful_seeds': seeds_to_sample,
					},
				'timepoints': {'n_sampled': n_rows},
				'genes': {'n_genes': n_genes},
				})


if __name__ == '__main__':
	Plot().cli()
