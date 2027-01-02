import importlib


variants = [
	'aa_synthesis_ko',
	'aa_synthesis_ko_shift',
	'aa_synthesis_sensitivity',
	'aa_uptake_sensitivity',
	'add_one_aa',
	'add_one_aa_shift',
	'condition',
	'gene_knockout',
	'keff_april_replication',
	'keff_estimate_scale',
	'keff_max_essential',
	'keff_max_essential_focused',
	'keff_v2_estimator_sweep',
	'mene_params',
	'metabolism_kinetic_objective_weight',
	'metabolism_secretion_penalty',
	'new_gene_burden_ladder',
	'new_gene_burden_ladder_frozen',
	'new_gene_burden_ladder_rich',
	'new_gene_design_list',
	'new_gene_internal_shift',
	'new_gene_internal_shift_with_keff',
	'new_gene_phased_internal_shift',
	'new_gene_saturated_rxn_test',
	'new_gene_trl_eff_sweep',
	'new_gene_trl_eff_v2_estimator_sweep',
	'new_gene_trl_eff_v2_keff_multiplier_sweep',
	'param_sensitivity',
	'ppgpp_conc',
	'ppgpp_limitations',
	'ppgpp_limitations_ribosome',
	'remove_aa_inhibition',
	'remove_aas_shift',
	'remove_one_aa',
	'remove_one_aa_shift',
	'rrna_operon_knockout',
	'rrna_location',
	'rrna_orientation',
	'tf_activity',
	'time_step',
	'timelines',
	'wildtype',
	]

def get_function(variant):
	module = importlib.import_module(f'models.ecoli.sim.variants.{variant}')
	return getattr(module, variant)

nameToFunctionMapping = {v: get_function(v) for v in variants}

# Support the old names for compatibility with existing shell scripts.
nameToFunctionMapping.update({
	'geneKnockout': get_function('gene_knockout'),
	'meneParams': get_function('mene_params'),
	'nutrientTimeSeries': get_function('timelines'),
	'tfActivity': get_function('tf_activity'),
	})
