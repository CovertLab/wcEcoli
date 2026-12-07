import os

from fireworks import FiretaskBase, explicit_serialize

from . import InitRawDataTask
from . import InitRawValidationDataTask
from . import InitValidationDataTask
from . import FitSimDataTask

from wholecell.utils import constants
from wholecell.utils import filepath as fp
from wholecell.sim.simulation import DEFAULT_SIMULATION_KWARGS


@explicit_serialize
class ParcaTask(FiretaskBase):
	"""A complete Parameter Calculator Firetask. It makes its output directory
	and writes everything into it, to fit into a cloud workflow.
	"""

	_fw_name = 'ParcaTask'
	required_params = [
		'output_directory',  # e.g. 'out/manual/kb'
		'ribosome_fitting',
		'rnapoly_fitting']
	optional_params = [
		'operons',
		'new_genes',
		'protein_degradation_combo',
		'basal_rnaseq',
		'basal_doubling_time',
		'tf_conditions_at_basal_dt',
		'ppgpp_fit_two_point',
		'load_intermediate',
		'save_intermediates',
		'intermediates_directory',
		'cpus',
		'debug',
		'variable_elongation_transcription',
		'variable_elongation_translation',
		'remove_rrna_operons',
		'remove_rrff',
		'stable_rrna',
		'trna_charging_fitting',
		'tf_conditions_no_ribosome_fitting',
		'tf_inactive_no_fc_when_unbound',
		]

	def _get_default(self, key):
		return self.get(key, DEFAULT_SIMULATION_KWARGS[key])

	def run_task(self, fw_spec):
		kb_directory = fp.makedirs(self['output_directory'])
		raw_data_file = os.path.join(kb_directory, constants.SERIALIZED_RAW_DATA)
		sim_data_file = os.path.join(
			kb_directory, constants.SERIALIZED_SIM_DATA_FILENAME)
		metrics_data_file = os.path.join(
			kb_directory, constants.SERIALIZED_METRICS_DATA_FILENAME)
		raw_validation_data_file = os.path.join(
			kb_directory, constants.SERIALIZED_RAW_VALIDATION_DATA)
		validation_data_file = os.path.join(
			kb_directory, constants.SERIALIZED_VALIDATION_DATA)
		intermediates_dir = self.get('intermediates_directory') or kb_directory

		tasks = [
			InitRawDataTask(
				operons=self.get('operons'),
				new_genes=self.get('new_genes'),
				protein_degradation_combo=self.get('protein_degradation_combo'),
				remove_rrna_operons=self.get('remove_rrna_operons', False),
				remove_rrff=self.get('remove_rrff', False),
				stable_rrna=self.get('stable_rrna', False),
				basal_rnaseq=self.get('basal_rnaseq'),
				basal_doubling_time=self.get('basal_doubling_time'),
				tf_conditions_at_basal_dt=self.get('tf_conditions_at_basal_dt', True),
				ppgpp_fit_two_point=self.get('ppgpp_fit_two_point', True),
				output=raw_data_file),

			FitSimDataTask(
				input_data=raw_data_file,
				output_data=sim_data_file,
				output_metrics_data=metrics_data_file,
				cached=False,
				load_intermediate=self.get('load_intermediate', None),
				save_intermediates=self.get('save_intermediates', False),
				intermediates_directory=intermediates_dir,
				cpus=self.get('cpus', 1),
				debug=self.get('debug', False),
				variable_elongation_transcription=self._get_default('variable_elongation_transcription'),
				variable_elongation_translation=self._get_default('variable_elongation_translation'),
				disable_ribosome_capacity_fitting=not self['ribosome_fitting'],
				disable_rnapoly_capacity_fitting=not self['rnapoly_fitting'],
				trna_charging_fitting=self.get('trna_charging_fitting', True),
				tf_conditions_no_ribosome_fitting=self.get('tf_conditions_no_ribosome_fitting', True),
				tf_inactive_no_fc_when_unbound=self.get('tf_inactive_no_fc_when_unbound', True)),

			InitRawValidationDataTask(
				output=raw_validation_data_file),

			InitValidationDataTask(
				validation_data_input=raw_validation_data_file,
				knowledge_base_raw=raw_data_file,
				output_data=validation_data_file),
			]
		for task in tasks:
			task.run_task(fw_spec)

		print(f'Wrote: {kb_directory}')
