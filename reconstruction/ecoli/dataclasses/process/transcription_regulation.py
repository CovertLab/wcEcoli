"""
SimulationData for transcription regulation

"""

from typing import Union

import numpy as np
from scipy import sparse


## TF effects for TUs with alpha=0 under ppGpp regulation
# With ppGpp regulation active, each TF effect is used relative to the TU's
# TF-independent recruitment alpha (delta/alpha). Where the promoter fit
# resulted in setting alpha=0, that division was replaced by 1 (to avoid
# dividing by zero), so the effect became a negligible fraction of the TU's
# synthesis and its TF regulation was lost at runtime. If True, TUs with
# alpha=0 instead use effects relative to s=sum(delta * P_bound) in basal,
# their TF-driven recruitment in basal:
#     prob = curve * sum((delta / s) * bound)
# which equals the measured basal at basal occupancies. TUs with alpha > 0
# are unchanged. The sim reads the value stored in
# sim_data, so kbs built before this change behave as before.
USE_RATIO_FORM_FOR_ZERO_ALPHA = True

# A TU with alpha = 0 uses the ratio form only if its basal TF term s is above
# this fraction of the sum of its absolute TF effects. Below it
# (including s <= 0), the TU keeps its current behavior, since dividing by a
# near-zero s would amplify TF binding without bound (and this value was just
# chosen to be an arbitrarily small number):
RATIO_FORM_MIN_BASAL_FRACTION = 1e-3


class TranscriptionRegulation(object):
	"""
	SimulationData for transcription regulation
	"""
	def __init__(self, raw_data, sim_data):
		# Build lookups
		self._build_lookups(raw_data)

		# Store list of transcription factor IDs
		self.tf_ids = list(sorted(sim_data.tf_to_active_inactive_conditions.keys()))

		# Record whether TUs with alpha=0 use ratio-form TF effects with ppGpp
		# regulation (see USE_RATIO_FORM_FOR_ZERO_ALPHA):
		self.ratio_form_for_zero_alpha = USE_RATIO_FORM_FOR_ZERO_ALPHA

		# Build dictionary mapping RNA targets to its regulators
		self.target_tf = {}

		for tf in sorted(sim_data.tf_to_fold_change):
			targets = sim_data.tf_to_fold_change[tf]
			targetsToRemove = []

			for target in targets:
				if target not in self.target_tf:
					self.target_tf[target] = []

				self.target_tf[target].append(tf)

			for targetToRemove in targetsToRemove:
				sim_data.tf_to_fold_change[tf].pop(targetToRemove)

		# Build dictionaries mapping transcription factors to their bound form,
		# and to their regulating type
		self.active_to_bound = {
			x["active TF"]: x["metabolite bound form"]
			for x in raw_data.tf_one_component_bound}
		self.tf_to_tf_type = {
			x["active TF"]: x["TF type"]
			for x in raw_data.condition.tf_condition}
		self.tf_to_gene_id = {
			x["active TF"]: x["TF"]
			for x in raw_data.condition.tf_condition}

		# Values set after promoter fitting in parca with calculateRnapRecruitment()
		self.basal_prob = None
		self.delta_prob = None

	def p_promoter_bound_tf(self, tfActive, tfInactive):
		"""
		Computes probability of a transcription factor binding promoter.
		"""
		return float(tfActive) / (float(tfActive) + float(tfInactive))

	def p_promoter_bound_SKd(self, signal, Kd, power):
		"""
		Computes probability of a one-component transcription factor binding
		promoter.
		"""
		return float(signal)**power / (float(signal)**power + float(Kd)**power)

	def get_delta_prob_matrix(self, dense=False, ppgpp=False) -> Union[sparse.csr_matrix, np.ndarray]:
		"""
		Returns the delta probability matrix mapping the promoter binding effect
		of each TF to each gene.

		Args:
			dense: If True, returns a dense matrix, otherwise csr sparse
			ppgpp: If True, normalizes delta probabilities to be on the same
				scale as ppGpp normalized probabilities since delta_prob is
				calculated based on basal_prob which is not normalized to 1

		Returns:
			delta_prob: matrix of probabilities changes expected with a TF
				binding to a promoter for each gene (n genes, m TFs)
		"""

		ppgpp_scaling = self.basal_prob[self.delta_prob['deltaI']]
		ppgpp_scaling[ppgpp_scaling == 0] = 1
		scaling_factor = ppgpp_scaling if ppgpp else 1.
		delta_prob = sparse.csr_matrix(
			(self.delta_prob['deltaV'] / scaling_factor,
			(self.delta_prob['deltaI'], self.delta_prob['deltaJ'])),
			shape=self.delta_prob['shape'])

		if dense:
			delta_prob = delta_prob.toarray()

		return delta_prob

	def get_ppgpp_tf_terms(self, p_promoter_bound_basal, expressed_in_basal, dense=False):
		"""
		Returns the terms used to apply TF effects to the ppGpp-regulated
		synthesis probability (curve) of each TU:
			prob = curve * (base_weight + sum(delta_matrix * bound))

		Without ratio_form_for_zero_alpha, base_weight is 1 for every TU and
		delta_matrix is get_delta_prob_matrix(ppgpp=True), as before. With
		it, TUs with alpha=0 whose basal TF term s = sum(delta * P_basal)
		is defined (see RATIO_FORM_MIN_BASAL_FRACTION) get base_weight 0
		and effects delta/s, so their TF regulation is kept. TUs with
		alpha > 0 are unchanged.

		Args:
			p_promoter_bound_basal: promoter-bound probability of each TF
				in the basal condition, ordered as tf_ids
			expressed_in_basal: bool mask of TUs with measured basal
				expression > 0. TUs without it have a ppGpp curve of 0 and
				keep using delta prob as an absolute probability, so they
				never use the ratio form.
			dense: If True, returns a dense delta_matrix

		Returns:
			base_weight: weight of the curve term for each TU
			delta_matrix: TF effects for each TU (n TUs, m TFs)
			ratio_tus: mask of TUs that use the ratio form
		"""

		n_tus = self.delta_prob['shape'][0]
		base_weight = np.ones(n_tus)
		ratio_tus = np.zeros(n_tus, dtype=bool)

		# Note: a ratio-form TU (alpha = 0) has expression wholly proportional
		# to its TFs' occupancy: with no activator bound it makes nothing, so a
		# knockout of a single activating TF silences the TU. This is harmless
		# for genes whose products are not functionally used in the sim, but if
		# such a gene gains a function (it becomes a catalyst, enters a complex
		# used by a process, or joins tRNA charging, the amino acid supply law,
		# ppGpp metabolism or RNA degradation), check whether its TU is in
		# ratio_tus with a single activator. If so, its TF entry may need
		# removing (see fold_changes_removed.tsv, entries noting TF-independent
		# recruitment (alpha) set to zero), or the regulation law needs to
		# change. Otherwise, a KO of the TF might incorrectly affect genes
		# regulated by the TF (or if a TF's active form runs low, as Lrp-Leu can
		# when there isn't enough Leu to bind, the genes some TFs regulate could
		# lose the entirety of their activation since they are solely reliant on
		# their TF):
		if getattr(self, 'ratio_form_for_zero_alpha', False):
			raw = sparse.csr_matrix(
				(self.delta_prob['deltaV'],
				(self.delta_prob['deltaI'], self.delta_prob['deltaJ'])),
				shape=self.delta_prob['shape'])
			s = raw @ np.asarray(p_promoter_bound_basal, dtype=float)
			abs_sum = np.asarray(abs(raw).sum(axis=1)).ravel()
			ratio_tus = ((self.basal_prob == 0) & (abs_sum > 0)
				& (s > RATIO_FORM_MIN_BASAL_FRACTION * abs_sum)
				& np.asarray(expressed_in_basal, dtype=bool))

			scale = self.basal_prob.copy()
			scale[scale == 0] = 1
			scale[ratio_tus] = s[ratio_tus]
			delta_matrix = sparse.csr_matrix(
				(self.delta_prob['deltaV'] / scale[self.delta_prob['deltaI']],
				(self.delta_prob['deltaI'], self.delta_prob['deltaJ'])),
				shape=self.delta_prob['shape'])
			base_weight[ratio_tus] = 0
		else:
			delta_matrix = self.get_delta_prob_matrix(ppgpp=True)

		if dense:
			delta_matrix = delta_matrix.toarray()

		return base_weight, delta_matrix, ratio_tus

	def _build_lookups(self, raw_data):
		"""
		Builds dictionaries for mapping transcription factor abbreviations to
		their RNA IDs, and to their active form.
		"""
		gene_id_to_cistron_id = {x['id']: x['rna_ids'][0] for x in raw_data.genes}

		self.abbr_to_rna_id = {}
		for lookupInfo in raw_data.transcription_factors:
			if len(lookupInfo["geneId"]) == 0 or lookupInfo["geneId"] not in gene_id_to_cistron_id:
				continue
			self.abbr_to_rna_id[lookupInfo["TF"]] = gene_id_to_cistron_id[lookupInfo["geneId"]]

		self.abbr_to_active_id = {
			x["TF"]: x["activeId"].split(", ")
			for x in raw_data.transcription_factors
			if len(x["activeId"]) > 0}
