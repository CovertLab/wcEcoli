"""
FBAResults

Records dynamics of FBA output.
"""

import numpy as np
from scipy.sparse import csr_matrix

import wholecell.listeners.listener
from reconstruction.ecoli.dataclasses.process.metabolism import REVERSE_TAG

def catalyst_flux_load(reaction_fluxes, catalysis_matrix, catalyst_counts):
	"""
	Flux attributed to each catalyst, summed over all the reactions it
	catalyzes. The FBA solves one flux per reaction, so when a reaction has
	several catalysts, its flux is split among them in proportion to their
	counts. This is a simplifying assumption, not a solved or measured
	quantity (it would only be exact if the isozymes had the same kcat and
	the same substrate saturation).

	Args:
		reaction_fluxes (np.ndarray[float]): flux of each catalyzed reaction,
			in the order of the catalysis matrix rows
		catalysis_matrix (scipy.sparse matrix): reactions x catalysts, 1 where
			the catalyst catalyzes the reaction
		catalyst_counts (np.ndarray[float]): count of each catalyst

	Returns:
		np.ndarray[float]: attributed flux per catalyst (same units as the
		fluxes); 0 for catalysts with no copies
	"""
	counts = np.asarray(catalyst_counts, dtype=float)
	totals = catalysis_matrix.dot(counts)
	with np.errstate(divide='ignore', invalid='ignore'):
		per_copy = np.where(totals > 0, np.asarray(reaction_fluxes, dtype=float) / totals, 0.)
	return counts * catalysis_matrix.T.dot(per_copy)


class FBAResults(wholecell.listeners.listener.Listener):
	""" FBAResults """

	_name = "FBAResults"

	# Constructor
	def __init__(self, *args, **kwargs):
		super(FBAResults, self).__init__(*args, **kwargs)


	# Construct object graph
	def initialize(self, sim, sim_data):
		super(FBAResults, self).initialize(sim, sim_data)

		# Read required values
		self.metabolism = sim.processes["Metabolism"].model
		self.media_id = sim.external_states['Environment'].current_media_id
		fba = self.metabolism.fba
		self.fba_reaction_ids = fba.getReactionIDs()
		self.base_reaction_ids = sim_data.process.metabolism.base_reaction_ids
		fba_reaction_ids_to_base_reaction_ids = sim_data.process.metabolism.reaction_id_to_base_reaction_id
		self.externalMoleculeIDs = fba.getExternalMoleculeIDs()
		self.outputMoleculeIDs = fba.getOutputMoleculeIDs()
		self.kineticTargetFluxNames = fba.getKineticTargetFluxNames()
		self.homeostaticTargetMolecules = fba.getHomeostaticTargetMolecules()

		self.objectiveValue = 0.0

		# exchange with environment
		self.all_external_exchange_molecules = sim_data.external_state.all_external_exchange_molecules
		self.conc_update_molecules = sim.processes["Metabolism"].conc_update_molecules

		# Get conversion matrix to compile individual fluxes in the FBA
		# solution to the fluxes of base reactions
		fba_reaction_id_to_index = {
			rxn_id: i for (i, rxn_id) in enumerate(self.fba_reaction_ids)
			}
		base_reaction_id_to_index = {
			rxn_id: i for (i, rxn_id) in enumerate(self.base_reaction_ids)
			}
		base_rxn_indexes = []
		fba_rxn_indexes = []
		v = []

		for fba_rxn_id in self.fba_reaction_ids:
			base_rxn_id = fba_reaction_ids_to_base_reaction_ids[fba_rxn_id]
			base_rxn_indexes.append(base_reaction_id_to_index[base_rxn_id])
			fba_rxn_indexes.append(fba_reaction_id_to_index[fba_rxn_id])
			if fba_rxn_id.endswith(REVERSE_TAG):
				v.append(-1)
			else:
				v.append(1)

		base_rxn_indexes = np.array(base_rxn_indexes)
		fba_rxn_indexes = np.array(fba_rxn_indexes)
		v = np.array(v)
		shape = (len(self.base_reaction_ids), len(self.fba_reaction_ids))

		self.reaction_mapping_matrix = csr_matrix(
			(v, (base_rxn_indexes, fba_rxn_indexes)),
			shape=shape)

		# Per-catalyst flux load: rows of the catalysis matrix
		# are reactions_with_catalyst; map them to positions in reactionFluxes
		self.catalyzed_reaction_indexes = np.array([
			fba_reaction_id_to_index[rxn_id]
			for rxn_id in self.metabolism.reactions_with_catalyst])

		# Shared enzyme budget (SHARE_ENZYME_CAPACITY in metabolism.py): these
		# columns exist only when it is on
		self.share_enzyme_capacity = getattr(self.metabolism, 'share_enzyme_capacity', False)
		self.enzyme_budget_ids = list(getattr(self.metabolism, 'enzyme_budget_ids', []))
		self.isozyme_flow_ids = ['{} by {}'.format(rxn, enzyme)
			for rxn, enzyme in getattr(self.metabolism, 'isozyme_flow_ids', [])]

		# Substrate limit for spontaneous reactions (SUBSTRATE_LIMIT in
		# metabolism.py): these columns exist only when it is on
		self.substrate_limit_reactions = list(
			getattr(self.metabolism, 'substrate_limit_reactions', []))

	# Allocate memory
	def allocate(self):
		super(FBAResults, self).allocate()

		self.reactionFluxes = np.zeros(len(self.fba_reaction_ids), np.float64)
		self.base_reaction_fluxes = np.zeros(len(self.base_reaction_ids), np.float64)
		self.externalExchangeFluxes = np.zeros(len(self.externalMoleculeIDs), np.float64)
		self.shadowPrices = np.zeros(len(self.outputMoleculeIDs), np.float64)
		self.reducedCosts = np.zeros(len(self.fba_reaction_ids), np.float64)
		self.homeostaticObjectiveValues = np.zeros(len(self.homeostaticTargetMolecules))
		self.kineticObjectiveValues = np.zeros(len(self.kineticTargetFluxNames))
		self.deltaMetabolites = np.zeros(len(self.metabolism.metaboliteNamesFromNutrients), np.float64)
		self.targetConcentrations = np.zeros(len(self.homeostaticTargetMolecules))

		# Args for metabolism functions
		self.conc_updates = np.zeros(len(self.conc_update_molecules))
		self.catalyst_counts = np.zeros(len(self.metabolism.catalyst_ids))
		self.catalyst_flux_load = np.zeros(len(self.metabolism.catalyst_ids))
		if self.share_enzyme_capacity:
			n_budgets = len(self.enzyme_budget_ids)
			self.enzyme_budget = np.zeros(n_budgets)
			self.enzyme_budget_use = np.zeros(n_budgets)
			self.enzyme_budget_excess = np.zeros(n_budgets)
			self.enzyme_budget_flux = np.zeros(n_budgets)
			self.isozyme_fluxes = np.zeros(len(self.isozyme_flow_ids))
		if self.substrate_limit_reactions:
			self.substrate_limit_allowance = np.zeros(len(self.substrate_limit_reactions))
			self.substrate_limit_excess = np.zeros(len(self.substrate_limit_reactions))
		self.translation_gtp = 0.
		self.coefficient = 0.
		self.unconstrained_molecules = [False] * len(self.all_external_exchange_molecules)
		self.constrained_molecules = [False] * len(self.all_external_exchange_molecules)
		self.uptake_constraints = [np.nan] * len(self.all_external_exchange_molecules)

	def update(self):
		# Compile reaction fluxes to those of base reactions
		self.base_reaction_fluxes = self.reaction_mapping_matrix.dot(
			self.reactionFluxes)
		self.catalyst_flux_load = catalyst_flux_load(
			self.reactionFluxes[self.catalyzed_reaction_indexes],
			self.metabolism.catalysis_matrix, self.catalyst_counts)

	def tableCreate(self, tableWriter):
		subcolumns = {
			'reactionFluxes': 'reactionIDs',
			'base_reaction_fluxes': 'base_reaction_ids',
			'externalExchangeFluxes': 'externalMoleculeIDs',
			'shadowPrices': 'outputMoleculeIDs',
			'reducedCosts': 'reactionIDs',
			'homeostaticObjectiveValues': 'homeostaticTargetMolecules',
			'kineticObjectiveValues': 'kineticTargetFluxNames',
			'deltaMetabolites': 'metaboliteNames',
			'targetConcentrations': 'homeostaticTargetMolecules',
			'importConstraint': 'all_external_exchange_molecules',
			'importExchange': 'all_external_exchange_molecules',
			'conc_updates': 'conc_update_molecules',
			'catalyst_counts': 'catalyst_ids',
			'catalyst_flux_load': 'catalyst_ids',
			}
		attributes = {}
		if self.share_enzyme_capacity:
			for name in ('enzyme_budget', 'enzyme_budget_use', 'enzyme_budget_excess',
					'enzyme_budget_flux'):
				subcolumns[name] = 'enzyme_budget_ids'
			subcolumns['isozyme_fluxes'] = 'isozyme_flow_ids'
			attributes = dict(
				enzyme_budget_ids=self.enzyme_budget_ids,
				isozyme_flow_ids=self.isozyme_flow_ids,
				enzyme_budget_method=('shared budget per catalyst (SHARE_ENZYME_CAPACITY in'
					' metabolism.py), per second: enzyme_budget is copies x counts_to_molar (mM'
					' of enzyme), enzyme_budget_use is the sum over its reactions of flux (mM/s) /'
					' (GROUP_PENALTY_MULTIPLE x group median kcat) (mM of enzyme),'
					' enzyme_budget_excess is the penalized use above the budget,'
					' enzyme_budget_flux and isozyme_fluxes (mM/s) are the solver\'s own split'
					' between isozymes (unlike catalyst_flux_load, which splits by counts)'),
				)

		if self.substrate_limit_reactions:
			subcolumns['substrate_limit_allowance'] = 'substrate_limit_reactions'
			subcolumns['substrate_limit_excess'] = 'substrate_limit_reactions'
			attributes['substrate_limit_reactions'] = self.substrate_limit_reactions
			attributes['substrate_limit_method'] = ('free flux (mM/s) of each spontaneous'
				' reaction direction from its substrate concentrations (SUBSTRATE_LIMIT in'
				' metabolism.py), and the penalized flux above it (mM/s)')

		tableWriter.writeAttributes(
			reactionIDs=list(self.fba_reaction_ids),
			base_reaction_ids=self.base_reaction_ids,
			externalMoleculeIDs=self.externalMoleculeIDs,
			outputMoleculeIDs=self.outputMoleculeIDs,
			homeostaticTargetMolecules=self.homeostaticTargetMolecules,
			kineticTargetFluxNames=self.kineticTargetFluxNames,
			metaboliteNames=self.metabolism.metaboliteNamesFromNutrients,
			all_external_exchange_molecules=self.all_external_exchange_molecules,
			conc_update_molecules=self.conc_update_molecules,
			catalyst_ids=self.metabolism.catalyst_ids,
			catalyst_flux_load_method=('flux of each catalyzed reaction (mM/s, as in'
									   ' reactionFluxes) split among its catalysts in proportion to their counts'
									   ' (assumes equal kcat and saturation), summed per catalyst (this is just an'
									   ' attribution rule, not solved by the FBA)'),
			subcolumns=subcolumns,
			**attributes,
			)


	def tableAppend(self, tableWriter):
		tableWriter.append(
			time=self.time(),
			simulationStep=self.simulationStep(),
			reactionFluxes=self.reactionFluxes,
			base_reaction_fluxes=self.base_reaction_fluxes,
			externalExchangeFluxes=self.externalExchangeFluxes,
			shadowPrices=self.shadowPrices,
			reducedCosts=self.reducedCosts,
			objectiveValue=self.objectiveValue,
			homeostaticObjectiveValues=self.homeostaticObjectiveValues,
			kineticObjectiveValues=self.kineticObjectiveValues,
			deltaMetabolites=self.deltaMetabolites,
			targetConcentrations=self.targetConcentrations,
			media_id=self.media_id,
			conc_updates=self.conc_updates,
			catalyst_counts=self.catalyst_counts,
			catalyst_flux_load=self.catalyst_flux_load,
			translation_gtp=self.translation_gtp,
			coefficient=self.coefficient,
			unconstrained_molecules=self.unconstrained_molecules,
			constrained_molecules=self.constrained_molecules,
			uptake_constraints=self.uptake_constraints,
			**self._enzyme_budget_columns(),
			)

	def _enzyme_budget_columns(self):
		"""
		Shared enzyme budget and substrate limit columns, or none when both are
		off.
		"""
		columns = {}
		if self.share_enzyme_capacity:
			columns.update(
				enzyme_budget=self.enzyme_budget,
				enzyme_budget_use=self.enzyme_budget_use,
				enzyme_budget_excess=self.enzyme_budget_excess,
				enzyme_budget_flux=self.enzyme_budget_flux,
				isozyme_fluxes=self.isozyme_fluxes,
				)
		if self.substrate_limit_reactions:
			columns.update(
				substrate_limit_allowance=self.substrate_limit_allowance,
				substrate_limit_excess=self.substrate_limit_excess,
				)
		return columns
