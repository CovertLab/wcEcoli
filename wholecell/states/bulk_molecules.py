#!/usr/bin/env python

"""
BulkMolecules.py

State which represents for a class of molecules the bulk copy numbers.

"""

import numpy as np

import wholecell.states.internal_state
import wholecell.views.view
from wholecell.containers.bulk_objects_container import BulkObjectsContainer
from wholecell.utils import units

from wholecell.utils.constants import REQUEST_PRIORITY_DEFAULT

ASSERT_POSITIVE_COUNTS = True


class NegativeCountsError(Exception):
	pass


# TEMPORARY (brief 14 / M1f, 2027-01-01). Per-process request and allocation
# for the molecules implicated in the NegativeCountsError deaths on the k_eff
# ladder. BulkMolecules has only ever exposed these for ATP, which is why the
# December PPi/water mechanism check could not distinguish the two candidate
# mechanisms: a process granted less than it requested (contention) versus a
# process spending more than it was granted (a request/spend formula error).
# Recording requested/allocatedInitial/allocatedFinal per process settles it,
# since spend = allocatedInitial - allocatedFinal.
#
# Write-only: nothing here is read by simulation logic, so results are
# unaffected. Remove once the allocation audit is closed.
ALLOCATION_TRACE_MOLECULES = (
	'WATER[c]', 'PPI[c]', 'PROTON[c]',
	'AMP[c]', 'CMP[c]', 'GMP[c]', 'UMP[c]')


class BulkMolecules(wholecell.states.internal_state.InternalState):
	_name = 'BulkMolecules'

	def __init__(self):
		super(BulkMolecules, self).__init__()

		self.container = None
		self._moleculeMass = None
		self._moleculeIDs = None
		self._countsRequested = None
		self._countsAllocatedInitial = None
		self._countsAllocatedFinal = None
		self._countsUnallocated = None
		# TEMPORARY (brief 14): cached row indices for ALLOCATION_TRACE_MOLECULES.
		self._allocation_trace_indices = None

		self._processIDs = None
		self._processID_to_index = {}
		self._submass_name_to_index = None
		self._processPriorities = None
		self.division_mode = {}


	def initialize(self, sim, sim_data):
		super(BulkMolecules, self).initialize(sim, sim_data)

		self._processIDs = list(sim.processes.keys())
		self._processID_to_index = {
			id_: idx for idx, id_ in enumerate(self._processIDs)}

		# Load constants
		self._moleculeIDs = sim_data.internal_state.bulk_molecules.bulk_data['id']

		self._moleculeMass = sim_data.internal_state.bulk_molecules.bulk_data['mass'].asNumber(units.fg / units.mol) / sim_data.constants.n_avogadro.asNumber(1 / units.mol)

		self._submass_name_to_index = sim_data.submass_name_to_index

		self._compartment_abbrev_to_index = sim_data.compartment_abbrev_to_index

		# Create the container for molecule counts
		self.container = BulkObjectsContainer(self._moleculeIDs)

		# Set up vector of process priorities
		self._processPriorities = np.empty(self._nProcesses, np.int64)
		self._processPriorities.fill(REQUEST_PRIORITY_DEFAULT)

		# Set up ids for division into daughter cells
		self.division_mode = {}
		self.division_mode['binomial'] = sim_data.molecule_groups.bulk_molecules_binomial_division
		self.division_mode['equally'] = sim_data.molecule_groups.bulk_molecules_equal_division

		# Set up matrix for compartment mass calculation
		self._molecule_by_compartment = np.stack(
			[np.core.defchararray.chararray.endswith(self._moleculeIDs, abbrev + ']'
			) for abbrev in self._compartment_abbrev_to_index])


	def processRequestPriorityIs(self, processIndex, priorityLevel):
		self._processPriorities[processIndex] = priorityLevel


	def allocate(self):
		super(BulkMolecules, self).allocate() # Allocates partitions

		nMolecules = self.container._counts.size
		dtype = self.container._counts.dtype

		# Arrays for tracking values related to partitioning
		self._countsRequested = np.zeros((nMolecules, self._nProcesses), dtype)
		self._countsAllocatedInitial = np.zeros((nMolecules, self._nProcesses), dtype)
		self._countsAllocatedFinal = np.zeros((nMolecules, self._nProcesses), dtype)
		self._countsUnallocated = np.zeros(nMolecules, dtype)

		# TEMPORARY (brief 14): per-timestep accumulators for the allocation
		# trace. These exist because partition() and merge() run ONCE PER
		# PROCESS PRIORITY GROUP (models/ecoli/sim/simulation.py:61-97 defines
		# eight) while tableAppend() runs once per timestep, after all of them.
		# partition() zeroes the whole of _countsRequested and
		# _countsAllocatedInitial on every call and fills only the current
		# group's columns, so reading those arrays at table-append time sees
		# nothing but the last group -- which is (CellDivision,). That is why
		# the pre-existing atpRequested / atpAllocatedInitial /
		# atpAllocatedFinal columns are identically zero in every batch
		# written so far (verified on M1e: 0 nonzero entries across 2632
		# timesteps x 16 processes). Accumulating each group's own columns as
		# it is partitioned and merged gives one complete row per timestep.
		self._allocation_trace_requested = np.zeros(
			(len(ALLOCATION_TRACE_MOLECULES), self._nProcesses), dtype)
		self._allocation_trace_initial = np.zeros(
			(len(ALLOCATION_TRACE_MOLECULES), self._nProcesses), dtype)
		self._allocation_trace_final = np.zeros(
			(len(ALLOCATION_TRACE_MOLECULES), self._nProcesses), dtype)


	def _accumulateAllocationTrace(self, process_indexes, include_final):
		"""
		TEMPORARY (brief 14): copy this priority group's own columns of the
		allocation trace into the per-timestep accumulators, before the next
		group's partition() zeroes them.

		Called from partition() (request and grant, which are final at that
		point) and from merge() (spend, which is only final once the group's
		processes have run). `include_final` separates the two so a group's
		grant is not overwritten by its own pre-evolveState copy.
		"""
		for i, (_, row) in enumerate(self._allocationTraceIndices()):
			self._allocation_trace_requested[i, process_indexes] = (
				self._countsRequested[row, process_indexes])
			if include_final:
				self._allocation_trace_final[i, process_indexes] = (
					self._countsAllocatedFinal[row, process_indexes])
			else:
				self._allocation_trace_initial[i, process_indexes] = (
					self._countsAllocatedInitial[row, process_indexes])


	def _allocationTraceTable(self, molecule_indexes):
		"""
		TEMPORARY (brief 14): per-process request / grant / spend table for the
		given molecule rows, read from the LIVE arrays rather than the
		accumulators, for inclusion in a NegativeCountsError message.

		The fatal check in merge() raises before _post_evolve_state() runs, so
		the failing timestep is never appended to the BulkMolecules table --
		the trace ends at the last successful step. Brief 14 item 0 needs the
		failing step specifically, so it is emitted here, into the .error file
		that is captured for every death anyway.
		"""
		lines = []
		for molIndex in molecule_indexes:
			lines.append('  %s  (free pool %d)' % (
				self._moleculeIDs[molIndex], self.container._counts[molIndex]))
			lines.append('    %-28s %14s %14s %14s %14s'
				% ('process', 'requested', 'granted', 'spent', 'grant-request'))
			for p in range(self._nProcesses):
				req = int(self._countsRequested[molIndex, p])
				ini = int(self._countsAllocatedInitial[molIndex, p])
				fin = int(self._countsAllocatedFinal[molIndex, p])
				if req == 0 and ini == 0 and fin == 0:
					continue
				lines.append('    %-28s %14d %14d %14d %14d'
					% (self._processIDs[p], req, ini, ini - fin, ini - req))
		return '\n'.join(lines)


	def _allocationTraceIndices(self):
		"""
		TEMPORARY (brief 14): row indices of ALLOCATION_TRACE_MOLECULES.

		Cached because container._objectNames is a list of roughly eighteen
		thousand entries, so .index() is a linear scan; the existing ATP
		columns pay that cost three times per timestep.
		"""
		if self._allocation_trace_indices is None:
			names = list(self.container._objectNames)
			missing = [m for m in ALLOCATION_TRACE_MOLECULES if m not in names]
			if missing:
				raise ValueError(
					'ALLOCATION_TRACE_MOLECULES not present in'
					' BulkMolecules: %s. Omitting them would change the'
					' output column set partway through a batch, so refusing'
					' rather than skipping.' % ', '.join(missing))
			self._allocation_trace_indices = [
				(m, names.index(m)) for m in ALLOCATION_TRACE_MOLECULES]
		return self._allocation_trace_indices


	def partition(self, processes):
		# Reset allocated counts
		self._countsAllocatedInitial.fill(0)

		if len(processes) == 0:
			self._countsUnallocated = self.container._counts
			return

		# Get list of process indexes to be partitioned
		process_indexes = np.array([
			self._processID_to_index[process.__name__]
		    for process in processes])

		# Calculate and store requests
		self._countsRequested.fill(0)

		process_indexes_set = set(process_indexes)
		for view in self._views:
			if view._processIndex in process_indexes_set:
				self._countsRequested[view._containerIndexes, view._processIndex] += view._request()

		# Select columns to partition
		counts_requested = self._countsRequested[:, process_indexes]

		if ASSERT_POSITIVE_COUNTS and np.any(counts_requested < 0):
			raise NegativeCountsError(
				"Negative value(s) in self._countsRequested:\n"
				+ "\n".join(
					"{} in {} ({})".format(
						self._moleculeIDs[molIndex],
						self._processIDs[processIndex],
						self._countsRequested[molIndex, processIndex]
						)
					for molIndex, processIndex in zip(*np.where(self._countsRequested < 0))
					)
				)

		# Calculate partition
		if len(processes) > 1:
			self._countsAllocatedInitial[:, process_indexes] = calculatePartition(
				self._processPriorities[process_indexes],
				counts_requested,
				self.container._counts,
				self.randomState,
				)
		else:
			# No need to partition if there is only one process
			self._countsAllocatedInitial[:, process_indexes[0]] = np.fmin(
				counts_requested.flatten(), self.container._counts)

		# Select columns that have been partitioned
		counts_allocated_initial = self._countsAllocatedInitial[:, process_indexes]

		if ASSERT_POSITIVE_COUNTS and np.any(counts_allocated_initial < 0):
			raise NegativeCountsError(
					"Negative value(s) in self._countsAllocatedInitial:\n"
					+ "\n".join(
					"{} in {} ({})".format(
						self._moleculeIDs[molIndex],
						self._processIDs[processIndex],
						self._countsAllocatedInitial[molIndex, processIndex]
						)
					for molIndex, processIndex in zip(*np.where(self._countsAllocatedInitial < 0))
					)
				)

		# Record unpartitioned counts for later merging
		self._countsUnallocated = self.container._counts - np.sum(
			counts_allocated_initial, axis=-1)

		if ASSERT_POSITIVE_COUNTS and np.any(self._countsUnallocated < 0):
			raise NegativeCountsError(
					"Negative value(s) in self._countsUnallocated:\n"
					+ "\n".join(
					"{} ({})".format(
						self._moleculeIDs[molIndex],
						self._countsUnallocated[molIndex]
						)
					for molIndex in np.where(self._countsUnallocated < 0)[0]
					)
				)

		np.copyto(self._countsAllocatedFinal, self._countsAllocatedInitial)

		# TEMPORARY (brief 14): capture this group's request and grant before
		# the next group's partition() zeroes them.
		self._accumulateAllocationTrace(process_indexes, include_final=False)


	def merge(self, processes):
		if len(processes) == 0:
			return

		# Get list of process indexes to be merged
		process_indexes = np.array([
			self._processID_to_index[process.__name__]
			for process in processes])

		# Select columns to merge
		counts_allocated_final = self._countsAllocatedFinal[:, process_indexes]

		# TEMPORARY (brief 14): capture this group's spend. Placed before the
		# fatal check so the failing group's numbers are present for the
		# message below.
		self._accumulateAllocationTrace(process_indexes, include_final=True)

		if ASSERT_POSITIVE_COUNTS and np.any(counts_allocated_final < 0):
			negative_molecule_indexes = sorted(set(
				np.where(self._countsAllocatedFinal < 0)[0].tolist()))
			raise NegativeCountsError(
					"Negative value(s) in self._countsAllocatedFinal:\n"
					+ "\n".join(
					"{} in {} ({})".format(
						self._moleculeIDs[molIndex],
						self._processIDs[processIndex],
						self._countsAllocatedFinal[molIndex, processIndex]
						)
					for molIndex, processIndex in zip(*np.where(self._countsAllocatedFinal < 0))
					)
					# TEMPORARY (brief 14): per-process request/grant/spend for
					# each molecule that went negative, at the failing
					# timestep. See _allocationTraceTable.
					+ "\n\nAllocation trace at the failing timestep"
					  " (simulationStep %d):\n" % self.simulationStep()
					+ self._allocationTraceTable(negative_molecule_indexes)
				)

		# Merge counts and calculate mass differences for each process
		if len(processes) > 1:
			self.container.countsIs(
				self._countsUnallocated + counts_allocated_final.sum(axis=-1)
				)
			self._process_mass_diffs[process_indexes, :] += np.dot(
				(self._countsAllocatedFinal - self._countsAllocatedInitial)[:, process_indexes].T,
				self._moleculeMass)
		else:
			# Use simpler calculations if there is only one process
			counts_allocated_final = counts_allocated_final.flatten()
			self.container.countsIs(
				self._countsUnallocated + counts_allocated_final
				)
			self._process_mass_diffs[process_indexes[0], :] += np.dot(
				counts_allocated_final - self._countsAllocatedInitial[:, process_indexes[0]],
				self._moleculeMass)


	def calculateMass(self):
		# Compute summed masses of all molecules
		if self.simulationStep() == 0:
			self._countsUnallocated = self.container._counts

		self._masses = np.dot(
			np.hstack([self._countsAllocatedFinal, self._countsUnallocated[:, np.newaxis]]).T,
			self._moleculeMass
			).sum(axis=0)

		# Compute summed masses for each compartment
		self._compartment_masses = np.dot(
			np.hstack([self._countsAllocatedFinal, self._countsUnallocated[:, np.newaxis]]
			).sum(axis=1) * self._molecule_by_compartment, self._moleculeMass)


	def loadSnapshot(self, container):
		"""Load data from a snapshot `container`."""
		self.container.loadSnapshot(container)

	def tableCreate(self, tableWriter):
		self.container.tableCreate(tableWriter)
		subcolumns = {
			'counts': 'objectNames'}

		tableWriter.writeAttributes(
			processNames = self._processIDs,
			subcolumns = subcolumns)

	def tableAppend(self, tableWriter):
		# TEMPORARY (brief 14): one triple of per-process vectors per molecule
		# in ALLOCATION_TRACE_MOLECULES, named e.g. water_requested. Each is
		# indexed by the processNames attribute written in tableCreate.
		# Read from the per-timestep accumulators, NOT from _countsRequested /
		# _countsAllocated* directly: those hold only the last priority group
		# by the time this runs. See _accumulateAllocationTrace.
		trace = {}
		for i, (molecule_id, _) in enumerate(self._allocationTraceIndices()):
			prefix = molecule_id.split('[')[0].lower()
			trace[prefix + '_requested'] = (
				self._allocation_trace_requested[i, :].copy())
			trace[prefix + '_allocated_initial'] = (
				self._allocation_trace_initial[i, :].copy())
			trace[prefix + '_allocated_final'] = (
				self._allocation_trace_final[i, :].copy())

		# Clear for the next timestep. Done here rather than in partition()
		# because partition() runs once per priority group.
		self._allocation_trace_requested.fill(0)
		self._allocation_trace_initial.fill(0)
		self._allocation_trace_final.fill(0)

		tableWriter.append(
			counts = self.container._counts,
			atpAllocatedInitial = self._countsAllocatedInitial[self.container._objectNames.index("ATP[c]"), :],
			atpAllocatedFinal = self._countsAllocatedFinal[self.container._objectNames.index("ATP[c]"), :],
			atpRequested = self._countsRequested[self.container._objectNames.index("ATP[c]"), :],
			**trace
			)


def calculatePartition(processPriorities, countsRequested, counts, random_state):
	partitioned_counts = np.zeros_like(countsRequested)
	counts = counts.copy()

	priorityLevels = np.sort(np.unique(processPriorities))[::-1]

	for priorityLevel in priorityLevels:
		processHasPriority = (priorityLevel == processPriorities)

		requests = countsRequested[:, processHasPriority].copy()

		totalRequests = requests.sum(axis=1)
		excess_request_mask = (totalRequests > counts)

		# Get fractional request for molecules that have excess request
		# compared to available counts
		fractional_requests = (
			requests[excess_request_mask, :] * counts[excess_request_mask, np.newaxis]
			/ totalRequests[excess_request_mask, np.newaxis]
			)

		# Distribute fractional counts to ensure full allocation of excess
		# request molecules
		remainders = fractional_requests % 1
		options = np.arange(remainders.shape[1])
		for idx, remainder in enumerate(remainders):
			total_remainder = remainder.sum()
			count = int(np.round(total_remainder))
			if count > 0:
				allocated_indices = random_state.choice(options, size=count, p=remainder/total_remainder, replace=False)
				fractional_requests[idx, allocated_indices] += 1
		requests[excess_request_mask, :] = fractional_requests

		allocations = requests.astype(np.int64)
		partitioned_counts[:, processHasPriority] = allocations
		counts -= allocations.sum(axis=1)

	return partitioned_counts


class BulkMoleculesViewBase(wholecell.views.view.View):
	_stateID = 'BulkMolecules'

	def __init__(self, *args, **kwargs):
		super(BulkMoleculesViewBase, self).__init__(*args, **kwargs)
		self._containerIndexes = None  # subclasses must set this

	def _updateQuery(self):
		self._totalIs(self._state.container._counts[self._containerIndexes])


	def _counts(self):
		return self._state._countsAllocatedFinal[self._containerIndexes, self._processIndex].copy()


	def _countsIs(self, values):
		assert (np.size(values) == np.size(self._containerIndexes)) or np.size(values) == 1, 'Inappropriately sized values'

		self._state._countsAllocatedFinal[self._containerIndexes, self._processIndex] = values


	def _countsInc(self, values):
		assert (np.size(values) == np.size(self._containerIndexes)) or np.size(values) == 1, 'Inappropriately sized values'

		values = np.asarray(values, dtype=self._containerIndexes.dtype)
		self._state._countsAllocatedFinal[self._containerIndexes, self._processIndex] += values


	def _countsDec(self, values):
		assert (np.size(values) == np.size(self._containerIndexes)) or np.size(values) == 1, 'Inappropriately sized values'

		values = np.asarray(values, dtype=self._containerIndexes.dtype)
		self._state._countsAllocatedFinal[self._containerIndexes, self._processIndex] -= values

	# Request
	def requestIs(self, value):
		self._requestedCount[:] = value

	def requestAll(self):
		np.copyto(self._requestedCount, self._totalCount)


class BulkMoleculesView(BulkMoleculesViewBase):
	def __init__(self, *args, **kwargs):
		super(BulkMoleculesView, self).__init__(*args, **kwargs)

		# State references
		assert len(set(self._query)) == len(self._query), "Bulk molecules views cannot contain duplicate entries"
		self._containerIndexes = self._state.container._namesToIndexes(self._query)


	def _dataSize(self):
		return len(self._query)


	def counts(self):
		return self._counts()


	def countsIs(self, values):
		self._countsIs(values)


	def countsInc(self, values):
		self._countsInc(values)


	def countsDec(self, values):
		self._countsDec(values)


class BulkMoleculeView(BulkMoleculesViewBase):
	def __init__(self, *args, **kwargs):
		super(BulkMoleculeView, self).__init__(*args, **kwargs)

		# State references
		self._containerIndexes = self._state.container._namesToIndexes((self._query,))


	def count(self):
		return self._counts()[0]


	def countIs(self, value):
		self._countsIs(value)


	def countInc(self, value):
		self._countsInc(value)


	def countDec(self, value):
		self._countsDec(value)

