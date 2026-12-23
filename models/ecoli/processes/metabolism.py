"""
Metabolism

Metabolism sub-model. Encodes molecular simulation of microbial metabolism using flux-balance analysis.

TODO:
- option to call a reduced form of metabolism (assume optimal)
- handle oneSidedReaction constraints
"""

import os

import numpy as np
from scipy.sparse import csr_matrix
from typing import List, Optional, Set, Tuple

from reconstruction.ecoli.simulation_data import SimulationDataEcoli
from reconstruction.ecoli.dataclasses.process.metabolism import REVERSE_TAG
import wholecell.processes.process
from wholecell.utils import units
from wholecell.utils.random import stochasticRound
from wholecell.utils.constants import REQUEST_PRIORITY_METABOLISM
from wholecell.utils.modular_fba import FluxBalanceAnalysis


COUNTS_UNITS = units.mmol
VOLUME_UNITS = units.L
MASS_UNITS = units.g
TIME_UNITS = units.s
CONC_UNITS = COUNTS_UNITS / VOLUME_UNITS
CONVERSION_UNITS = MASS_UNITS * TIME_UNITS / VOLUME_UNITS
GDCW_BASIS = units.mmol / units.g / units.h
OXYGEN_ID = 'OXYGEN-MOLECULE[p]'

USE_KINETICS = False

## Enzyme capacity options!
# - Note that these are intended to be used with USE_KINETICS = False
# - The current best working combo (as of 12/21/2026) is:
#     USE_KINETICS = False
#     FLUX_PENALTY_PER_MM = 1e-7
#     GROUP_PENALTY_MULTIPLE = 10
#     GROUP_PENALTY_WEIGHT_PER_MM = 1e-4
#     ORPHAN_PENALTY_MULTIPLE = 10
#     SHARE_ENZYME_CAPACITY = True
#     SUBSTRATE_LIMIT = True
#   with the other options below left at their defaults (so no hard ceiling
#   from CAPACITY_CEILING_KCAT).

# Set an enzyme-capacity ceiling. When set to a turnover number in 1/s, every catalyzed
# reaction direction gets the upper bound:
#     ceiling x (summed counts of its catalysts) x time step,
# converted to concentration, in place of the unbounded (np.inf) default. None
# keeps the presence/absence bounds only. The intended value is a physical limit
# based on Bar-Even et al. 2011, which reports kcat <= 1e6-1e7/s as the
# theoretical maximum for any enzyme. Isozymes' counts are summed per reaction,
# so an enzyme that catalyzes several reactions gets its full capacity on each
# (no shared-capacity constraint), and there is no diffusion (kcat/KM) bound.
CAPACITY_CEILING_KCAT = None  # suggested: 1e6

# Reactions that only move one species between compartments (A[x] <-> A[y], nothing
# else in the stoichiometry) are facilitated diffusion through channels or pores
# (e.g. AqpZ, GlpF, porins, FocA). Since the kcat limit above is for catalysis,
# these can be exempt from the ceiling and from the group penalty below
# when this is True:
CAPACITY_EXEMPT_DIFFUSION = True

# With finite bounds, the LP can stop at objective-neutral cycles at the bounds (e.g.
# a reaction running forward and reverse at its cap, as after a GLPK primal-to-dual
# fallback). When the ceiling is on and this is True, the fluxes written to the
# FBAResults listener have forward/reverse pairs netted (both reduced by the smaller of
# the two). Net flux and every metabolite change are unchanged, only gross readouts
# change.
NET_REVERSE_PAIRS_IN_LISTENER = True

# Optional tie-breaker: a cost per mM of flux on every reaction direction, so
# objective-neutral cycles become strictly worse. When set to None, this is off.
# In replays of a capped basal cell with kinetics on, 1e-7 removed such cycles
# without moving the kinetic fits, smaller values only reduced them, and 1e-6
# or more pulled kinetic reactions off their targets. 1e-7 is at GLPK's default
# optimality tolerance (tol_dj is not set and the LP is not rescaled).
FLUX_PENALTY_PER_MM = 1e-7 # suggested: 1e-7

# Capacity bounds below this (mM per step) are set to 0. Kept as an option for
# testing whether very small bounds make the LP badly scaled. Setting to None
# keeps all bounds:
CAPACITY_MIN_BOUND_MM = None

# Adds a group-based soft capacity penalty. When GROUP_PENALTY_MULTIPLE is set,
# each catalyzed reaction direction (pure diffusion exempt, as described above)
# gets a free allowance of:
# GROUP_PENALTY_MULTIPLE x its group's median kcat x summed catalyst counts x time step.
# Flux above it costs GROUP_PENALTY_WEIGHT_PER_MM per mM.
# Values are set as follows:
# - medians: Bar-Even et al. 2011, the four metabolic groups, and reactions with
#   no group use the overall median
# - 10x: in a reproduction from that paper's Supporting Information dataset, roughly
#   13-21% of enzyme-substrate pairs per group exceed 10x their group median (not a
#   figure from the paper itself), so most enzymes run free
# - 1e-4 per mM: well above the 1e-7 flux penalty (so a shortcut through a
# 	scarce enzyme stops being cheaper than a longer route through abundant
# 	ones) and resolvable by GLPK. The same weight is used for every enzyme and
# 	every medium.
# Groups per base reaction ID are in
# reconstruction/ecoli/scripts/enzyme_capacity/enzyme_capacity_groups.tsv,
# assigned from EcoCyc pathway classes, with some set manually (see the file
# header for more information on this). If set to None, this is not used.
GROUP_PENALTY_MULTIPLE = 10  # suggested value: 10
GROUP_PENALTY_WEIGHT_PER_MM = 1e-4
GROUP_MEDIAN_KCAT = {'Central-CE': 79., 'Central-AFN': 18., 'Intermediate': 5.2, 'Secondary': 2.5}
UNGROUPED_MEDIAN_KCAT = 13.7
ENZYME_CAPACITY_GROUPS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
	'..', '..', '..', 'reconstruction', 'ecoli', 'scripts', 'enzyme_capacity',
	'enzyme_capacity_groups.tsv')

# Adds a stand-in capacity for orphan reactions, which are reactions that are
# marked as uncatalyzed on EcoCyc lists but are not marked as spontaneous either
# (so likely, no enzyme is identified, or the model may lack the enzyme).
# Unless it is specifically marked as spontaneous, its hopefully fair to assume
# that the reaction might still be dependent on an enzyme over assuming its not,
# so this is used to act as some what of a stand in for enzymatic capacity
# until a reaction is marked offically as spontaneous or assigned an enzyme.
# The limits above need enzyme counts, so without this, orphans carry flux
# for free while catalyzed routes for the same chemistry are charged. When
# ORPHAN_PENALTY_MULTIPLE is set, each orphan reaction direction (pure diffusion
# exempt, as described above) gets a free allowance of:
# ORPHAN_PENALTY_MULTIPLE x its group's median kcat x a stand-in copy count x time step.
# - Flux above the allowance costs GROUP_PENALTY_WEIGHT_PER_MM per mM.
# - ORPHAN_STANDIN_COPIES is the stand-in copy count. 'median' uses the median count of
#   the known catalyst counts present in that step, but if a number is used
#   instead, that number will stand in for the orphan enzyme count.
# - ORPHAN_USE_GROUP_MEDIANS = False uses UNGROUPED_MEDIAN_KCAT for every orphan.
#   Orphans with no group always use it.
# - This works with or without GROUP_PENALTY_MULTIPLE.
# - Spontaneous reactions and reactions that are not in EcoCyc are not penalized.
# The class of each uncatalyzed base reaction ID is in
# reconstruction/ecoli/scripts/enzyme_capacity/enzyme_capacity_uncatalyzed.tsv.
# TODO (mia): check if it's ok to push enzyme_capacity_uncatalyzed.tsv
ORPHAN_PENALTY_MULTIPLE = 10  # suggested value: 10
ORPHAN_STANDIN_COPIES = 'median'  # or just set a number of copies instead
ORPHAN_USE_GROUP_MEDIANS = True
ENZYME_CAPACITY_UNCATALYZED_FILE = os.path.join(os.path.dirname(ENZYME_CAPACITY_GROUPS_FILE),
	'enzyme_capacity_uncatalyzed.tsv')

# Shared enzyme budget for the group penalty. When this is set to True
# (GROUP_PENALTY_MULTIPLE must also be set), each catalyst gets one budget per
# step, shared by all the reactions it catalyzes, in place of a separate
# allowance on each direction:
#     sum over its reactions of flux/(GROUP_PENALTY_MULTIPLE x the reaction's group median)
#         <= copies x time step x counts_to_molar
# Copies are counted per catalyst, as in the catalysis matrix (no subunit scaling).
# So, this way, forward, reverse and per-catalyst (RXN__CATALYST) rows all draw
# on the same budget. A reaction with several catalysts gets one flow per
# catalyst, and the flows must sum to its flux, so the solver chooses how
# isozymes divide it. Only usage above the budget pays a penalty (the excess),
# so the limit stays soft and cannot make the FBA infeasible. Pure diffusion
# stays exempt when CAPACITY_EXEMPT_DIFFUSION is True, orphan allowances are
# unchanged, and the per-reaction group allowances are not added, so no flux is
# charged twice. False keeps the per-reaction group penalty and leaves the FBA
# problem unchanged.
#
# Every mM of flux above a budget costs GROUP_PENALTY_WEIGHT_PER_MM, the same
# as the per-reaction penalty and the orphan limits, whichever group the
# reaction is in:
# - Slower groups are already limited more, since each copy gets less free flux.
# 	Charging by enzyme time instead would also make their excess cost more per
# 	mM, up to 79/2.5 = 32x for Secondary. This would count the same slowness
# 	twice, and would turn a reaction placed in the wrong group into a much
# 	larger error.
# - If a catalyst has reactions in more than one group, its fastest group sets
# 	the cost, so excess flux through its slower reactions costs more, by the
# 	ratio of the medians. At most this is ~32x (79/2.5 = 31.6), or 3.2e-3 per
# 	mM. Homeostatic terms cost (1 - kinetic weight)/target per mM (see
# 	_initObjectiveHomeostatic in modular_fba.py), so the excess cost stays
# 	below all of them except those of targets above about 310 mM, where the
# 	two penalties would be equal (1/310 = 3.2e-3). Only WATER[c] is that high
# 	(about 43,000 mM in a basal sim_data after the ParCa's initialize step,
# 	with K+ next at about 97 mM).
# In the LP, each budget row is multiplied by GROUP_PENALTY_MULTIPLE x the
# largest group median. The constraint and its cost are unchanged, but the row's
# coefficients become ratios of medians (1 to 32), and its bound is in mM of
# flux per step, on the same scale as the per-reaction allowances. Unscaled
# budgets would be about 790 times smaller, so GLPK's primal tolerance (tol_bnd,
# 1e-7 by default, applied as tol x (1 + |bound|), see nf_glpk.py) would be a
# far larger fraction of a low-copy enzyme's budget.
#
# Known limitations with this setting on (set to "True"):
# - The cost per mM does not rise with how far over its budget an enzyme is, so
# 	an enzyme with few copies can still carry a very large flux. The main case
# 	is aspartase running in reverse (fumarate + NH4 -> aspartate) in basal and
# 	succinate. Once GdhA is also over its budget, both routes for taking up
# 	ammonia cost about the same per mM.
# - In rich media, some aspartate comes in through DcuA or DcuB in exchange for
# 	succinate (TRANS-RXN-106A), so succinate is excreted.
SHARE_ENZYME_CAPACITY = True

# TODO: the enzyme capacity limits use the same group median kcat for a rxn's
#  forward and reverse directions. Consider using some form of the Haldane
#  relationship, Keq = (kcat_f/Km_S)/(kcat_r/Km_P) (see eqn. 5 in Noor et al.
# 2013), to give each reverse direction its own kcat, with Keq from EcoCyc's
# Gibbs energies and Km values from some other source. Reactions with several
# substrates or products probably would need a Km for each.
# TODO: the enzyme capacity limits assume every enzyme is saturated, so consider
# scaling each allowance by substrate saturation, [S]/(Km + [S]), so an enzyme
# can do less when its substrate is low.

# Substrate feasibility limit for spontaneous reactions. Since spontaneous rxns
# have no enzyme, nothing limits their flux, which is intended and mostly fine.
# However, if a reaction requires a suspiciously high flux that would require more
# substrate reacting at once than the cell could feasibly hold at a given
# instant, that flux solution probably should be discouraged. Bounding by the
# amount needed at once (i.e. using flux/the fastest rate each molecule can
# react) could thus serve as a way to penalize these likely infeasible solutions.
# When SUBSTRATE_LIMIT is True, each spontaneous reaction direction (EcoCyc
# class 'spontaneous' in enzyme_capacity_uncatalyzed.tsv, pure diffusion exempt
# as above) gets a free allowance per step of:
#   - one substrate molecule: SUBSTRATE_LIMIT_UNIMOLECULAR_RATE x [A] x time step
#   - two or more: SUBSTRATE_LIMIT_BIMOLECULAR_RATE x the two lowest substrate
#     concentrations multiplied together x time step (a species with a
#     coefficient of 2 or more counts twice), since no step can be faster than
#     a collision between its two scarcest participants
# Flux above the allowance costs GROUP_PENALTY_WEIGHT_PER_MM per mM, as for
# orphans, so the limit is soft and works with or without the other capacity
# limits. Water and protons (SUBSTRATE_LIMIT_SOLVENTS, any compartment) are not
# counted as substrates, since water is the solvent and protons are buffered,
# and a reaction with no other substrate is exempt. Concentrations:
#   - tracked metabolites (those with a homeostatic target): the larger of the
#     count at the start of the step and the target, since FBA refills these
#     pools within the step and the start count alone could block reactions
#     that the step itself supplies
#   - every other metabolite has no pool in the FBA (it is a steady-state
#     intermediate), so it uses SUBSTRATE_STANDIN_CONC_MM
# Values:
#   - unimolecular rate:
#     	(kB x T)/h @ 37 C = (1.380649e-23x310.15)/6.62607015e-34 = 6.46e12 /s,
#     the frequency factor of transition state theory (Eyring 1935), so the
#     upper end for any single-molecule step. It should really only bind for
#     extreme fluxes and not affect most reactions.
#   - bimolecular rate: 1e10 /M/s = 1e7 /mM/s, about how often two small
#     molecules can bump into each other in water at 37 C (the diffusion limit).
#     Smoluchowski's encounter rate (Smoluchowski 1917) with the Stokes-Einstein
#     diffusion rate gives: (8 x R x T)/(3 x viscosity) =
#     (8 x 8.314 x 310.15)/(3 x 6.913e-4 Pa s) = 9.95e6 m^3/mol/s = 9.95e9/M/s,
#     about 1e10 /M/s, with the viscosity of water at 37 C (0.6913 mPa s) from
#     the IAPWS 2008 formulation (Huber et al. 2009). Molecules likely move
#     slower in the crowded cytoplasm, so this keeps the limit loose.
#   - stand-in concentration: 1.4 mM, the upper quartile of the Bennett column
#     of reconstruction/ecoli/flat/metabolite_concentrations.tsv (which
#     includes 93 measured metabolites, median 0.18 mM, from Bennett et al. 2009).
#     The upper quartile rather than the median keeps the limit loose (but
#     hopefully reasonable) for intermediates whose real pools are unknown.
SUBSTRATE_LIMIT = True
SUBSTRATE_LIMIT_UNIMOLECULAR_RATE = 6.46e12  # 1/s
SUBSTRATE_LIMIT_BIMOLECULAR_RATE = 1e7  # 1/(mM x s)
SUBSTRATE_STANDIN_CONC_MM = 1.4
SUBSTRATE_LIMIT_SOLVENTS = ('WATER', 'PROTON')

# TODO (mia): remove this once glutamate undersupply situation is solved.
# Below is a (temporary) numerical safeguard that provides an upper limit on
# GLT's homeostatic target, as a multiple of each condition's reference
# concentration (concentrations_based_on_nutrients). The targets integrate
# (supply - use) each step, so when FBA can't make enough GLT, the supply
# estimate rises (because feedback inhibition relaxes) as the pool falls, and
# thus, the target grows without bound (in some acetate sims the GLT target
# went from 27 mM to over 6,000 mM). Because the homeostatic penalty is L1
# and relative to the target, the penalty per missing molecule falls as the
# target rises, so a larger target makes the solver more willing to sacrifice
# GLT when it can't meet every demand (so it sort of works against its
# intended effect in situations where the cell does not want to make GLT for
# some reason or if it just cannot, because it might result in draining
# whatever is left to support other targets faster). Only GLT is limited here
# because other targets normally sit above 2x their reference in up to
# 21% (basal) and 42% (succinate) of steps, so a shared limit would likely
# change normal growth. For GLT, the updated target divided by its
# reference concentration never exceeded 1.24 in any time step during
# successful (i.e. looked healthy with consistent doubling times near each
# conditions' respective ParCa DT target) basal and succinate sims, so the 1.5
# used here was just chosen to sit slightly above that.
AA_TARGET_MAX_FOLD = {'GLT[c]': 1.5}

## First version of the windup solution:
# Anti-windup by conditional integration. When AA_TARGET_HOLD is True, an
# amino acid whose pool fell short of its target in the last FBA step keeps
# its target from rising this step (decreases still apply). Targets of
# amino acids the FBA meets update exactly as before. The shortfall is
# judged on the counts after the FBA update (metabolite_counts_final)
# against the target used in that same step, since counts read at the start
# of the next step are already lower after tRNA charging and would make
# healthy cells look short. Without this, a target integrates the supply
# estimate while the FBA makes nothing (for example, Met in acetate daughters
# born with 0 MetB went from 0.13 mM to 34 mM in 52 min and 92 mM by
# 145 min), and since the homeostatic term is relative to the target, each
# mM made is then worth less as the target grows. Linked metabolites (SAM
# follows Met, see linked_metabolites.tsv) are computed from the held
# target, so they are held too with no extra code. The first step of each
# generation still sets targets to current counts. On by default, but with
# it off every target is updated exactly as before:
AA_TARGET_HOLD = True
# A pool counts as short when its final count is below
#     target x (1 - AA_TARGET_HOLD_REL_TOL) - AA_TARGET_HOLD_ABS_COUNTS
# - AA_TARGET_HOLD_ABS_COUNTS: stochasticRound changes each count by less
#   than 1, so a pool the FBA met exactly can end up to 1 count below it.
# - AA_TARGET_HOLD_REL_TOL: covers solver error. It was set from logged basal
#   and rich sims (with the enzyme capacity limits on and kinetics off), by
#   taking the 99.9th percentile of the relative miss for each amino acid,
#   then the median across amino acids. That gave 0, since every amino acid
#   ended every step within 1 count of its target or above it. If solver
#   settings or the objective change, this should be checked again. If it is
#   set to None, turning the hold on raises an error.
AA_TARGET_HOLD_REL_TOL = 0.
AA_TARGET_HOLD_ABS_COUNTS = 1
# Amino acids left out of the hold. GLT is left out for now because it is short
# on nearly every step in acetate, so holding it would make it hard to tell
# which changes came from GLT. AA_TARGET_MAX_FOLD already limits its target.
# TODO (mia): test holding GLT as a separate run
AA_TARGET_HOLD_EXCLUDED = {'GLT[c]'}

# A valid FBA solution never consumes more of a metabolite than is present, so
# counts below zero after the update come only from solver tolerances and are
# clipped. A pool overdrawn by more than OVERDRAW_WARNING_FRACTION of its own
# count (and by more than OVERDRAW_MIN_COUNTS) is reported. If the overdrawn
# counts summed over all metabolites exceed OVERDRAW_FATAL_FRACTION of all
# metabolite counts, the solution is treated as invalid. This happens when a
# GLPK fallback solve returns a solution marked optimal that would empty the
# small-molecule pools (clipping it set nearly all small molecules to zero and
# the sim failed later with negative counts in another process).
# TODO: validate fallback solutions in wholecell/utils/_netflow/nf_glpk.py
# (check constraint violations, then re-solve with a fresh basis or the primal
# method, logging each retry) so a numerical solver failure can recover
# instead of stopping the sim here. A truly infeasible problem would still
# fail the re-solve.
OVERDRAW_MIN_COUNTS = 10
OVERDRAW_WARNING_FRACTION = 1e-3
OVERDRAW_FATAL_FRACTION = 1e-2

# Setting the option below to True charges growth-associated maintenance
# (GAM) on dry-mass gain only. With it off, the FBA's GAM term charges darkATP
# (the part of GAM not already paid explicitly by translation, i.e. tRNA
# charging and elongation GTP usage) x cell_dry_mass_fraction for every unit
# of mass the cell exchanges, water included. That works fine as long as new
# mass really is ~70% water since the cell_dry_mass_fraction is fixed to 0.3,
# but nothing forces that to be the cell's actual dry mass fraction, so
# when the FBA is short on ATP it can dodge part of the charge by
# importing less water, or even exporting it. In some sims, succinate
# cells dropped to about 48% water (dry/total 0.50-0.56), and acetate
# cells exported water until they ran out (dry/total 0.99) and crashed.
# Real cells don't spend ATP to take up water, so they can't save ATP by
# skipping it, and GAM is defined per gram of dry weight (Feist 2007). With
# this on, the FBA's own GAM coefficient is set to 0, and the same darkATP
# (per dry mass) is instead charged as a fixed ATP demand on the previous
# step's measured dry-mass change (floored at zero, so a step where dry mass
# falls is charged nothing; the first step uses the expected gain at the
# medium's doubling time), added to the NGAM reaction.
GAM_ON_DRY_MASS = True

class InvalidFBASolutionError(Exception):
	pass


def aa_target_shortfalls(targets, final_counts, rel_tol, abs_counts,
		excluded=frozenset()):
	"""
	Finds which amino acid pools fell short of their targets in an FBA step.

	Args:
		targets (dict {AA name (str): target (float, counts)}): targets used
			in the step
		final_counts (dict {AA name (str): count (int)}): counts after the
			FBA update in the same step
		rel_tol (float): fraction of the target a pool may fall below it
			and still count as met
		abs_counts (float): counts a pool may fall below its target, after
			rel_tol, and still count as met
		excluded (set of str): amino acids never marked short

	Returns:
		dict {AA name (str): bool}: True for each amino acid whose final count
		is below target x (1 - rel_tol) - abs_counts. Amino acids missing
		from final_counts or in excluded are left out.
	"""

	short = {}
	for aa, target in targets.items():
		if aa in excluded or aa not in final_counts:
			continue
		short[aa] = bool(final_counts[aa] < target * (1 - rel_tol) - abs_counts)
	return short


def check_aa_target_hold_settings(hold=None, rel_tol=None):
	"""
	Raises an error if AA_TARGET_HOLD is on without AA_TARGET_HOLD_REL_TOL.

	Args:
		hold (bool or None): hold setting to check, AA_TARGET_HOLD if None
		rel_tol (float or None): tolerance to check, AA_TARGET_HOLD_REL_TOL if
			hold is None
	"""

	if hold is None:
		hold, rel_tol = AA_TARGET_HOLD, AA_TARGET_HOLD_REL_TOL
	if hold and rel_tol is None:
		raise ValueError('AA_TARGET_HOLD is on but AA_TARGET_HOLD_REL_TOL'
			' is not set. Set it from replays of healthy cells (see its'
			' comment).')


def hold_target_increase(new_target, previous_target, short):
	"""
	Keeps a target from rising while its pool is short. Decreases still
	apply.

	Args:
		new_target (float): target after this step's update
		previous_target (float): target before this step's update
		short (bool): True if the pool fell short of its target in the last
			FBA step

	Returns:
		float: the target to use
	"""

	if short and new_target > previous_target:
		return previous_target
	return new_target


def load_enzyme_capacity_groups(path=ENZYME_CAPACITY_GROUPS_FILE):
	"""
	Read the Bar-Even et al. 2011 group of each base reaction ID.

	Returns:
		dict[str, str]: base reaction ID -> group name ('' = no group)
	"""
	groups = {}
	with open(path) as f:
		lines = [l for l in f if not l.startswith('#')]
	for line in lines[1:]:
		rxn, group = [x.strip().strip('"') for x in line.rstrip('\n').split('\t')]
		groups[rxn] = group
	return groups


def load_uncatalyzed_classes(path=ENZYME_CAPACITY_UNCATALYZED_FILE):
	"""
	Read the class of each uncatalyzed base reaction ID.

	Returns:
		dict[str, str]: base reaction ID -> 'spontaneous', 'orphan' or 'other'
	"""
	return load_enzyme_capacity_groups(path)


def select_orphan_reactions(reaction_ids, catalyzed, to_base, classes, stoich,
		exempt_diffusion=True):
	"""
	Uncatalyzed reaction directions whose base reaction is an EcoCyc orphan.

	Args:
		reaction_ids (Iterable[str]): FBA reaction IDs (both directions)
		catalyzed (Set[str]): reactions with at least one catalyst
		to_base (Dict[str, str]): reaction ID -> base reaction ID
		classes (Dict[str, str]): base reaction ID -> class (see
			load_uncatalyzed_classes)
		stoich (Dict[str, Dict[str, float]]): reaction ID -> stoichiometry
		exempt_diffusion (bool): leave out pure-diffusion reactions

	Returns:
		List[str]: orphan reaction IDs, in the given order
	"""
	return [rxn for rxn in reaction_ids
		if rxn not in catalyzed
		and classes.get(to_base.get(rxn, rxn)) == 'orphan'
		and not (exempt_diffusion and is_pure_diffusion(stoich[rxn]))]


def select_spontaneous_reactions(reaction_ids, catalyzed, to_base, classes, stoich,
		exempt_diffusion=True):
	"""
	Uncatalyzed reaction directions whose base reaction EcoCyc marks spontaneous
	(arguments as in select_orphan_reactions).

	Returns:
		List[str]: spontaneous reaction IDs, in the given order
	"""
	return [rxn for rxn in reaction_ids
		if rxn not in catalyzed
		and classes.get(to_base.get(rxn, rxn)) == 'spontaneous'
		and not (exempt_diffusion and is_pure_diffusion(stoich[rxn]))]


def limiting_substrates(stoich, solvents=SUBSTRATE_LIMIT_SOLVENTS):
	"""
	Substrate molecules that limit a spontaneous reaction (see SUBSTRATE_LIMIT).

	Args:
		stoich (Dict[str, float]): reaction stoichiometry
		solvents (Iterable[str]): molecule IDs without a compartment tag that
			are not counted

	Returns:
		List[str]: substrate IDs, each listed once, or twice when consumed with
		a coefficient of 2 or more (empty if only solvents are consumed)
	"""
	out = []
	for met, coeff in sorted(stoich.items()):
		if coeff >= 0 or met.rsplit('[', 1)[0] in solvents:
			continue
		out.extend([met] * (2 if -coeff >= 2 else 1))
	return out


def substrate_allowances(substrate_conc, time_step_s, unimolecular_rate, bimolecular_rate):
	"""
	Free flux per step for each limited reaction (see SUBSTRATE_LIMIT).

	Args:
		substrate_conc (List[np.ndarray[float]]): concentration (mM) of each
			listed substrate of each reaction, as from limiting_substrates
		time_step_s (float): step length (s)
		unimolecular_rate (float): maximum rate per molecule (1/s)
		bimolecular_rate (float): maximum encounter rate (1/(mM x s))

	Returns:
		np.ndarray[float]: allowance per reaction (mM per step)
	"""
	out = np.zeros(len(substrate_conc))
	for i, conc in enumerate(substrate_conc):
		conc = np.sort(np.asarray(conc, dtype=float))
		if conc.size == 1:
			out[i] = unimolecular_rate * conc[0] * time_step_s
		else:
			out[i] = bimolecular_rate * conc[0] * conc[1] * time_step_s
	return out


def standin_copies(catalyst_counts, mode):
	"""
	Stand-in enzyme copy count for reactions with no catalyst.

	Args:
		catalyst_counts (np.ndarray[float]): counts of all catalysts this step
		mode ('median' or float): 'median' for the median count among catalysts
			with at least one copy (0 if none), or a fixed number of copies

	Returns:
		float: stand-in copy count
	"""
	if mode == 'median':
		present = np.asarray(catalyst_counts, dtype=float)
		present = present[present > 0]
		return float(np.median(present)) if present.size else 0.
	return float(mode)


def enzyme_budget_terms(catalysis_matrix, reaction_ids, catalyst_ids, rows, medians,
		reference_kcat):
	"""
	Terms of the shared enzyme budget rows (see SHARE_ENZYME_CAPACITY).

	Each row, flux/(multiple x median) summed over a catalyst's reactions <=
	copies x time step x counts_to_molar, is multiplied by multiple x
	reference_kcat, which leaves reference_kcat/median as each term's
	coefficient.

	Args:
		catalysis_matrix (scipy.sparse matrix): reactions x catalysts, nonzero
			where the catalyst catalyzes the reaction
		reaction_ids (List[str]): reaction ID of each catalysis matrix row
		catalyst_ids (List[str]): catalyst ID of each catalysis matrix column
		rows (np.ndarray[int]): catalysis matrix rows that draw on a budget
			(pure diffusion already left out)
		medians (np.ndarray[float]): group median kcat (1/s) of each of rows
		reference_kcat (float): kcat (1/s) that sets the LP scale of the rows

	Returns:
		List[Tuple[str, str, float]]: (reaction ID, catalyst ID, coefficient)
	"""
	matrix = csr_matrix(catalysis_matrix)
	terms = []
	for row, median in zip(rows, medians):
		for col in matrix.indices[matrix.indptr[row]:matrix.indptr[row + 1]]:
			terms.append((reaction_ids[row], catalyst_ids[col], reference_kcat / median))
	return terms


def shared_budget_setup(catalysis_matrix, reaction_ids, catalyst_ids, rows, medians,
		multiple, weight_per_mm, group_medians):
	"""
	Settings for the shared enzyme budget (see SHARE_ENZYME_CAPACITY).

	Args:
		catalysis_matrix, reaction_ids, catalyst_ids, rows, medians: as in
			enzyme_budget_terms
		multiple (float): GROUP_PENALTY_MULTIPLE
		weight_per_mm (float): GROUP_PENALTY_WEIGHT_PER_MM
		group_medians (Dict[str, float]): GROUP_MEDIAN_KCAT, the largest of which
			sets the LP scale

	Returns:
		Tuple[float, dict]: LP scale of the budget rows (multiple x the largest
		group median), and the entries to add to the FBA objectiveParameters
	"""
	reference_kcat = max(group_medians.values())
	scale = multiple * reference_kcat
	options = {
		'enzymeBudgetTerms': enzyme_budget_terms(catalysis_matrix, reaction_ids,
			catalyst_ids, rows, medians, reference_kcat),
		'enzymeBudgetWeight': weight_per_mm,
		}
	return scale, options


def capacity_penalty_reaction_list(group_reactions, orphan_reactions, share,
		substrate_reactions=()):
	"""
	Reactions that get a per-reaction capacity allowance: the group penalty's
	(unless the shared enzyme budget replaces them), then the orphans', then
	the substrate-limited spontaneous reactions'.
	"""
	group = [] if share else list(group_reactions)
	return group + list(orphan_reactions) + list(substrate_reactions)


def is_pure_diffusion(stoich):
	"""
	True if a reaction only moves one species between compartments: exactly two
	entries, the same molecule (ignoring the compartment tag) with opposite
	coefficients, e.g. {'WATER[p]': -1, 'WATER[c]': 1}.
	"""
	if len(stoich) != 2:
		return False
	(m1, c1), (m2, c2) = stoich.items()
	base = lambda m: m.rsplit('[', 1)[0]
	return base(m1) == base(m2) and m1 != m2 and c1 == -c2


def reverse_pair_indices(reaction_ids):
	"""
	Index pairs (forward, reverse) for reactions present in both directions.
	"""
	idx = {r: i for i, r in enumerate(reaction_ids)}
	pairs = [(idx[r[:-len(REVERSE_TAG)]], i) for i, r in enumerate(reaction_ids)
		if r.endswith(REVERSE_TAG) and r[:-len(REVERSE_TAG)] in idx]
	if not pairs:
		return np.zeros(0, int), np.zeros(0, int)
	f, r = zip(*pairs)
	return np.array(f), np.array(r)


def net_reverse_pairs(fluxes, forward_idx, reverse_idx):
	"""
	Subtract the smaller of each forward/reverse pair from both, so a reaction
	never shows flux in both directions. Net flux per reaction is unchanged.
	"""
	out = np.array(fluxes, dtype=float, copy=True)
	common = np.minimum(out[forward_idx], out[reverse_idx])
	out[forward_idx] -= common
	out[reverse_idx] -= common
	return out


def capacity_upper_bounds(catalyst_totals, counts_to_molar, time_step, kcat_ceiling,
		exempt=None, min_bound=None):
	"""
	Upper flux bounds (CONC_UNITS per step) for catalyzed reactions.

	Args:
		catalyst_totals (np.ndarray[float]): summed catalyst counts per reaction
		counts_to_molar (Unum): conversion from counts to concentration
		time_step (Unum or None): step length (time units)
		kcat_ceiling (float or None): turnover ceiling in 1/s; None means no
			capacity bound (np.inf everywhere, the original behavior)
		exempt (np.ndarray[bool] or None): reactions to leave unbounded
			(np.inf) even when the ceiling is set
		min_bound (float or None): bounds below this (CONC_UNITS per step) are
			set to 0

	Returns:
		np.ndarray[float]: bound per reaction, np.inf where uncapped
	"""
	if kcat_ceiling is None:
		return np.inf * np.ones(len(catalyst_totals))
	if time_step is None:
		raise ValueError('time_step is required when a capacity ceiling is set')
	per_molecule = counts_to_molar.asNumber(CONC_UNITS)
	bounds = (kcat_ceiling * time_step.asNumber(units.s) * per_molecule
		* np.asarray(catalyst_totals, dtype=float))
	if min_bound is not None:
		bounds[bounds < min_bound] = 0.
	if exempt is not None:
		bounds[exempt] = np.inf
	return bounds


def check_metabolite_overdraw(counts_init, counts_after, names, time):
	"""
	Check how far an FBA update would take metabolite counts below zero.

	Args:
		counts_init (ndarray[float]): metabolite counts before the update
		counts_after (ndarray[float]): counts after the update, before
			rounding and clipping at zero
		names (list[str]): metabolite IDs, same order as the counts
		time (float): simulation time (s), for the messages

	Raises:
		InvalidFBASolutionError: if the summed overdraw exceeds
			OVERDRAW_FATAL_FRACTION of all metabolite counts
	"""
	overdraw = np.fmax(-counts_after, 0)
	reportable = (overdraw > OVERDRAW_MIN_COUNTS) & (
		overdraw > OVERDRAW_WARNING_FRACTION * counts_init)
	if not reportable.any():
		return

	order = np.argsort(-overdraw * reportable)
	n_reportable = int(reportable.sum())
	listed = ', '.join(
		f'{names[i]} ({counts_init[i]:.0f} -> {counts_after[i]:.0f})'
		for i in order[:min(n_reportable, 10)])
	total_overdraw = overdraw[reportable].sum()
	total_counts = counts_init.sum()
	message = (f'FBA update at t = {time:.0f} s would take {n_reportable}'
		f' metabolite pools below zero (overdraw {total_overdraw:.3g} of'
		f' {total_counts:.3g} total counts): {listed}')
	if total_overdraw > OVERDRAW_FATAL_FRACTION * total_counts:
		raise InvalidFBASolutionError(message + '. The FBA solution is'
			' invalid (most likely a failed GLPK fallback solve); clipping'
			' it at zero would empty these pools.')
	print(f'Warning: {message}; clipped at zero.')


class Metabolism(wholecell.processes.process.Process):
	""" Metabolism """

	_name = "Metabolism"

	# Constructor
	def __init__(self):

		super(Metabolism, self).__init__()

	# Construct object graph
	def initialize(self, sim, sim_data):
		super(Metabolism, self).initialize(sim, sim_data)

		metabolism = sim_data.process.metabolism

		# Sim options
		self.use_trna_charging = sim._trna_charging
		self.include_ppgpp = not sim._ppgpp_regulation or not self.use_trna_charging or getattr(metabolism, 'force_constant_ppgpp', False)
		self.mechanistic_aa_transport = sim._mechanistic_aa_transport

		# Setup for variant that has a fixed change in ppGpp until a concentration is reached
		if hasattr(sim_data, 'ppgpp_ramp'):
			sim_data.ppgpp_ramp.set_time(sim.time)
			sim_data.growth_rate_parameters.get_ppGpp_conc = sim_data.ppgpp_ramp.get_ppGpp_conc

		# Use information from the environment
		self.get_import_constraints = sim_data.external_state.get_import_constraints
		self.nutrientToDoublingTime = sim_data.nutrient_to_doubling_time
		environment = self._external_states['Environment']

		# Create model to use to solve metabolism updates
		self.model = FluxBalanceAnalysisModel(
			sim_data,
			imports=environment.get_import_molecules(),
			timeline=environment.current_timeline,
			include_ppgpp=self.include_ppgpp,
			)

		# Save constants
		constants = sim_data.constants
		self.nAvogadro = constants.n_avogadro
		self.cellDensity = constants.cell_density

		# Track updated AA concentration targets with tRNA charging
		self.aa_targets = {}
		self.aa_targets_not_updated = {'L-SELENOCYSTEINE[c]'}
		self.aa_names = sim_data.molecule_groups.amino_acids
		# Pools that fell short of their targets in the last FBA step, used
		# by AA_TARGET_HOLD:
		self.aa_target_short = {}
		check_aa_target_hold_settings()

		# Construct views
		self.metabolites = self.bulkMoleculesView(self.model.metaboliteNamesFromNutrients)
		metabolite_idx = {m: i for i, m in enumerate(self.model.metaboliteNamesFromNutrients)}
		self.aa_metabolite_idx = {aa: metabolite_idx[aa] for aa in self.aa_names
			if aa in metabolite_idx}
		self.catalysts = self.bulkMoleculesView(self.model.catalyst_ids)
		self.kineticsEnzymes = self.bulkMoleculesView(self.model.kinetic_constraint_enzymes)
		self.kineticsSubstrates = self.bulkMoleculesView(self.model.kinetic_constraint_substrates)
		self.aas = self.bulkMoleculesView(self.aa_names)

		# Set the priority to a low value
		self.bulkMoleculesRequestPriorityIs(REQUEST_PRIORITY_METABOLISM)

		# Molecules with concentration updates for listener
		self.linked_metabolites = metabolism.concentration_updates.linked_metabolites
		self.concentration_updates = metabolism.concentration_updates
		doubling_time = self.nutrientToDoublingTime.get(
			environment.current_media_id,
			self.nutrientToDoublingTime["minimal"])
		update_molecules = list(self.model.getBiomassAsConcentrations(doubling_time).keys())
		if self.use_trna_charging:
			update_molecules += [aa for aa in self.aa_names if aa not in self.aa_targets_not_updated]
			update_molecules += list(self.linked_metabolites.keys())
		if self.include_ppgpp:
			update_molecules += [self.model.ppgpp_id]
		self.conc_update_molecules = sorted(update_molecules)

		# Amino acids in media for import rates
		self.aa_exchange_names = np.array([
			sim_data.external_state.env_to_exchange_map[aa[:-3]]
			for aa in self.aa_names
			])
		self.aa_environment = self.environmentView([aa[:-3] for aa in self.aa_exchange_names])

		self.removed_aa_uptake = np.array([
			aa in self.aa_targets_not_updated
			for aa in self.aa_exchange_names
			])

	def calculateRequest(self):
		self.metabolites.requestAll()
		self.catalysts.requestAll()
		self.kineticsEnzymes.requestAll()
		self.kineticsSubstrates.requestAll()

	def evolveState(self):
		# Load current state of the sim
		## Get internal state variables
		time_step = self.timeStepSec() * units.s
		metabolite_counts_init = self.metabolites.counts()
		catalyst_counts = self.catalysts.counts()
		kinetic_enzyme_counts = self.kineticsEnzymes.counts()
		kinetic_substrate_counts = self.kineticsSubstrates.counts()
		translation_gtp = self._sim.processes["PolypeptideElongation"].gtp_to_hydrolyze
		cell_mass = self.readFromListener("Mass", "cellMass") * units.fg
		dry_mass = self.readFromListener("Mass", "dryMass") * units.fg

		## Get environment updates
		environment = self._external_states['Environment']
		current_media_id = environment.current_media_id
		unconstrained, constrained = environment.get_exchange_data()

		## Calculate state values
		cellVolume = cell_mass / self.cellDensity
		counts_to_molar = (1 / (self.nAvogadro * cellVolume)).asUnit(CONC_UNITS)

		## Coefficient to convert between flux (mol/g DCW/hr) basis and concentration (M) basis
		coefficient = dry_mass / cell_mass * self.cellDensity * time_step

		## Determine updates to concentrations depending on the current state
		doubling_time = self.nutrientToDoublingTime.get(current_media_id, self.nutrientToDoublingTime["minimal"])
		if self.include_ppgpp:
			# Sim does not include ppGpp regulation so do not update biomass by RNA/protein ratio
			# and include ppGpp concentration as a homeostatic target
			conc_updates = self.model.getBiomassAsConcentrations(doubling_time)
			conc_updates[self.model.ppgpp_id] = self.model.getppGppConc(doubling_time).asUnit(CONC_UNITS)
		else:
			# Sim includes ppGpp regulation so update biomass based on RNA/protein ratio
			# which is controlled by ppGpp and other growth regulation
			rp_ratio = self.readFromListener('Mass', 'rnaMass') / self.readFromListener('Mass', 'proteinMass')
			conc_updates = self.model.getBiomassAsConcentrations(doubling_time, rp_ratio=rp_ratio)

		if self.use_trna_charging:
			reference_conc = self.concentration_updates.concentrations_based_on_nutrients(
				imports=unconstrained.union(constrained), media_id=current_media_id,
				conversion_units=CONC_UNITS)
			conc_updates.update(self.update_amino_acid_targets(counts_to_molar, reference_conc))

		## Converted from units to make reproduction from listener data
		## accurate to model results (otherwise can have floating point diffs)
		conc_updates = {
			met: conc.asNumber(CONC_UNITS)
			for met, conc in conc_updates.items()
			}

		aa_uptake_package = None
		if self.mechanistic_aa_transport:
			aa_in_media = self.aa_environment.import_present()
			aa_in_media[self.removed_aa_uptake] = False
			exchange_rates = (self._sim.processes['PolypeptideElongation'].aa_exchange_rates
				* self.timeStepSec()).asNumber(CONC_UNITS / TIME_UNITS)
			aa_uptake_package = (exchange_rates[aa_in_media], self.aa_exchange_names[aa_in_media], True)

		# Update FBA problem based on current state
		## Set molecule availability (internal and external)
		self.model.set_molecule_levels(metabolite_counts_init, counts_to_molar,
			coefficient, current_media_id, unconstrained, constrained, conc_updates, aa_uptake_package)

		## Set reaction limits for maintenance and catalysts present
		## Dry-mass gain for growth-associated maintenance: the previous
		## step's gain, or the expected gain at the medium's doubling time on
		## the first step. A step that lost dry mass is charged nothing,
		## since a negative charge would make the NGAM lower bound negative.
		dry_mass_growth = self.readFromListener('Mass', 'growth')
		if np.isfinite(dry_mass_growth):
			dry_mass_growth = max(dry_mass_growth, 0.) * units.fg
		else:
			dry_mass_growth = dry_mass * (2**(time_step / doubling_time) - 1)
		gam_atp = (self.model.dark_atp * dry_mass_growth * self.nAvogadro
			* counts_to_molar).asNumber(CONC_UNITS) if GAM_ON_DRY_MASS else 0.
		self.model.set_reaction_bounds(catalyst_counts, counts_to_molar,
			coefficient, translation_gtp, oxygen_available=OXYGEN_ID in unconstrained,
			gam_atp=gam_atp, time_step=time_step)

		## Constrain reactions based on targets
		targets, upper_targets, lower_targets = self.model.set_reaction_targets(kinetic_enzyme_counts,
			kinetic_substrate_counts, counts_to_molar, time_step)

		# Solve FBA problem and update states
		n_retries = 3
		fba = self.model.fba
		fba.solve(n_retries)

		## Internal molecule changes
		delta_metabolites = (1 / counts_to_molar) * (CONC_UNITS * fba.getOutputMoleculeLevelsChange())
		metabolite_counts_after = metabolite_counts_init + delta_metabolites.asNumber()
		check_metabolite_overdraw(metabolite_counts_init, metabolite_counts_after,
			self.model.metaboliteNamesFromNutrients, self.time())
		metabolite_counts_final = np.fmax(stochasticRound(
			self.randomState,
			metabolite_counts_after
			), 0).astype(np.int64)
		self.metabolites.countsIs(metabolite_counts_final)

		## Record which amino acid pools fell short of the targets used in
		## this step, for AA_TARGET_HOLD in the next step:
		self.record_aa_target_shortfalls(metabolite_counts_final)

		## Environmental changes
		exchange_fluxes = CONC_UNITS * fba.getExternalExchangeFluxes()
		converted_exchange_fluxes = (exchange_fluxes / coefficient).asNumber(GDCW_BASIS)
		delta_nutrients = ((1 / counts_to_molar) * exchange_fluxes).asNumber().astype(int)
		environment.molecule_exchange(fba.getExternalMoleculeIDs(), delta_nutrients)

		# Write outputs to listeners
		unconstrained, constrained, uptake_constraints = self.get_import_constraints(
			unconstrained, constrained, GDCW_BASIS)
		time_step_unitless = time_step.asNumber(TIME_UNITS)
		self.writeToListener('FBAResults', 'media_id', current_media_id)
		self.writeToListener('FBAResults', 'conc_updates',
			[conc_updates[m] for m in self.conc_update_molecules])
		self.writeToListener('FBAResults', 'catalyst_counts', catalyst_counts)
		self.writeToListener('FBAResults', 'translation_gtp', translation_gtp)
		self.writeToListener('FBAResults', 'coefficient', coefficient.asNumber(CONVERSION_UNITS))
		self.writeToListener('FBAResults', 'unconstrained_molecules', unconstrained)
		self.writeToListener('FBAResults', 'constrained_molecules', constrained)
		self.writeToListener('FBAResults', 'uptake_constraints', uptake_constraints)
		self.writeToListener("FBAResults", "deltaMetabolites", metabolite_counts_final - metabolite_counts_init)
		reaction_fluxes = fba.getReactionFluxes()
		if CAPACITY_CEILING_KCAT is not None and NET_REVERSE_PAIRS_IN_LISTENER:
			reaction_fluxes = net_reverse_pairs(reaction_fluxes,
				self.model.reverse_forward_idx, self.model.reverse_reverse_idx)
		self.writeToListener("FBAResults", "reactionFluxes", reaction_fluxes / time_step_unitless)
		if self.model.substrate_limit_reactions:
			rxns = self.model.substrate_limit_reactions
			self.writeToListener("FBAResults", "substrate_limit_allowance",
				self.model.substrate_limit_allowances(time_step) / time_step_unitless)
			self.writeToListener("FBAResults", "substrate_limit_excess",
				fba.getCapacityExcess(rxns) / time_step_unitless)
		if self.model.share_enzyme_capacity:
			report = self.model.enzyme_budget_report(catalyst_counts, counts_to_molar, time_step)
			for name, values in report.items():
				self.writeToListener("FBAResults", name, values)
		self.writeToListener("FBAResults", "externalExchangeFluxes", converted_exchange_fluxes)
		self.writeToListener("FBAResults", "objectiveValue", fba.getObjectiveValue())
		self.writeToListener("FBAResults", "shadowPrices", fba.getShadowPrices(self.model.metaboliteNamesFromNutrients))
		self.writeToListener("FBAResults", "reducedCosts", fba.getReducedCosts(fba.getReactionIDs()))
		self.writeToListener("FBAResults", "targetConcentrations", [self.model.homeostatic_objective[mol] for mol in fba.getHomeostaticTargetMolecules()])
		self.writeToListener("FBAResults", "homeostaticObjectiveValues", fba.getHomeostaticObjectiveValues())
		self.writeToListener("FBAResults", "kineticObjectiveValues", fba.getKineticObjectiveValues())
		self.writeToListener("EnzymeKinetics", "metaboliteCountsInit", metabolite_counts_init)
		self.writeToListener("EnzymeKinetics", "metaboliteCountsFinal", metabolite_counts_final)
		self.writeToListener("EnzymeKinetics", "enzymeCountsInit", kinetic_enzyme_counts)
		self.writeToListener("EnzymeKinetics", "countsToMolar", counts_to_molar.asNumber(CONC_UNITS))
		self.writeToListener("EnzymeKinetics", "actualFluxes", fba.getReactionFluxes(self.model.kinetics_constrained_reactions) / time_step_unitless)
		self.writeToListener("EnzymeKinetics", "targetFluxes", targets / time_step_unitless)
		self.writeToListener("EnzymeKinetics", "targetFluxesUpper", upper_targets / time_step_unitless)
		self.writeToListener("EnzymeKinetics", "targetFluxesLower", lower_targets / time_step_unitless)
		self.writeToListener("EnzymeKinetics", "targetAAConc", [self.aa_targets.get(id_, 0) for id_ in self.aa_names])

	def record_aa_target_shortfalls(self, metabolite_counts_final):
		"""
		Records which amino acid pools fell short of the targets used in this
		step, for AA_TARGET_HOLD in the next step. Does nothing when the hold
		is off or tRNA charging is off (targets are not updated then).

		Args:
			metabolite_counts_final (np.ndarray[int]): counts after the FBA
				update, in the order of metaboliteNamesFromNutrients
		"""

		if AA_TARGET_HOLD and self.use_trna_charging:
			self.aa_target_short = aa_target_shortfalls(
				self.aa_targets,
				{aa: metabolite_counts_final[idx] for aa, idx in self.aa_metabolite_idx.items()},
				AA_TARGET_HOLD_REL_TOL, AA_TARGET_HOLD_ABS_COUNTS,
				AA_TARGET_HOLD_EXCLUDED)

	def aa_target_is_held(self, aa):
		"""
		True if AA_TARGET_HOLD should keep this amino acid's target from rising
		this step: its pool fell short in the last FBA step and it is not in
		AA_TARGET_HOLD_EXCLUDED.
		"""

		return (aa not in AA_TARGET_HOLD_EXCLUDED
			and self.aa_target_short.get(aa, False))

	def update_amino_acid_targets(self, counts_to_molar, reference_conc=None):
		"""
		Finds new amino acid concentration targets based on difference in supply
		and number of amino acids used in polypeptide_elongation

		Args:
			counts_to_molar (float with mol/volume units): conversion from counts
				to molar for the current state of the cell
			reference_conc (dict {AA name (str): conc (float in CONC_UNITS)}):
				condition reference concentrations, where targets of amino acids in
				AA_TARGET_MAX_FOLD are held at or below that multiple of their
				reference (no limit if None)

		Returns:
			dict {AA name (str): AA conc (float with mol/volume units)}:
				new concentration targets for each amino acid

		Skips updates to certain molecules defined in self.aa_targets_not_updated:
		- L-SELENOCYSTEINE: rare amino acid that led to high variability when updated

		TODO:
		- remove access to PolypeptideElongation class attribute (aa_count_diff)
		- revisit how targets are built. Each step the target moves by supply
		  minus charging plus degradation release, so it reflects the kinetic
		  supply estimate rather than a measured pool size. The homeostatic
		  term is relative to the target, so a below-target pool is worth
		  1/target per mM. With GLT held near its 1.5x limit, making GLT from
		  2-oxoglutarate, NH4 and NADPH cost much more than its objective
		  value in acetate sims, which is likely why GLT stayed at 0.
		- Note: these moving targets also move metabolites linked to them. SAM
		  is not an AA, but its target is Met's target times a fixed ratio
		  (SAM/Met in the reference concentrations, set once in the ParCa;
		  linked_metabolites.tsv lists the Met-SAM pair and a rationale, but
		  no source for holding SAM at a fixed multiple of Met, as of
		  12/1/26). So every step-to-step move this function makes to Met's
		  target also moves SAM's. When SAM's target drops, the FBA brings SAM
		  down to it by consuming SAM (SAM -> SAH, mostly through CheR now
		  that the uncatalyzed SAM rows are removed, then SAH -> adenine), and
		  each SAM consumed this way loses an adenylate. In acetate sims, this
		  drain was a major source of adenylate loss, which contributed to ATP
		  collapsing in some cells. Removing the reactions that carry this SAM
		  drain doesn't help (the FBA just uses another reaction that consumes
		  SAM), so the likely long-term fix is to stop SAM's target following
		  Met's moving target, especially since the remaining SAM-consuming
		  reactions are real and thus probably shouldn't be removed to fix the
		  issue here.
		- A wound-up target also makes its metabolite cheap to drain for kinetic
		  targets (see the TODO at the kinetic objective weight).
		- Windup can turn the loss of a low-copy enzyme at division into a
		  lineage-ending stall. Example: MetB (O-SUCCHOMOSERLYASE-CPLX, the only
		  route to cystathionine and so to Met) is low-copy in acetate. Its low
		  translation efficiency (0.26 in the kb, about 4x below metL from the
		  same mRNA) sets a low baseline (ParCa expects about 20 per cell at
		  birth in acetate), and acetate sims run at about 0.45x of that (more
		  MetJ binding and lower ppGpp than the ParCa assumed). So, some acetate
		  daughters are born with 0 copies. Met then runs out within minutes,
		  but the supply estimate still reports synthesis while charging is
		  near 0, so Met's target climbs without limit (0.13 mM to 34 mM in
		  52 min and 92 mM by 145 min in one cell) and SAM's target follows it.
		  The FBA sends what Met it can make to SAM, and very little MetB is
		  translated. Same pattern as the earlier pyrE/UTP deadlock.
		  AA_TARGET_MAX_FOLD caps GLT only. AA_TARGET_HOLD (see top of file)
		  is the first attempt at trying to stop this kind of windup for the
		  other AAs by holding a target while its pool is short.
		"""

		count_diff = self._sim.processes['PolypeptideElongation'].aa_count_diff

		if len(self.aa_targets):
			# Targets before this step's update, so AA_TARGET_HOLD can undo
			# increases for pools that fell short in the last FBA step
			previous_targets = dict(self.aa_targets) if AA_TARGET_HOLD else {}

			# Add amino acids released by protein degradation to the targets.
			# The ParCa fits amino acid supply for dilution only and assumes
			# degradation returns the rest of what translation uses. Without
			# this, targets follow supply minus charging only, so FBA makes
			# fewer amino acids by the amount released and the free pool does
			# not rise.
			aa_released = self._sim.processes['ProteinDegradation'].aa_released
			for aa, released in zip(self.aa_names, aa_released):
				if aa not in self.aa_targets_not_updated:
					self.aa_targets[aa] += released

			for aa, diff in count_diff.items():
				if aa in self.aa_targets_not_updated:
					continue
				self.aa_targets[aa] += diff
				if AA_TARGET_HOLD:
					self.aa_targets[aa] = hold_target_increase(self.aa_targets[aa],
						previous_targets[aa], self.aa_target_is_held(aa))
				# TODO (Santiago): Improve targets update
				if self.aa_targets[aa] < 0:
					print(f'Warning: updated amino acid target for {aa} was negative - adjusted to be positive.')
					self.aa_targets[aa] = 1
				# Anti-windup: store the clamped value so the excess does not
				# keep accumulating while the FBA falls short
				if reference_conc is not None and aa in AA_TARGET_MAX_FOLD:
					max_counts = (AA_TARGET_MAX_FOLD[aa] * reference_conc[aa]
						/ counts_to_molar.asNumber(CONC_UNITS))
					self.aa_targets[aa] = min(self.aa_targets[aa], max_counts)

			# Amino acids with no count_diff entry (for ex, an elongation
			# model that returns none) were only moved by degradation release
			# above, so the hold is applied to them here:
			if AA_TARGET_HOLD:
				for aa in previous_targets:
					if aa not in count_diff:
						self.aa_targets[aa] = hold_target_increase(self.aa_targets[aa],
							previous_targets[aa], self.aa_target_is_held(aa))

		# First time step of a simulation so set target to current counts to prevent
		# concentration jumps between generations
		else:
			for aa, counts in zip(self.aa_names, self.aas.total_counts()):
				if aa in self.aa_targets_not_updated:
					continue
				self.aa_targets[aa] = counts

		conc_updates = {aa: counts * counts_to_molar for aa, counts in self.aa_targets.items()}

		# Update linked metabolites that will follow an amino acid
		for met, link in self.linked_metabolites.items():
			conc_updates[met] = conc_updates.get(link['lead'], 0 * counts_to_molar) * link['ratio']

		return conc_updates

class FluxBalanceAnalysisModel(object):
	"""
	Metabolism model that solves an FBA problem with modular_fba.
	"""

	def __init__(self, sim_data, imports=None, timeline=None, include_ppgpp=True):
		# type: (SimulationDataEcoli, Optional[Set[str]], Optional[List[Tuple[float, str]]], bool) -> None
		"""
		Args:
			sim_data: simulation data
			imports: molecule IDs with compartment tag of molecules that can be
				imported into the cell
			timeline: timeline for nutrient changes during simulation
				(time of change, media ID), if None, nutrients for the saved
				condition are set at time 0 (eg. [(0.0, 'minimal')])
			include_ppgpp: if True, ppGpp is included as a concentration target
		"""

		if timeline is None:
			nutrients = sim_data.conditions[sim_data.condition]['nutrients']
			timeline = [(0., nutrients)]
		else:
			nutrients = timeline[0][1]

		if imports is None:
			imports = sim_data.external_state.exchange_data_from_media(nutrients)['importExchangeMolecules']

		# Local sim_data references
		metabolism = sim_data.process.metabolism
		constants = sim_data.constants
		mass = sim_data.mass

		# Load constants
		self.ngam = constants.non_growth_associated_maintenance
		gam = constants.darkATP * mass.cell_dry_mass_fraction
		self.dark_atp = constants.darkATP  # per dry mass
		if GAM_ON_DRY_MASS:
			gam = 0 * gam  # charged in set_reaction_bounds from dry-mass gain

		self.exchange_constraints = metabolism.exchange_constraints

		self._biomass_concentrations = {}  # type: dict
		self.getBiomassAsConcentrations = mass.getBiomassAsConcentrations

		# Include ppGpp concentration target in objective if not handled kinetically in other processes
		self.ppgpp_id = sim_data.molecule_ids.ppGpp
		self.getppGppConc = sim_data.growth_rate_parameters.get_ppGpp_conc

		# go through all media in the timeline and add to metaboliteNames
		metaboliteNamesFromNutrients = set()
		if include_ppgpp:
			metaboliteNamesFromNutrients.add(self.ppgpp_id)
		for time, media_id in timeline:
			exchanges = sim_data.external_state.exchange_data_from_media(media_id)
			metaboliteNamesFromNutrients.update(
				metabolism.concentration_updates.concentrations_based_on_nutrients(
					imports=exchanges['importExchangeMolecules'])
				)
		self.metaboliteNamesFromNutrients = list(sorted(metaboliteNamesFromNutrients))
		exchange_molecules = sorted(sim_data.external_state.all_external_exchange_molecules)
		molecule_masses = dict(zip(exchange_molecules,
			sim_data.getter.get_masses(exchange_molecules).asNumber(MASS_UNITS / COUNTS_UNITS)))

		# Setup homeostatic objective concentration targets
		## Determine concentrations based on starting environment
		conc_dict = metabolism.concentration_updates.concentrations_based_on_nutrients(media_id=nutrients, imports=imports)
		doubling_time = sim_data.condition_to_doubling_time[sim_data.condition]
		conc_dict.update(self.getBiomassAsConcentrations(doubling_time))
		if include_ppgpp:
			conc_dict[self.ppgpp_id] = self.getppGppConc(doubling_time)
		self.homeostatic_objective = dict((key, conc_dict[key].asNumber(CONC_UNITS)) for key in conc_dict)

		## Include all concentrations that will be present in a sim for constant length listeners
		for met in self.metaboliteNamesFromNutrients:
			if met not in self.homeostatic_objective:
				self.homeostatic_objective[met] = 0.

		# Data structures to compute reaction bounds based on enzyme presence/absence
		self.catalyst_ids = metabolism.catalyst_ids
		self.reactions_with_catalyst = metabolism.reactions_with_catalyst

		i = metabolism.catalysis_matrix_I
		j = metabolism.catalysis_matrix_J
		v = metabolism.catalysis_matrix_V
		shape = (i.max() + 1, j.max() + 1)
		self.catalysis_matrix = csr_matrix((v, (i, j)), shape=shape)
		oxygen_inactivated = set(getattr(metabolism, 'oxygen_inactivated_reactions', []))
		self.oxygen_inactivated_mask = np.array([rxn in oxygen_inactivated
			for rxn in self.reactions_with_catalyst], dtype=bool)

		# Function to compute reaction targets based on kinetic parameters and molecule concentrations
		self.get_kinetic_constraints = metabolism.get_kinetic_constraints

		# Remove disabled reactions so they don't get included in the FBA problem setup
		kinetic_constraint_reactions = metabolism.kinetic_constraint_reactions
		constraintsToDisable = metabolism.constraints_to_disable
		self.active_constraints_mask = np.array([(rxn not in constraintsToDisable) for rxn in kinetic_constraint_reactions])
		self.kinetics_constrained_reactions = list(np.array(kinetic_constraint_reactions)[self.active_constraints_mask])

		self.kinetic_constraint_enzymes = metabolism.kinetic_constraint_enzymes
		self.kinetic_constraint_substrates = metabolism.kinetic_constraint_substrates

		# Set solver and kinetic objective weight (lambda)
		# TODO: consider removing kinetic targets from the objective, or
		# removing the amino acid target windup (see update_amino_acid_targets).
		# The homeostatic penalty per mM is 1/target, so when a metabolite's
		# target winds up, protecting it becomes worth very little. If a
		# reaction's kinetic target is narrow (lower = upper, so any deviation
		# is penalized) and following it consumes that metabolite, the kinetic
		# term can then outweigh the homeostatic one, and the FBA may keep
		# draining the metabolite to zero. That can slow growth or kill cells
		# far more than missing a kinetic target probably could. For ex, GdhA's
		# deamination target (metabolism_kinetics.tsv) ran at exactly its
		# target (~41k GLT per step) on every GLT related failure step in
		# acetate, with the GLT target wound up to its cap.
		solver = metabolism.solver
		kinetic_objective_weight = metabolism.kinetic_objective_weight
		kinetic_objective_weight_in_range = metabolism.kinetic_objective_weight_in_range

		# Disable kinetics completely if weight is 0 or specified in file above
		if not USE_KINETICS or kinetic_objective_weight == 0:
			objective_type = 'homeostatic'
			self.use_kinetics = False
			kinetic_objective_weight = 0
		else:
			objective_type = 'homeostatic_kinetics_mixed'
			self.use_kinetics = True

		# Set up FBA solver
		# reactionRateTargets value is just for initialization, it gets reset each timestep during evolveState
		fba_options = {
			"reactionStoich": metabolism.reaction_stoich,
			"externalExchangedMolecules": exchange_molecules,
			"objective": self.homeostatic_objective,
			"objectiveType": objective_type,
			"objectiveParameters": {
					"kineticObjectiveWeight": kinetic_objective_weight,
					'kinetic_objective_weight_in_range': kinetic_objective_weight_in_range,
					"reactionRateTargets": {reaction: 1 for reaction in self.kinetics_constrained_reactions},
					"oneSidedReactionTargets": [],
					},
			"moleculeMasses": molecule_masses,
			"secretionPenaltyCoeff": metabolism.secretion_penalty_coeff, # The "inconvenient constant"--limit secretion (e.g., of CO2)
			"solver": solver,
			"maintenanceCostGAM": gam.asNumber(COUNTS_UNITS / MASS_UNITS),
			"maintenanceReaction": metabolism.maintenance_reaction,
		}
		# Group-based soft capacity penalty (see GROUP_PENALTY_MULTIPLE):
		self.group_penalty_reactions = []
		self.group_penalty_idx = np.zeros(0, int)
		self.group_penalty_median = np.zeros(0)
		if GROUP_PENALTY_MULTIPLE is not None:
			groups = load_enzyme_capacity_groups()
			to_base = metabolism.reaction_id_to_base_reaction_id
			idx, medians, n_grouped = [], [], 0
			for i, rxn in enumerate(metabolism.reactions_with_catalyst):
				if CAPACITY_EXEMPT_DIFFUSION and is_pure_diffusion(metabolism.reaction_stoich[rxn]):
					continue
				group = groups.get(to_base.get(rxn, rxn), '')
				n_grouped += group in GROUP_MEDIAN_KCAT
				idx.append(i)
				medians.append(GROUP_MEDIAN_KCAT.get(group, UNGROUPED_MEDIAN_KCAT))
			self.group_penalty_idx = np.array(idx, int)
			self.group_penalty_median = np.array(medians)
			self.group_penalty_reactions = [metabolism.reactions_with_catalyst[i] for i in idx]
			print('Group capacity penalty: {} reaction directions ({} with a group, the rest'
				' use the overall median)'.format(len(idx), n_grouped))

		# Stand-in capacity for orphan reactions (see ORPHAN_PENALTY_MULTIPLE):
		self.orphan_penalty_reactions = []
		self.orphan_penalty_median = np.zeros(0)
		if ORPHAN_PENALTY_MULTIPLE is not None:
			groups = load_enzyme_capacity_groups() if ORPHAN_USE_GROUP_MEDIANS else {}
			to_base = metabolism.reaction_id_to_base_reaction_id
			self.orphan_penalty_reactions = select_orphan_reactions(
				sorted(metabolism.reaction_stoich), set(metabolism.reactions_with_catalyst),
				to_base, load_uncatalyzed_classes(), metabolism.reaction_stoich,
				CAPACITY_EXEMPT_DIFFUSION)
			self.orphan_penalty_median = np.array([
				GROUP_MEDIAN_KCAT.get(groups.get(to_base.get(rxn, rxn), ''), UNGROUPED_MEDIAN_KCAT)
				for rxn in self.orphan_penalty_reactions])
			print('Orphan stand-in capacity: {} reaction directions'.format(
				len(self.orphan_penalty_reactions)))

		# Substrate limit for spontaneous reactions (see SUBSTRATE_LIMIT)
		self.substrate_limit_reactions = []  # type: List[str]
		self.substrate_limit_substrates = []  # type: List[List[str]]
		if SUBSTRATE_LIMIT:
			spontaneous = select_spontaneous_reactions(
				sorted(metabolism.reaction_stoich), set(metabolism.reactions_with_catalyst),
				metabolism.reaction_id_to_base_reaction_id, load_uncatalyzed_classes(),
				metabolism.reaction_stoich, CAPACITY_EXEMPT_DIFFUSION)
			for rxn in spontaneous:
				substrates = limiting_substrates(metabolism.reaction_stoich[rxn])
				if substrates:
					self.substrate_limit_reactions.append(rxn)
					self.substrate_limit_substrates.append(substrates)
			tracked = set(self.metaboliteNamesFromNutrients)
			n_standin = sum(any(m not in tracked for m in subs)
				for subs in self.substrate_limit_substrates)
			print('Substrate limit: {} spontaneous reaction directions ({} with a stand-in'
				' concentration for at least one substrate, {} with only solvents exempt)'.format(
				len(self.substrate_limit_reactions), n_standin,
				len(spontaneous) - len(self.substrate_limit_reactions)))
		self.index_substrate_limits()

		# Shared enzyme budget (see SHARE_ENZYME_CAPACITY): replaces the
		# per-reaction group allowances, orphans keep theirs
		self.share_enzyme_capacity = SHARE_ENZYME_CAPACITY
		self.enzyme_budget_scale = 1.
		if SHARE_ENZYME_CAPACITY:
			if GROUP_PENALTY_MULTIPLE is None:
				raise ValueError('SHARE_ENZYME_CAPACITY needs GROUP_PENALTY_MULTIPLE to be set')
			self.enzyme_budget_scale, options = shared_budget_setup(
				self.catalysis_matrix, self.reactions_with_catalyst, self.catalyst_ids,
				self.group_penalty_idx, self.group_penalty_median, GROUP_PENALTY_MULTIPLE,
				GROUP_PENALTY_WEIGHT_PER_MM, GROUP_MEDIAN_KCAT)
			fba_options['objectiveParameters'].update(options)

		penalized = capacity_penalty_reaction_list(self.group_penalty_reactions,
			self.orphan_penalty_reactions, SHARE_ENZYME_CAPACITY, self.substrate_limit_reactions)
		if penalized:
			fba_options['objectiveParameters']['capacityPenaltyReactions'] = penalized
			fba_options['objectiveParameters']['capacityPenaltyWeight'] = GROUP_PENALTY_WEIGHT_PER_MM

		self.fba = FluxBalanceAnalysis(**fba_options)

		self.index_enzyme_budgets()
		if SHARE_ENZYME_CAPACITY:
			print('Shared enzyme budget: {} catalysts, {} isozyme flows (group allowances'
				' replaced)'.format(len(self.enzyme_budget_ids), len(self.isozyme_flow_ids)))

		# Pure-diffusion reactions (exempt from the capacity ceiling),
		# forward/reverse pairs for netting listener fluxes, optional flux penalty:
		self.capacity_exempt = np.array([is_pure_diffusion(metabolism.reaction_stoich[r])
			for r in self.reactions_with_catalyst], dtype=bool)
		self.reverse_forward_idx, self.reverse_reverse_idx = reverse_pair_indices(
			self.fba.getReactionIDs())
		if FLUX_PENALTY_PER_MM is not None:
			for rxn in self.fba.getReactionIDs():
				self.fba._solver.setFlowObjectiveCoeff(rxn, FLUX_PENALTY_PER_MM)

		self.metabolite_names = {met: i for i, met in enumerate(self.fba.getOutputMoleculeIDs())}
		self.aa_names_no_location = [x[:-3] for x in sorted(sim_data.amino_acid_code_to_id_ordered.values())]

	def update_external_molecule_levels(self, objective,
			metabolite_concentrations, external_molecule_levels):
		"""
		Limit amino acid uptake to what is needed to meet concentration objective
		to prevent use as carbon source, otherwise could be used as an infinite
		nutrient source.

		Args:
			objective (Dict[str, Unum]): homeostatic objective for internal
				molecules (molecule ID: concentration in counts/volume units)
			metabolite_concentrations (Unum[float]): concentration for each molecule
				in metabolite_names
			external_molecule_levels (np.ndarray[float]): current limits on external
				molecule availability

		Returns:
			external_molecule_levels (np.ndarray[float]): updated limits on external
				molcule availability

		TODO:
			- determine rate of uptake so that some amino acid uptake can
			be used as a carbon/nitrogen source
		"""

		external_exchange_molecule_ids = self.fba.getExternalMoleculeIDs()
		for aa in self.aa_names_no_location:
			if aa + "[p]" in external_exchange_molecule_ids:
				idx = external_exchange_molecule_ids.index(aa + "[p]")
			elif aa + "[c]" in external_exchange_molecule_ids:
				idx = external_exchange_molecule_ids.index(aa + "[c]")
			else:
				continue

			conc_diff = objective[aa + "[c]"] - metabolite_concentrations[self.metabolite_names[aa + "[c]"]].asNumber(CONC_UNITS)
			if conc_diff < 0:
				conc_diff = 0

			if external_molecule_levels[idx] > conc_diff:
				external_molecule_levels[idx] = conc_diff

		return external_molecule_levels

	def set_molecule_levels(self, metabolite_counts, counts_to_molar,
			coefficient, current_media_id, unconstrained, constrained, conc_updates, aa_uptake_package=None):
		"""
		Set internal and external molecule levels available to the FBA solver.

		Args:
			metabolite_counts (np.ndarray[int]): counts for each metabolite with a
				concentration target
			counts_to_molar (Unum): conversion from counts to molar (counts/volume units)
			coefficient (Unum): coefficient to convert from mmol/g DCW/hr to mM basis
				(mass.time/volume units)
			current_media_id (str): ID of current media
			unconstrained (Set[str]): molecules that have unconstrained import
			constrained (Dict[str, units.Unum]): molecules (keys) and their
				limited max uptake rates (values in mol / mass / time units)
			conc_updates (Dict[str, Unum]): updates to concentrations targets for
				molecules (molecule ID: concentration in mmol/L units)
			aa_uptake_package (Tuple[np.ndarray, np.ndarray, Boolean]): packed
				variables needed to set hard external amino acid updatkes
				(uptake rates, amino acid names, force levels)
		"""

		# Update objective from media exchanges
		external_molecule_levels, objective = self.exchange_constraints(
			self.fba.getExternalMoleculeIDs(), coefficient, CONC_UNITS,
			current_media_id, unconstrained, constrained, conc_updates,
			)
		self.fba.update_homeostatic_targets(objective)
		self.homeostatic_objective = objective

		# Internal concentrations
		metabolite_conc = counts_to_molar * metabolite_counts
		self.fba.setInternalMoleculeLevels(metabolite_conc.asNumber(CONC_UNITS))
		if self.substrate_limit_reactions:
			self.tracked_substrate_conc = np.maximum(metabolite_conc.asNumber(CONC_UNITS),
				[objective.get(m, 0.) for m in self.metaboliteNamesFromNutrients])

		# External concentrations
		external_molecule_levels = self.update_external_molecule_levels(
			objective, metabolite_conc, external_molecule_levels)
		self.fba.setExternalMoleculeLevels(external_molecule_levels)

		if aa_uptake_package:
			levels, molecules, force = aa_uptake_package
			self.fba.setExternalMoleculeLevels(levels, molecules=molecules, force=force, allow_export=True)

	def set_reaction_bounds(self, catalyst_counts, counts_to_molar, coefficient,
			gtp_to_hydrolyze, oxygen_available=False, gam_atp=0., time_step=None):
		"""
		Set reaction bounds for constrained reactions in the FBA object.

		Args:
			catalyst_counts (np.ndarray[int]): counts of enzyme catalysts
			counts_to_molar (Unum): conversion from counts to molar (counts/volume units)
			coefficient (Unum): coefficient to convert from mmol/g DCW/hr to mM basis
				(mass.time/volume units)
			gtp_to_hydrolyze (float): number of GTP molecules to hydrolyze to
				account for consumption in translation
			oxygen_available (bool): if True, reactions listed in
				metabolic_reactions_oxygen_inactivated.tsv get an upper bound of 0
			gam_atp (float): growth-associated maintenance ATP for this step
				(CONC_UNITS), added to the fixed NGAM flux when GAM_ON_DRY_MASS
			time_step (Unum or None): length of this step (time units), needed
				only when CAPACITY_CEILING_KCAT, GROUP_PENALTY_MULTIPLE or
				ORPHAN_PENALTY_MULTIPLE is set
		"""

		# Maintenance reactions
		## Calculate new NGAM
		flux = (self.ngam * coefficient).asNumber(CONC_UNITS) + gam_atp
		self.fba.setReactionFluxBounds(
			self.fba._reactionID_NGAM,
			lowerBounds=flux, upperBounds=flux,
			)

		## Calculate GTP usage based on how much was needed in polypeptide
		## elongation in previous step.
		flux = (counts_to_molar * gtp_to_hydrolyze).asNumber(CONC_UNITS)
		self.fba.setReactionFluxBounds(
			self.fba._reactionID_polypeptideElongationEnergy,
			lowerBounds=flux, upperBounds=flux,
			)

		# Set hard upper bounds constraints based on enzyme presence
		# (infinite upper bound) or absence (upper bound of zero)
		catalyst_totals = self.catalysis_matrix.dot(catalyst_counts)
		reaction_bounds = capacity_upper_bounds(catalyst_totals, counts_to_molar,
			time_step, CAPACITY_CEILING_KCAT,
			exempt=self.capacity_exempt if CAPACITY_EXEMPT_DIFFUSION else None,
			min_bound=CAPACITY_MIN_BOUND_MM)
		no_rxn_mask = catalyst_totals == 0
		reaction_bounds[no_rxn_mask] = 0

		if GROUP_PENALTY_MULTIPLE is not None:
			if time_step is None:
				raise ValueError('time_step is required when GROUP_PENALTY_MULTIPLE is set')
			if self.share_enzyme_capacity:
				self.fba.setEnzymeBudgets(self.enzyme_budget_ids,
					self.enzyme_budgets(catalyst_counts, counts_to_molar, time_step))
			else:
				allowances = (GROUP_PENALTY_MULTIPLE * self.group_penalty_median
					* catalyst_totals[self.group_penalty_idx]
					* time_step.asNumber(units.s) * counts_to_molar.asNumber(CONC_UNITS))
				self.fba.setCapacityAllowances(self.group_penalty_reactions, allowances)

		if ORPHAN_PENALTY_MULTIPLE is not None:
			if time_step is None:
				raise ValueError('time_step is required when ORPHAN_PENALTY_MULTIPLE is set')
			copies = standin_copies(catalyst_counts, ORPHAN_STANDIN_COPIES)
			allowances = (ORPHAN_PENALTY_MULTIPLE * self.orphan_penalty_median * copies
				* time_step.asNumber(units.s) * counts_to_molar.asNumber(CONC_UNITS))
			self.fba.setCapacityAllowances(self.orphan_penalty_reactions, allowances)

		if self.substrate_limit_reactions:
			if time_step is None:
				raise ValueError('time_step is required when SUBSTRATE_LIMIT is set')
			self.fba.setCapacityAllowances(self.substrate_limit_reactions,
				self.substrate_limit_allowances(time_step))

		if oxygen_available:
			reaction_bounds[self.oxygen_inactivated_mask] = 0
		self.fba.setReactionFluxBounds(self.reactions_with_catalyst,
			upperBounds=reaction_bounds, raiseForReversible=False)

	def index_substrate_limits(self):
		"""
		Position of each limited substrate among the tracked metabolites, or -1
		for a substrate with no pool (it uses SUBSTRATE_STANDIN_CONC_MM).
		"""
		index = {m: i for i, m in enumerate(self.metaboliteNamesFromNutrients)}
		self.substrate_limit_idx = [np.array([index.get(m, -1) for m in subs], int)
			for subs in self.substrate_limit_substrates]
		self.tracked_substrate_conc = None

	def substrate_limit_allowances(self, time_step):
		"""
		Allowance (mM per step) of each substrate-limited reaction, from the
		levels stored by set_molecule_levels, which must be called first.
		"""
		if self.tracked_substrate_conc is None:
			raise ValueError('set_molecule_levels must be called before the substrate limit is set')
		levels = np.append(self.tracked_substrate_conc, SUBSTRATE_STANDIN_CONC_MM)
		conc = [levels[idx] for idx in self.substrate_limit_idx]  # -1 picks the stand-in
		return substrate_allowances(conc, time_step.asNumber(units.s),
			SUBSTRATE_LIMIT_UNIMOLECULAR_RATE, SUBSTRATE_LIMIT_BIMOLECULAR_RATE)

	def index_enzyme_budgets(self):
		"""
		Catalysts with a shared budget and the isozyme flows, as built in
		self.fba (empty when SHARE_ENZYME_CAPACITY is off).
		"""
		catalyst_index = {c: i for i, c in enumerate(self.catalyst_ids)}
		self.enzyme_budget_ids = self.fba.getEnzymeBudgetIDs()  # type: List[str]
		self.enzyme_budget_catalyst_idx = np.array(
			[catalyst_index[c] for c in self.enzyme_budget_ids], int)
		self.isozyme_flow_ids = self.fba.getIsozymeFlowIDs()  # type: List[Tuple[str, str]]

	def enzyme_budgets(self, catalyst_counts, counts_to_molar, time_step):
		"""
		Each budgeted catalyst's budget for this step, copies x time step x
		counts_to_molar, in LP units (multiplied by enzyme_budget_scale, see
		SHARE_ENZYME_CAPACITY).

		Returns:
			np.ndarray[float]: budget per catalyst in enzyme_budget_ids order
		"""
		copies = np.asarray(catalyst_counts, dtype=float)[self.enzyme_budget_catalyst_idx]
		return (self.enzyme_budget_scale * copies * time_step.asNumber(units.s)
			* counts_to_molar.asNumber(CONC_UNITS))

	def enzyme_budget_report(self, catalyst_counts, counts_to_molar, time_step):
		"""
		Shared enzyme budget results for the FBAResults listener, per second so
		they match reactionFluxes.

		Returns:
			dict[str, np.ndarray[float]]:
				'enzyme_budget': copies x counts_to_molar (mM of enzyme), the budget
					divided by the step length
				'enzyme_budget_use': sum over the catalyst's reactions of
					flux (mM/s) / (GROUP_PENALTY_MULTIPLE x group median), the mM of
					enzyme that flux needs at that rate
				'enzyme_budget_excess': use above the budget (mM of enzyme), the
					penalized part
				'enzyme_budget_flux': flux the catalyst carries (mM/s), from the
					solver's split
				'isozyme_fluxes': flux of each isozyme flow (mM/s), in
					isozyme_flow_ids order
		"""
		dt = time_step.asNumber(units.s)
		to_enzyme = 1. / (self.enzyme_budget_scale * dt)
		ids = self.enzyme_budget_ids
		copies = np.asarray(catalyst_counts, dtype=float)[self.enzyme_budget_catalyst_idx]
		return {
			'enzyme_budget': copies * counts_to_molar.asNumber(CONC_UNITS),
			'enzyme_budget_use': self.fba.getEnzymeBudgetUse(ids) * to_enzyme,
			'enzyme_budget_excess': self.fba.getEnzymeBudgetExcess(ids) * to_enzyme,
			'enzyme_budget_flux': self.fba.getEnzymeBudgetFluxes(ids) / dt,
			'isozyme_fluxes': self.fba.getIsozymeFlows() / dt,
			}

	def set_reaction_targets(self, kinetic_enzyme_counts,
			kinetic_substrate_counts, counts_to_molar, time_step):
		# type: (np.ndarray, np.ndarray, units.Unum, units.Unum) -> Tuple[np.ndarray, np.ndarray, np.ndarray]
		"""
		Set reaction targets for constrained reactions in the FBA object.

		Args:
			kinetic_enzyme_counts (np.ndarray[int]): counts of enzymes used in
				kinetic constraints
			kinetic_substrate_counts (np.ndarray[int]): counts of substrates used
				in kinetic constraints
			counts_to_molar: conversion from counts to molar (float with counts/volume units)
			time_step: current time step (float with time units)

		Returns:
			mean_targets (np.ndarray[float]): mean target for each constrained reaction
			upper_targets (np.ndarray[float]): upper target limit for each constrained reaction
			lower_targets (np.ndarray[float]): lower target limit for each constrained reaction
		"""

		if self.use_kinetics:
			enzyme_conc = counts_to_molar * kinetic_enzyme_counts
			substrate_conc = counts_to_molar * kinetic_substrate_counts

			## Set target fluxes for reactions based on their most relaxed constraint
			reaction_targets = self.get_kinetic_constraints(enzyme_conc, substrate_conc)

			## Calculate reaction flux target for current time step
			targets = (time_step * reaction_targets).asNumber(CONC_UNITS)[
				self.active_constraints_mask, :]
			lower_targets = targets[:, 0]
			mean_targets = targets[:, 1]
			upper_targets = targets[:, 2]

			## Set kinetic targets only if kinetics is enabled
			self.fba.set_scaled_kinetic_objective(time_step.asNumber(units.s))
			self.fba.setKineticTarget(
				self.kinetics_constrained_reactions, mean_targets,
				lower_targets=lower_targets, upper_targets=upper_targets)
		else:
			lower_targets = np.zeros(len(self.kinetics_constrained_reactions))
			mean_targets = np.zeros(len(self.kinetics_constrained_reactions))
			upper_targets = np.zeros(len(self.kinetics_constrained_reactions))

		return mean_targets, upper_targets, lower_targets
