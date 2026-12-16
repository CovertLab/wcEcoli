#! /usr/bin/env python
"""
Builds enzyme_capacity_groups.tsv (in this folder), which gives each reaction a
metabolic group from Bar-Even et al. 2011 (Biochemistry 50:4402). The optional group
penalty in models/ecoli/processes/metabolism.py uses it to pick each reaction's median
kcat.

How a reaction gets its group:
- Each EcoCyc pathway class gets a group from the rules in group_rules.py.
- A pathway gets the most central group among its classes.
- A reaction gets the most central group among its pathways. The paper does the same
  for reactions that belong to several modules.
- The group is left blank if none of the reaction's pathways has one.
- Reactions in enzyme_capacity_group_overrides.tsv use the group given there instead.

Inputs (exported from EcoCyc with the queries in each file's header):
- ecocyc_reaction_pathways.tsv: the pathways each reaction is in
- ecocyc_pathway_classes.tsv: the classes each pathway belongs to

Set by hand:
- enzyme_capacity_group_overrides.tsv: groups for single reactions, with the reason for each

Reactions are listed by the base IDs that the ParCa uses, so the sim can look them up.

EcoCyc lists some pathways only on the steps of an overall reaction, so a new overall
reaction in the flat files may get no group and need a row in the overrides file.

Rerun this after changing group_rules.py, any of these files, or the metabolic reactions in
the flat files. Run from the repo root:
    python reconstruction/ecoli/scripts/enzyme_capacity/build_enzyme_capacity_groups.py
"""

import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from group_rules import group_of  # noqa: E402

FLAT = os.path.join(HERE, '..', '..', 'flat')
OVERRIDES = os.path.join(HERE, 'enzyme_capacity_group_overrides.tsv')
OUTPUT = os.path.join(HERE, 'enzyme_capacity_groups.tsv')
GROUPS = ['Central-CE', 'Central-AFN', 'Intermediate', 'Secondary']


def read_tsv(path):
	with open(path) as f:
		lines = [l for l in f if not l.startswith('#')]
	return list(csv.DictReader(lines, delimiter='\t'))


def species(stoich):
	"""Species names in a stoichiometry, without compartment tags."""
	return {re.sub(r'\[.*\]$', '', m) for m in stoich}


def ecocyc_reaction_id(rxn_id, stoich):
	"""EcoCyc reaction frame ID behind a model row ID (variant rows name their substrates)."""
	rxn_id = re.sub(r'\[CC[OI]-[A-Z-]+\]', '', rxn_id)
	if '//' not in rxn_id:
		return rxn_id
	names = species(stoich)
	left = rxn_id.split('//')[0]
	for i, ch in enumerate(left):
		if ch == '-' and all(s in names for s in left[i + 1:].split('/')):
			return left[:i]
	return rxn_id


def parca_base_id(rxn_id):
	"""Base reaction ID as derived by the ParCa (Metabolism.extract_reactions)."""
	if rxn_id[-1] != '.':
		return rxn_id
	split = rxn_id[:-1].split('.')
	return '.'.join(split[:-1])[:-int(split[-1])]


def main():
	reaction_pathways = {}
	# TODO (mia): check that it is ok to push the two files read below, since they are
	# exported from EcoCyc. They are not in the repo for now, so rerunning this script
	# needs a new export with these BioVelo queries:
	# - ecocyc_reaction_pathways.tsv (columns "reaction" and "pathway"):
	#   [(x^FRAME-ID, p^FRAME-ID) : x <- ecoli^^reactions, p <- x^IN-PATHWAY]
	# - ecocyc_pathway_classes.tsv (columns "pathway" and "class"):
	#   [(p^FRAME-ID, c) : p <- ecoli^^pathways, c <- p^PARENT-CLASSES]
	for row in read_tsv(os.path.join(HERE, 'ecocyc_reaction_pathways.tsv')):
		reaction_pathways.setdefault(row['reaction'], set()).add(row['pathway'])
	pathway_classes = {}
	for row in read_tsv(os.path.join(HERE, 'ecocyc_pathway_classes.tsv')):
		pathway_classes.setdefault(row['pathway'], set()).add(row['class'])

	def pathway_group(pathway):
		groups = [group_of(c) for c in pathway_classes.get(pathway, ())]
		groups = [g for g in groups if g not in (None, 'UNMATCHED')]
		return min(groups) if groups else None

	def reaction_group(ecocyc_id):
		pathways = [p for p in reaction_pathways.get(ecocyc_id, ()) if p in pathway_classes]
		groups = [g for g in (pathway_group(p) for p in pathways) if g is not None]
		return GROUPS[min(groups)] if groups else ''

	rows = read_tsv(os.path.join(FLAT, 'metabolic_reactions.tsv'))
	rows += read_tsv(os.path.join(FLAT, 'metabolic_reactions_added.tsv'))
	removed = {row['id'] for row in read_tsv(os.path.join(FLAT, 'metabolic_reactions_removed.tsv'))}
	rows = [row for row in rows if row['id'] not in removed]
	out = {}
	for row in rows:
		base = parca_base_id(row['id'])
		group = reaction_group(ecocyc_reaction_id(row['id'], json.loads(row['stoichiometry'])))
		previous = out.get(base, '')
		if previous and group:
			group = min(previous, group, key=GROUPS.index)
		out[base] = group or previous

	for row in read_tsv(OVERRIDES):
		base, group = row['base_reaction_id'], row['group']
		if base not in out:
			raise ValueError(f'{base} in the overrides file is not a reaction in the model')
		if group and group not in GROUPS:
			raise ValueError(f'{base} in the overrides file has an unknown group: {group}')
		out[base] = group

	with open(OUTPUT, 'w') as f:
		f.write('# Bar-Even et al. 2011 (Biochemistry 50:4402) metabolic group for each base reaction ID\n')
		f.write('# (ParCa base IDs). Built by reconstruction/ecoli/scripts/enzyme_capacity/\n')
		f.write('# build_enzyme_capacity_groups.py from EcoCyc pathway classes, with the rules in\n')
		f.write('# group_rules.py (modeled on the paper\'s Table S2) and the groups set by hand in\n')
		f.write('# enzyme_capacity_group_overrides.tsv. Blank = no group (the penalty uses the\n')
		f.write('# overall median).\n')
		f.write('"base_reaction_id"\t"group"\n')
		for base in sorted(out):
			f.write(f'"{base}"\t"{out[base]}"\n')
	print(f'Wrote {OUTPUT}: {len(out)} base reaction IDs, {sum(1 for g in out.values() if g)} with a group')


if __name__ == '__main__':
	main()
