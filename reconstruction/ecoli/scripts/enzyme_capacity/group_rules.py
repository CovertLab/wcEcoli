"""
Assigns each EcoCyc pathway class to a metabolic group from Bar-Even et al. 2011
(Biochemistry 50:4402).

Groups:
- 0 = Central-CE (CE = carbohydrate and energy metabolism)
- 1 = Central-AFN (AFN = amino acid, fatty acid and nucleotide metabolism)
- 2 = Intermediate
- 3 = Secondary
- None = unassigned

How the rules work:
- RULES (below) is an ordered list. Each rule is a group and a set of keywords.
- A class name matches a rule if it contains any of that rule's keywords.
- group_of() checks the rules from top to bottom and returns the group of the first
  rule that matches, so the order matters when a name fits more than one rule. For
  example, "Pyruvate Fermentation to Ethanol" contains "pyruvate" (Central-CE) and
  "ethanol" (Intermediate), and gets Central-CE because that rule comes first.
- The keywords only cover classes of pathways in the model, so a reaction from a new
  pathway may need a new keyword. A class that matches no rule gets no group.

The groups are modeled on the paper's Table S2:
- Central-CE: core carbon and energy pathways only
- Central-AFN: amino acids, fatty acids and nucleotides
- Intermediate: lipids other than fatty acids, the cell envelope, sugar nucleotides,
  cofactors, and sulfur, nitrogen and phosphorus assimilation
- Secondary: polyamines, isoprenoids, selenium, and specialized or xenobiotic products
- Unassigned: respiratory complexes (type "x" in Table S2), except where EcoCyc also
  lists the reaction in a pathway that has a group (e.g. succinate dehydrogenase, in
  the TCA cycle)

Pathways that break down other carbon sources (e.g. glycerol) are placed in
Intermediate for now because they feed central metabolism, although Table S2 does not list
them. This may be too strict in a sim that grows on one of these carbon sources, since
these reactions would then carry the main carbon supply. If so, consider moving them to
unassigned, which uses the higher overall median kcat. The main xylose and arabinose steps
are an exception, since Table S2 lists them as Central-CE.

Some reactions are set by hand instead of by these rules (e.g. ATP synthase, and overall
reactions that EcoCyc lists only through their steps). Those are in
enzyme_capacity_group_overrides.tsv, with the reason for each override listed.
"""
import re
# Search pattern for amino acid names (| means "or"), used in the Central-AFN rule.
# Includes the 20 standard amino acids and ornithine, an arginine precursor.
# Selenocysteine is left out because an earlier rule puts it in Secondary.
AA = r'alanine|arginine|asparagine|aspartate|cysteine|glutamate|glutamine|glycine|histidine|isoleucine|leucine|lysine|methionine|phenylalanine|proline|serine|threonine|tryptophan|tyrosine|valine|ornithine'
RULES = [
    # unassigned: generic classes and energy-transducing complexes
    (None, r'trna-uridine|superpathway|signal transduction|electron transfer|respiration|hydrogen production|protein modification|nucleic acid|metabolic cluster|^degradation/utilization/assimilation|metabolite activation|polymeric compound degradation'),
    # Below are specific exceptions, mostly from Table S2. These come first because later rules would
    # match some of them on another word (e.g. "selenocysteine" contains "cysteine").
    # Secondary: polyamines, isoprenoids, selenocysteine, taurine and phenylethylamine
    # (phenylethylamine is not in Table S2)
    (3, r'phenylethylamine|selenocysteine|methylerythritol|farnesyl|polyprenyl|putrescine|spermidine|polyamine|taurine'),
    (2, r'acetylneuraminate|acetylglucosamine|aldonic|uronic|acid resistance|sugar nucleotide|udp-|cmp-3-deoxy|thioadenosine|4-aminobutanoate|glucuronate|&beta; alanine|cdp-diacylglycerol|cardiolipin|phosphatidyl|phospholipid'),
    # (Stickland reactions are amino acid breakdown, so they go here before "fermentation"
    # below can match them)
    (1, r'l-methionine|stickland'),
    # Central-CE core
    (0, r'glycolysis|gluconeogenesis|pentose phosphate|entner|tca cycle|pyruvate|fermentation|generation of precursor metabolites|acetyl-coa biosynthesis'),
    # Central-AFN
    (1, AA + r'|amino acid|chorismate|3-dehydroquinate|fatty acid|palmit|dodecenoate|nucleotide|nucleoside|purine|pyrimidine|ump biosynthesis|adenine|guanine|uracil|urate|allantoin'),
    # Secondary: specialized and xenobiotic
    (3, r'secondary metabolite|antibiotic|aromatic compound|siderophore|detoxification|phenolic|nitro|phenylacetate|autoinducer|signaling molecule|metabolic regulator'),
    # Intermediate: cofactors, envelope, other carbon sources, S/N/P/Fe
    (2, r'cofactor|vitamin|quinol|naphthoate|hydroxybenzoate|aminobenzoate|heme|porphyrin|uroporphyrinogen|cobalamin|folate|thiamin|thiazole|flavin|nad |coenzyme|pantothen|biotin|8-amino-7-oxononanoate|lipoate|molybdenum|carrier|reductant|thioredoxin|queuosine|cytochrome <i>c</i> biogenesis|lipid|lipopolysaccharide|peptidoglycan|muropeptide|polysaccharide|glycan|sugar|carbohydrate|monosaccharide|disaccharide|lactose|galactose|xylose|arabinose|mannose|fucose|rhamnose|galactarate|glucarate|galacturonate|ribitol|xylitol|mannitol|arabinitol|alditol|glycerol|sulfoquinovose|ascorbate|carnitine|betaine|ethanol|glycolate|propanoate|methylcitrate|succinate degradation|sulfur|sulfide|sulfate|nitrate|phosphon|phosphate|ammonia|reactive oxygen|carboxylic acid|glycogen|trehalose|amide|alcohol|aldehyde'),
]
def group_of(name):
    n = name.lower()
    for g, pat in RULES:
        if re.search(pat, n):
            return g
    return 'UNMATCHED'
