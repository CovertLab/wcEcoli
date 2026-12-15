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

The groups are modeled on the paper's Table S2:
- Central-CE: core carbon and energy pathways only
- Central-AFN: amino acids, fatty acids and nucleotides
- Intermediate: lipids other than fatty acids, the cell envelope, sugar nucleotides,
  cofactors, and sulfur, nitrogen and phosphorus assimilation
- Secondary: polyamines, isoprenoids, selenium, and specialized or xenobiotic products
- Unassigned: respiratory complexes (type "x" in Table S2), except where EcoCyc also
  lists the reaction in a pathway that has a group (e.g. succinate dehydrogenase, in
  the TCA cycle)

Pathways that break down non-core sugars and other carbon sources (e.g. xylose or
glycerol) are not covered by Table S2. They are placed in Intermediate for now because
they feed central metabolism. This may be too strict in a sim that grows on one of
these carbon sources, since these reactions would then carry the main carbon supply.
If so, consider moving them to unassigned, which uses the higher overall median kcat.

TODO (mia): fix before the next group-penalty test:
- ATP synthase (ATPSYN-RXN) should be unassigned, as in Table S2, but these rules put it
  in Central-CE (median kcat 79/s instead of the overall 13.7/s). Its EcoCyc pathway
  (PWY-7980) has the parent class "Generation of Precursor Metabolites and Energy",
  which matches the Central-CE rule. Its penalty allowance is likely about 6x too high currently.
- Some overall reactions get no group because EcoCyc lists the pathway only on their
  steps, not on the overall reaction. They probably should be moved to
  different classifications. Known issues:
  - RXN-14047 (aconitase, TCA cycle) is unassigned, but its steps are Central-CE, so its
    allowance is almost 6x lower than theirs (13.7/s vs 79/s).
  - GLUTAMATESYN-RXN (glutamate synthase, GltBD) and TRYPSYN-RXN (tryptophan synthase,
    TrpAB) are unassigned, but their sub reaction steps are Central-AFN.
  - RXN-13163 (3-isopropylmalate isomerase, LeuCD) should be Central-AFN. Its two
    half-steps are now both in metabolic_reactions_removed.tsv.
  - TRYPTOPHAN-RXN (tryptophanase, TnaA) is unassigned, but its first step (RXN-15578)
    is Secondary.
  - + probalby more. Check for other reactions slipping through the cracks here.
    Need to review each one, since a step shared by several overall reactions
    can suggest the wrong group.
"""
import re
# Search pattern for amino acid names (| means "or"), used in the Central-AFN rule.
# Includes the 20 standard amino acids and ornithine, an arginine precursor.
# Selenocysteine is left out because an earlier rule puts it in Secondary.
AA = r'alanine|arginine|asparagine|aspartate|cysteine|glutamate|glutamine|glycine|histidine|isoleucine|leucine|lysine|methionine|phenylalanine|proline|serine|threonine|tryptophan|tyrosine|valine|ornithine'
RULES = [
    # unassigned: generic classes and energy-transducing complexes
    (None, r'trna-uridine|superpathway|signal transduction|electron transfer|respiration|hydrogen production|methanogenesis|chemoautotrophic|trna (?!.*queuosine)|protein modification|nucleic acid|metabolic cluster|^pathways$|^biosynthesis$|^degradation/utilization/assimilation|^other biosynthesis$|metabolite activation|metabolite inactivation|polymeric compound degradation|macromolecule|^reactions'),
    # specific exceptions taken from Table S2
    (3, r'abscisic|bioluminescence|chlorinated|phenylethylamine|steroid|l-tyrosine degradation|l-tryptophan degradation|selenium|selenocysteine|isoprenoid|terpen|carotenoid|farnesyl|polyprenyl|sterol|gibberellin|putrescine|spermidine|polyamine|\bamines?\b|taurine'),
    (2, r'acetylneuraminate|acetylglucosamine|aldaric|aldonic|uronic|inorganic nutrient|acid resistance|sugar nucleotide|udp-|cmp-3-deoxy|methionine salvage|thioadenosine|4-aminobutanoate|gaba|glucuronate|glycosylation|beta alanine|&beta; alanine|cdp-diacylglycerol|cardiolipin|phosphatidyl|phospholipid'),
    (1, r's-adenosyl|l-methionine'),
    # Central-CE core
    (0, r'glycolysis|gluconeogenesis|pentose phosphate|entner|tca cycle|citric acid|glyoxylate|pyruvate|fermentation|generation of precursor metabolites|calvin|co<sub>2</sub> fixation|carbon fixation|acetyl-coa biosynthesis'),
    # Central-AFN
    (1, AA + r'|amino acid|chorismate|3-dehydroquinate|fatty acid|beta-oxidation|palmit|dodecenoate|nucleotide|nucleoside|nucleobase|purine|pyrimidine|ump biosynthesis|adenine|guanine|uracil|urate|allantoin'),
    # Secondary: specialized and xenobiotic
    (3, r'secondary metabolite|alkaloid|flavonoid|phenylpropanoid|antibiotic|toxin|hormone|phytoalexin|aromatic compound|xenobiotic|siderophore|detoxification|phenolic|nitro|chloro|triazine|phenylacetate|lignan|tannin|olefin|hydrocarbon|chlorophyll|autoinducer|signaling molecule|metabolic regulator|neurotransmitter|pigment|other amino acid|nonproteinogenic'),
    # Intermediate: cofactors, envelope, other carbon sources, S/N/P/Fe
    (2, r'cofactor|vitamin|quinol|quinone|naphthoate|hydroxybenzoate|aminobenzoate|heme|porphyrin|uroporphyrinogen|tetrapyrrole|cobalamin|folate|thiamin|thiazole|riboflavin|flavin|nad |nad$|coenzyme|pantothen|biotin|8-amino-7-oxononanoate|lipoate|molybdenum|pyridoxal|glutathione|c1 compound|one-carbon|single carbon|carrier|reductant|thioredoxin|queuosine|cytochrome <i>c</i> biogenesis|lipid|lipopolysaccharide|peptidoglycan|muropeptide|cell wall|cell structure|polysaccharide|glycan|sugar|carbohydrate|monosaccharide|disaccharide|lactose|galactose|xylose|arabinose|mannose|fucose|rhamnose|galactarate|glucarate|galacturonate|ribitol|xylitol|mannitol|arabinitol|alditol|glycerol|cyclitol|sulfoquinovose|ascorbate|carnitine|betaine|ethanol|glycolate|propanoate|methylcitrate|succinate degradation|sulfur|sulfide|sulfate|nitrogen|nitrate|phosphon|phosphorus|phosphate|ammonia|iron|reactive oxygen|carboxylic acid|organic solute|osmoprotectant|storage|glycogen|trehalose|amide|amidine|alcohol|aldehyde|ketone|degradation/utilization/assimilation - other'),
]
def group_of(name):
    n = name.lower()
    for g, pat in RULES:
        if re.search(pat, n):
            return g
    return 'UNMATCHED'
