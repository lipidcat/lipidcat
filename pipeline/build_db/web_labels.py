"""Display labels for the Lipid CAT web app.

The reference DB keeps ~200 raw ``chemical_class`` strings and long, family-level
``structural_name`` values. The web app needs short, stable labels. This module only
adds display text: the raw class and the full name are always shipped next to it.
"""
from __future__ import annotations

import re

# ---------------------------------------------------------------------------
# Categories (order = order in the filter menu)
# ---------------------------------------------------------------------------
CATEGORIES: list[tuple[str, str]] = [
    ("antioxidant", "Antioxidant"),
    ("hals", "UV stabilizer (HALS)"),
    ("plasticizer", "Plasticizer"),
    ("slip", "Fatty amide / slip agent"),
    ("amine", "Alkylamine / antistatic"),
    ("clarifier", "Clarifier"),
    ("polyolefin", "Polyolefin oligomer"),
    ("siloxane", "Siloxane (PDMS)"),
    ("surfactant", "Polyether / surfactant"),
    ("lipid", "Fatty acid / glyceride"),
    ("cluster", "Salt cluster"),
    ("solvent", "Solvent background"),
    ("other", "Other"),
    ("predicted", "Predicted class only"),
    ("unannotated", "Unknown"),
]

# First match wins. Patterns are tested on the lower-cased raw class.
_RULES: list[tuple[str, str]] = [
    ("unannotated", r"^unannotated|^unclassified|^putative fatty-alcohol ethoxylate c6e6"),
    ("solvent", r"^solvent background"),
    ("predicted", r" \| "),
    ("cluster", r"salt_|_salt|formate cluster"),
    ("siloxane", r"pdms|siloxane"),
    ("hals", r"_hals"),
    ("clarifier", r"clarifier"),
    ("slip", r"^plastic_amide_and_irgafos"),
    ("antioxidant", r"antioxidant|irganox|plastic_stabilizer|alkylphenol"),
    ("plasticizer", r"plasticizer|plastic_organophosphate"),
    ("surfactant", r"surfactant|polymer_peg|sorbitan"),
    ("polyolefin", r"polyolefin|polypropylene"),
    ("amine", r"alkylimidazole|oxy_alkylamine|alkylamine_oxide|^plastic_alkylamine$|"
              r"saturated_alkylamine|ethoxylated_alkylamine|alkanolamine$|industrial_amine"),
    ("slip", r"fatty_amide|alkanolamide|alkylamine_amide|fatty_acyl|fatty_acid_ester"),
    ("lipid", r"triacylglycerol|endogenous lipid mimic|endogenous_lipid_mimic|"
              r"fatty_acid_fa|monoacylglycerol|steroid_endogenous|sterol_"),
    ("other", r"methylphosphonate|urea_additive|styrenic|alkylaromatic|aromatic_ester|lactone|"
              r"cyclic_hydrocarbon|anhydride|paraben|fragrance|synthetic_amide|dialkyl ketone"),
]
_COMPILED = [(code, re.compile(pat)) for code, pat in _RULES]


def category_of(raw_class: str) -> str:
    """Map one raw ``chemical_class`` string to a category code. Raises if unmapped."""
    text = (raw_class or "").strip().lower()
    if not text:
        return "unannotated"
    for code, pat in _COMPILED:
        if pat.search(text):
            return code
    raise KeyError(f"chemical_class has no web category: {raw_class!r}")


# ---------------------------------------------------------------------------
# Short names. (prefix of the full name, short name). First match wins.
# ---------------------------------------------------------------------------
SHORT_NAMES: list[tuple[str, str]] = [
    # family-level names shared by many features
    ("Long-Chain Fatty Amides, N-Acyl/Ethoxylated Amines", "Long-chain fatty amide / amine"),
    ("High-MW C_nH_{2n+3}NO Alkylamine Oxides", "Alkylamine oxide / ethoxylated amine wax"),
    ("High-MW C22-C43 C_nH_{2n+3}NO Oxy-Alkylamine", "Oxy-alkylamine / hydroxylamine wax"),
    ("N-Alkyl Fatty Amides (C17-C44)", "N-alkyl fatty amide / trialkylamine"),
    ("N-Alkyl Imidazoles", "N-alkyl imidazole / aryl amine"),
    ("HALS (2,2,6,6-Tetramethylpiperidine", "Hindered amine light stabilizer"),
    ("HALS / hindered-piperidine polyamine", "HALS polyamine"),
    ("2,2,6,6-Tetramethylpiperidin-4-yl fatty amide", "HALS fatty amide"),
    ("2,2,6,6-Tetramethylpiperidin-4-yl acrylate", "HALS acrylate degradant"),
    ("Hindered Phenolic Antioxidant", "Hindered phenol antioxidant"),
    ("DMDBS / Millad 3988", "DMDBS-related"),
    ("1,3:2,4-Bis(3,4-dimethylbenzylidene)", "DMDBS (Millad 3988)"),
    ("Bis(dimethylbenzylidene/ethylbenzylidene)sorbitol", "DMDBS (Millad 3988)"),
    ("Alkylphenol / butyl- or pentyl-phenolic ether", "Alkylphenol / phenolic ether"),
    ("Alkylphenol / phenolic ether", "Alkylphenol / phenolic ether"),
    ("Irgafos 168 / Aryl Phosphite", "Aryl phosphite / phosphate antioxidant"),
    ("Oxygenated Fatty Esters", "Oxygenated fatty ester"),
    ("Oxidized Polyolefin Aliphatic Ketones", "Oxidized polyolefin ketone / aldehyde"),
    ("Oxidized Polypropylene (+42.047 Da C3H6)", "Oxidized polypropylene oligomer"),
    ("Oxidized polypropylene", "Oxidized polypropylene oligomer"),
    ("Fatty-hydroxyamide-capped PP", "Hydroxyamide-capped PP oligomer"),
    ("Fatty-amide-associated PP/PE", "Amide-associated PP/PE oligomer"),
    ("Stearamide/behenamide-associated PP/PE", "Amide-associated PP/PE oligomer"),
    ("High-MW polyolefin/amide oligomer", "Polyolefin / amide oligomer"),
    ("C24H49NO fatty amide", "C24H49NO fatty amide / alkylamine"),
    ("C19H36O2 unsaturated fatty acid", "C19H36O2 fatty acid ester"),
    ("C17H32O2 unsaturated fatty acid", "C17H32O2 fatty acid ester"),
    ("C20H39NO2 fatty alkanolamide", "C20H39NO2 fatty alkanolamide"),
    ("C20H41NO2 fatty alkanolamide", "C20H41NO2 fatty alkanolamide"),
    ("C20H42O2 branched polyolefin", "C20H42O2 polyolefin diol"),
    ("C20H40O branched unsaturated", "C20H40O polyolefin wax alcohol"),
    ("C20H40O oxygenated polyolefin", "C20H40O polyolefin wax alcohol"),
    ("C24H47NO monounsaturated fatty amide", "C24H47NO fatty amide"),
    ("C22H41NO diunsaturated fatty amide", "C22H41NO fatty amide"),
    ("C20H41NO fatty amide", "C20H41NO fatty amide / ethoxylated amine"),
    ("Long-chain saturated oxy-alkylamine / amine oxide", "Long-chain amine oxide antistatic"),
    ("Long-chain C31H65NO oxy-alkylamine", "Long-chain amine oxide antistatic"),
    ("Long-chain C18-alkylamino-propanol", "C18-alkylamino-propanol / amine oxide"),
    ("Long-chain C17-alkyl dimethylamine oxide", "C17-alkyl dimethylamine oxide"),
    ("Long-chain C15-alkyl dimethylamine oxide", "C15-alkyl dimethylamine oxide"),
    ("Long-chain unsaturated aliphatic ketone", "Unsaturated long-chain ketone / aldehyde"),
    ("Long-chain N-alkyl fatty amide", "Long-chain N-alkyl fatty amide"),
    ("Long-chain N-alkyl/oxo fatty amide", "Long-chain N-alkyl fatty amide"),
    ("Long-chain N,N-dimethyl alkylamine oxide", "Long-chain dimethylamine oxide"),
    ("Long-chain C28H57NO", "Long-chain N-alkyl fatty amide"),
    ("Long-chain C27H55NO", "Long-chain N-alkyl fatty amide"),
    ("Long-chain fatty-amide / fatty-ester", "Fatty amide / ester lubricant"),
    ("Long-chain secondary fatty amide", "Long-chain secondary fatty amide"),
    ("Long-chain ethoxylated/hydroxylated fatty amide", "Ethoxylated fatty amide"),
    ("Alkylbenzene, Tetralone, Indanyl", "Alkylbenzene / styrenic oligomer"),
    ("Polyethylene Glycol (PEG 6-25", "PEG / PEGylated surfactant"),
    ("Fatty-Alcohol Ethoxylate Nonionic", "Fatty alcohol ethoxylate"),
    ("Irganox 3114 Isocyanurate", "Irganox 3114 degradant / slip amide"),
    ("High-MW Polydimethylsiloxane (PDMS)", "PDMS oligomer"),
    ("Polydimethylsiloxane siloxane", "PDMS oligomer"),
    ("Saturated C16-C25 Aliphatic Alkylamines", "Saturated alkylamine / amine oxide"),
    ("Unsaturated C16-C24 Aliphatic Alkylamine", "Unsaturated alkylamine"),
    ("Trialkylamine / C24H51N", "C24H51N trialkylamine"),
    ("Unsaturated C13-C22 fatty-acyl", "Unsaturated fatty-acyl slip agent"),
    ("Dehydrated C22:1 fatty-acyl", "Erucaldehyde-related leachable"),
    ("Axygen Alkyl-, Propoxylated-", "Alkyl methylphosphonate"),
    # single compounds with an awkward full name
    ("(2-tert-Butylphenyl) bis(2,4-di-tert-butylphenyl) phosphate", "De-tBu oxidized Irgafos 168"),
    ("Bis(tert-butylphenyl) (di-tert-butylphenyl) phosphate", "Di-de-tBu oxidized Irgafos 168"),
    ("Tris(2,4-di-tert-butylphenyl) phosphate", "Oxidized Irgafos 168"),
    ("Alcanox 240 / Oxidized Irgafos 168", "Oxidized Irgafos 168"),
    ("Oxidized Irgafos 168 [Tris(2,4-di-tert-butylphenyl) phosphate] [2M+NH4]+", "Oxidized Irgafos 168 dimer"),
    ("Oxidized Irgafos 168", "Oxidized Irgafos 168"),
    ("Bis(2,4-di-tert-butylphenyl) phosphite / hydrogen phosphite", "Bis(2,4-di-tert-butylphenyl) phosphite"),
    ("Aminated / dialkylamino bis(di-tert-butylphenyl) phosphite", "Aminated aryl phosphite"),
    ("De-tert-butylated mono-oxidized Irgafos 126", "Irgafos 126 degradant"),
    ("1,3,5-Tris(2,2-dimethylpropionylamino)benzene", "Irgaclear XT 386"),
    ("Dehydro (-H2) Irgaclear XT 386", "Dehydro-Irgaclear XT 386"),
    ("Oxidized (+O) Irgaclear XT 386", "Oxidized Irgaclear XT 386"),
    ("Methylated (+CH2) Irgaclear XT 386", "Methylated Irgaclear XT 386"),
    ("Monochloro des-pivaloyl Irgaclear", "Chloro-des-pivaloyl Irgaclear XT 386"),
    ("Irgaclear XT 386-related", "Irgaclear XT 386 derivative"),
    ("1,3-Bis[(3,5-di-tert-butyl-4-hydroxyphenyl)methyl]-1,3,5-triazinane", "De-alkylated Irganox 3114"),
    ("1,3-Bis[(3,5-ditert-butyl-4-hydroxyphenyl)methyl]-5-methyl", "Methyl Irganox 3114 degradant"),
    ("Antioxidant 3114", "Irganox 3114"),
    ("Oxidized Irganox 3114", "Oxidized Irganox 3114"),
    ("Irganox 1010 [Pentaerythritol", "Irganox 1010"),
    ("Irganox 1010FF", "Irganox 1010"),
    ("Methyl 3-(3,5-di-tert-butyl-4-hydroxyphenyl)propionate", "Metilox (Irganox 1076 degradant)"),
    ("3-(3,5-Di-tert-butyl-4-hydroxyphenyl)propanal", "Hindered phenol propanal degradant"),
    ("Hydroxylated 3-(3,5-di-tert-butyl", "Hydroxylated hindered phenol degradant"),
    ("3,5-Di-tert-butyl-4-hydroxybenzaldehyde", "BHT-CHO"),
    ("1-(3,5-Di-tert-butyl-4-hydroxyphenyl)ethanone", "BHT-acetyl"),
    ("2,6-ditert-butyl-4-[(2Z,4Z)", "Bis-phenol antioxidant (putative)"),
    ("4-[4-[2,3-Bis(3,5-ditert-butyl", "Quinone methide antioxidant (putative)"),
    ("Hydrolyzed Sumilizer GP", "Hydrolyzed Sumilizer GP"),
    ("Didodecyl 3,3'-thiodipropionate sulfoxide", "Oxidized DLTDP"),
    ("Didodecyl 3,3'-thiodipropionate", "DLTDP"),
    ("Triethylammonium adduct [M+TEA+H]+ of P0012", "Tetra-tert-butyl stabilizer, TEA adduct"),
    ("Alkylated aryl carbonyls (C11H14O", "Alkylated aryl carbonyl / amine"),
    ("Alkylated aromatic amine", "Alkylated aromatic amine"),
    ("Di(2-ethylhexyl) phthalate", "DEHP"),
    ("DEHA [", "DEHA"),
    ("Tributyl acetylcitrate", "ATBC"),
    ("BTAC-228", "BTAC-228 (behentrimonium)"),
    ("2-[2-(2-tetradecoxyethoxy)ethoxy]", "C14E3 fatty alcohol ethoxylate"),
    ("Sorbitan monopalmitate", "Sorbitan monopalmitate (Span 40)"),
    ("Sorbitan monostearate", "Sorbitan monostearate (Span 60)"),
    ("Arachidamide (NAH 20:0) ESI proton-bound", "Arachidamide dimer"),
    ("Fatty-amide heterodimer", "Fatty amide heterodimer"),
    ("N,N-Didodecyl-1-dodecanamine", "Tridodecylamine"),
    ("N,N-Dihexadecylacetamide", "N,N-Dihexadecylacetamide"),
    ("N-(2-Hydroxyethyl)docosenamide", "N-(2-Hydroxyethyl)docosenamide"),
    ("Hexitol", "Hexitol (clarifier hydrolysate)"),
    ("Sodium stearate", "Sodium stearate cluster"),
    ("Calcium/Sodium stearate-formate ESI cluster [5*HCOONa", "Sodium formate cluster"),
    ("Calcium/Sodium stearate", "Ca/Na stearate cluster"),
    ("Calcium/Sodium Stearate", "Ca/Na stearate cluster"),
    ("Sodium formate", "Sodium formate cluster"),
    ("Ethoxylate-derived PEG oligomer", "PEG oligomer (in-source fragment)"),
    ("Unconfirmed (Paper P0071", "Unconfirmed (paper: PPG 6)"),
    ("Unconfirmed (Paper P0072", "Unconfirmed (paper: PPG 12)"),
    ("Estradiol / C18H24O2", "C18H24O2 estradiol isomer"),
    ("Galaxolidone", "Galaxolidone"),
    ("Putative Erucic acid", "Erucic acid (putative)"),
    ("Cholesteryl ester / Cholesterol in-source", "Cholesterol fragment"),
    # lipid shorthand
    ("FA 16:1 (Palmitoleic", "FA 16:1 (Palmitoleic acid)"),
    ("FA 18:1;O", "FA 18:1;O (EpOME)"),
    ("FA 18:0 (Stearic acid [M-H2O+H]+", "FA 18:0 (Stearic acid)"),
    ("FA 18:1 (Oleic acid [M-H2O+H]+", "FA 18:1 (Oleic acid)"),
    ("MG 16:0 [M-H2O+H]+ mass-mimic", "MG 16:0 mass-mimic"),
    ("MG 18:0 [M-H2O+H]+ mass-mimic", "MG 18:0 mass-mimic"),
    ("DG 36:0 in-source fragment", "DG 36:0 fragment"),
    ("NAH 18:1 isomer", "NAH 18:1 isomer (Elaidamide)"),
    ("oleic acid", "Oleic acid"),
    ("stearic acid", "Stearic acid"),
]

_ETHOXYLATE = re.compile(r"^((?:Steareth|Ceteth|Laureth)-\d+)\b")
_LIPID = re.compile(r"^((?:FA|MG|DG|TG|NAH) \d+:\d+)\s*(?:\(([^()\[\]]+)\))?")


# One display name per substance: the DB lists some lipids with and without shorthand.
_SAME = {
    "Stearic acid": "FA 18:0 (Stearic acid)",
    "Oleic acid": "FA 18:1 (Oleic acid)",
    "Myristamide": "NAH 14:0 (Myristamide)",
    "Palmitamide": "NAH 16:0 (Palmitamide)",
    "Stearamide": "NAH 18:0 (Stearamide)",
    "Erucamide": "NAH 22:1 (Erucamide)",
}


def short_name(full: str) -> str:
    """Short display name. Equal substances get equal names."""
    short = _shorten(full)
    return _SAME.get(short, short)


def _shorten(full: str) -> str:
    name = (full or "").strip()
    if not name:
        return ""
    for prefix, short in SHORT_NAMES:
        if name.startswith(prefix):
            return short
    m = _LIPID.match(name)
    if m:
        core, syn = m.group(1), (m.group(2) or "")
        syn = re.split(r" / |, ", syn)[0].strip()
        # keep a trivial name, drop acyl compositions such as 16:0_18:0_18:0
        if syn and not re.search(r"\d+:\d+|mimic", syn):
            return f"{core} ({syn})"
        return core
    m = _ETHOXYLATE.match(name)
    if m:
        return m.group(1)
    name = name.replace("_", " ")
    # drop one trailing "(...)" or "[...]" group that follows a real name
    m = re.match(r"^(.{4,}?)\s+[\[(].*[\])]\+?$", name)
    if m:
        name = m.group(1)
    return name.strip()
