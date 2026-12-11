from rdkit import Chem
from rdkit.Chem import AllChem

SOLVENTS = {
    "Water": {"eps": 80.1, "type": "polar_protic"},
    "Methanol": {"eps": 32.6, "type": "polar_protic"},
    "Ethanol": {"eps": 24.6, "type": "polar_protic"},
    "Acetone": {"eps": 20.7, "type": "polar_aprotic"},
    "DMSO": {"eps": 47.2, "type": "polar_aprotic"},
    "Acetonitrile": {"eps": 37.5, "type": "polar_aprotic"},
    "Ether": {"eps": 4.33, "type": "nonpolar"},
    "Hexane": {"eps": 1.89, "type": "nonpolar"}
}

NUCLEOPHILES = ["Ammonia", "Hydroxide", "Cyanide", "Chloride", "Bromide", "Iodide", "Methanol", "Ethanol", "Water"]
TEMPERATURES = ["Low", "Normal", "High"]

FALLBACK_NUCS = {
    "ammonia": "N",
    "hydroxide": "[OH-]",
    "cyanide": "[C-]#N",
    "chloride": "[Cl-]",
    "bromide": "[Br-]",
    "iodide": "[I-]",
    "water": "O",
    "methanol": "CO",
    "ethanol": "CCO"
}

# ------------------ Helpers ------------------
def best_leaving_group(mol):
    priority = {"I": 4, "Br": 3, "Cl": 2, "F": 1}
    lgs = [a for a in mol.GetAtoms() if a.GetSymbol() in priority and a.GetDegree() == 1
           and a.GetNeighbors()[0].GetSymbol() == "C"
           and a.GetNeighbors()[0].GetHybridization() == Chem.HybridizationType.SP3]
    if lgs:
        return max(lgs, key=lambda a: priority[a.GetSymbol()])
    # Alcohol substitution is only schematic and assumes leaving-group activation.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "O" and atom.GetDegree() == 1 and atom.GetTotalNumHs() > 0:
            nbr = atom.GetNeighbors()[0]
            if nbr.GetSymbol() == "C" and nbr.GetHybridization() == Chem.HybridizationType.SP3:
                return atom
    return None

def stability_score(atom):
    deg = sum(1 for n in atom.GetNeighbors() if n.GetSymbol()=="C")
    score = deg
    for n in atom.GetNeighbors():
        if n.GetIsAromatic(): score +=2
        if any(b.GetBondType()==Chem.BondType.DOUBLE for b in n.GetBonds()): score +=1
    return score

def rearrangements(mol, idx):
    atom = mol.GetAtomWithIdx(idx)
    curr_score = stability_score(atom)
    sites = [(idx, "no shift", curr_score, None)]
    for nbr in atom.GetNeighbors():
        if nbr.GetSymbol() != "C" or nbr.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        donor = nbr.GetIdx()
        score = stability_score(nbr)
        if nbr.GetNumImplicitHs() and score > curr_score:
            sites.append((donor, "hydride shift", score, None))
        # Moving an alkyl group costs the donor one carbon neighbour.
        if score - 1 > curr_score:
            seen = set()
            ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
            for bond in nbr.GetBonds():
                group = bond.GetOtherAtom(nbr)
                if (group.GetIdx() != idx and group.GetSymbol() == "C"
                        and bond.GetBondType() == Chem.BondType.SINGLE
                        and not bond.IsInRing() and ranks[group.GetIdx()] not in seen):
                    sites.append((donor, "alkyl shift", score - 1, group.GetIdx()))
                    seen.add(ranks[group.GetIdx()])
    return sites

def library_donor(smiles):
    """Resolve one modeled donor, retaining the charge of the active ion."""
    if not isinstance(smiles,str) or not 0<len(smiles)<=512:
        raise ValueError("Choose a nucleophile structure from the library.")
    mol=Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms()>80:
        raise ValueError("The nucleophile must have a valid structure of up to 80 atoms.")
    fragments=[m for m in Chem.GetMolFrags(mol,asMols=True)
               if Chem.MolToSmiles(m) not in ("[Na+]","[K+]","[Li+]")]
    if len(fragments)!=1:
        raise ValueError("Select a single donor or its sodium, potassium or lithium salt.")
    mol=fragments[0]
    known=Chem.MolToSmiles(mol)
    if known in FALLBACK_NUCS.values():
        idx=next((a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()<0 or a.GetSymbol() in ("O","N")),0)
        return mol,idx
    patterns=["[O-,S-;X1;!$(*~[C,S,P]=[O,S])]","[N;X3;+0;!$(N~[C,S,P]=[O,N,S]);!$(N~[!#6])]","[O,S;X2;H1;+0;!$(*~C=[O,S])]"]
    sites=set()
    for pattern in patterns:
        sites.update(i for (i,) in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)))
    if len(sites)!=1 or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("This model needs one identifiable donor site, such as an amine, alcohol, alkoxide or thiolate. Select a different library entry.")
    return mol,sites.pop()


def products(substrate_smiles, nuc_smiles, rearr=False, donor_index=None):
    mol = Chem.MolFromSmiles(substrate_smiles)
    if mol is None: return []
    lg = best_leaving_group(mol)
    if lg is None: return []
    c = next((n for n in lg.GetNeighbors() if n.GetSymbol()=="C"), None)
    if c is None: return []
    ci, li = c.GetIdx(), lg.GetIdx()

    em = Chem.EditableMol(mol)
    em.RemoveAtom(li)
    core = em.GetMol()
    if li<ci: ci-=1
    Chem.SanitizeMol(core)

    nuc = Chem.MolFromSmiles(nuc_smiles)
    if nuc is None: return []
    attach_candidates = [a.GetIdx() for a in nuc.GetAtoms() if a.GetSymbol() in ("N","O","S")] or [0]
    if nuc_smiles in ("C#N", "[C-]#N"):
        attach_candidates = [next(a.GetIdx() for a in nuc.GetAtoms() if a.GetSymbol() == "C")]
    if donor_index is not None:
        attach_candidates=[donor_index]
    targets = [(ci, "no shift", stability_score(c), None)]
    if rearr: targets = rearrangements(core,ci)

    out=[]
    for target_idx, shift, score, group in targets:
        combo = Chem.CombineMols(core,nuc)
        em2 = Chem.EditableMol(combo)
        if group is not None:
            em2.RemoveBond(target_idx, group)
            em2.AddBond(ci, group, Chem.BondType.SINGLE)
        em2.AddBond(target_idx, core.GetNumAtoms()+attach_candidates[0], Chem.BondType.SINGLE)
        prod = em2.GetMol()
        if group is not None:
            prod.SetIntProp("migratingAtom", group + int(group >= li))
        donor = prod.GetAtomWithIdx(core.GetNumAtoms() + attach_candidates[0])
        # Bond formation consumes a lone pair. Neutral water/alcohols form
        # oxonium adducts; anionic nucleophiles become neutral.
        donor.SetFormalCharge(donor.GetFormalCharge() + 1)
        center = prod.GetAtomWithIdx(target_idx)
        if rearr:
            prod.GetAtomWithIdx(ci).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        else:
            original_order = [n.GetIdx() for n in c.GetNeighbors()]
            swaps = len(original_order) - 1 - original_order.index(li)
            if swaps % 2 == 0:
                center.InvertChirality()
        try: Chem.SanitizeMol(prod)
        except ValueError: continue
        out.append((prod,shift,score))
    return out or []

def elimination_products(substrate_smiles):
    """Enumerate distinct alkene connectivities and retain their reactant atom indices."""
    mol = Chem.MolFromSmiles(substrate_smiles)
    if mol is None:
        return []
    lg = best_leaving_group(mol)
    if lg is None or lg.GetSymbol() not in ("F", "Cl", "Br", "I") or lg.GetDegree() != 1:
        return []
    alpha = lg.GetNeighbors()[0]
    if alpha.GetSymbol() != "C" or alpha.GetHybridization() != Chem.HybridizationType.SP3:
        return []
    results = {}
    for beta in alpha.GetNeighbors():
        if beta.GetSymbol() != "C" or beta.GetHybridization() != Chem.HybridizationType.SP3 or not beta.GetTotalNumHs():
            continue
        alkene = Chem.RWMol(mol)
        ai, bi = alpha.GetIdx(), beta.GetIdx()
        alkene.GetBondBetweenAtoms(ai, bi).SetBondType(Chem.BondType.DOUBLE)
        for idx in (ai, bi):
            alkene.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        beta_copy = alkene.GetAtomWithIdx(bi)
        if beta_copy.GetNumExplicitHs():
            beta_copy.SetNumExplicitHs(beta_copy.GetNumExplicitHs() - 1)
        alkene.RemoveAtom(lg.GetIdx())
        Chem.SanitizeMol(alkene)
        alkene.SetIntProp("alpha", ai)
        alkene.SetIntProp("beta", bi)
        results.setdefault(Chem.MolToSmiles(alkene), alkene)
    return list(results.values())

# ------------------ Prediction ------------------
def score_substitution(smiles, solvent_name, nuc_strength, temp="Normal"):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: return None, None, "", False
    lg_atom = best_leaving_group(mol)
    if lg_atom is None: return None, mol, "", False

    sol = SOLVENTS.get(solvent_name)
    if not sol: return None, mol, "", False
    eps, stype = sol["eps"], sol["type"]
    c = next((n for n in lg_atom.GetNeighbors() if n.GetSymbol()=="C"), None)
    if c is None: return None, mol, "", False
    deg = sum(1 for n in c.GetNeighbors() if n.GetSymbol()=="C")

    factors = []
    reasons = [
        "A methyl center leaves the backside accessible for attack.",
        "A primary center leaves the backside accessible for attack.",
        "A secondary center permits backside attack and offers some carbocation stabilization.",
        "A tertiary center stabilizes positive charge and blocks ordinary SN2 backside attack.",
    ]
    factors.append((reasons[min(deg,3)], {2:1,3:3}.get(deg,0), {0:3,1:3,2:1}.get(deg,0)))
    allylic = any(n.GetAtomicNum()==6 and any(
        bond.GetBondType()==Chem.BondType.DOUBLE and bond.GetOtherAtom(n).GetAtomicNum()==6
        for bond in n.GetBonds()) for n in c.GetNeighbors())
    benzylic = any(n.GetIsAromatic() for n in c.GetNeighbors())
    if allylic or benzylic:
        factors.append(("Adjacent pi bonding stabilizes the carbocation by resonance.",3,1))
    if eps >= 15:
        factors.append((f"The dielectric rule for {solvent_name} favors charge separation.",
                        3 if eps>=50 else 2 if eps>=30 else 1,0))
    elif eps < 10:
        factors.append((f"The low dielectric constant of {solvent_name} disfavors ionization.",0,1))
    if stype == "polar_protic":
        factors.append(("A polar protic solvent stabilizes separated ions.",1,0))
    elif stype == "polar_aprotic":
        factors.append(("In a polar aprotic solvent anionic nucleophiles can attack more readily.",0,1))
    if nuc_strength=="strong":
        factors.append(("The selected strong nucleophile favors direct attack.",0,2))
    elif nuc_strength=="weak":
        factors.append(("The weak nucleophile setting gives the ionization pathway more weight.",1,0))
    sn1=sum(f[1] for f in factors)
    sn2=0 if deg==3 else sum(f[2] for f in factors)
    total=sn1+sn2 or 1
    scores={"SN1":100*sn1/total,"SN2":100*sn2/total,"E1/E2":50 if temp=="High" else 0}
    explanation=" ".join(f"{reason} (SN1 +{one}, SN2 +{two})." for reason,one,two in factors)
    if deg==3:
        explanation+=" The tertiary-site exclusion overrides the SN2 points."
    explanation+=f" Final substitution points: SN1 {sn1}, SN2 {sn2}."
    return scores, mol, explanation, allylic

def predict(smiles, solvent_name, nuc_strength, temp="Normal"):
    scores, mol, _, _ = score_substitution(smiles, solvent_name, nuc_strength, temp)
    return scores, mol


BENZENE_RING = Chem.MolFromSmarts("c1:c:c:c:c:c:1")


def has_benzene_ring(mol):
    return mol.HasSubstructMatch(BENZENE_RING)


def aromatic_strokes(mol):
    """Pick one Kekulé drawing and the ring interior for each extra stroke."""
    rings = mol.GetRingInfo().AtomRings()
    drawing = Chem.Mol(mol)
    Chem.Kekulize(drawing, clearAromaticFlags=True)
    strokes = []
    for bond in mol.GetBonds():
        if not bond.GetIsAromatic() or drawing.GetBondWithIdx(bond.GetIdx()).GetBondType() != Chem.BondType.DOUBLE:
            continue
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        ring = min((r for r in rings if a in r and b in r), key=len)
        strokes.append((a, b, ring))
    return strokes


def model(mol):
    if mol is None:
        raise ValueError("Invalid structure")
    mol = Chem.AddHs(Chem.Mol(mol))
    settings = AllChem.ETKDGv3()
    settings.randomSeed = 182
    if AllChem.EmbedMolecule(mol, settings) < 0:
        settings.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, settings) < 0:
            raise ValueError("Conformer generation failed")
    atoms = [a.GetSymbol() for a in mol.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    return atoms, mol.GetConformer().GetPositions(), bonds
