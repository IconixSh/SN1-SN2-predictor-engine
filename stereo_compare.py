import json
import sys
from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from route_planner import resolve
from web_predict import drawing


def describe(value):
    mol=resolve(value)
    if mol.GetStereoGroups():
        raise ValueError("Choose one absolute configuration instead of a mixture or relative stereo group.")
    info=Chem.FindPotentialStereo(mol)
    if any(str(s.type) not in ("Atom_Tetrahedral","Bond_Double") for s in info):
        raise ValueError("This comparison supports tetrahedral centres and alkene E/Z geometry.")
    unspecified=any(str(s.specified)!="Specified" for s in info)
    mirror=Chem.Mol(mol)
    for atom in mirror.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW,Chem.ChiralType.CHI_TETRAHEDRAL_CW):
            atom.InvertChirality()
    canonical=Chem.MolToSmiles(mol)
    reflected=Chem.MolToSmiles(mirror)
    graph=Chem.Mol(mol)
    Chem.RemoveStereochemistry(graph)
    choices=[]
    if unspecified:
        opts=StereoEnumerationOptions(onlyUnassigned=True,maxIsomers=8,unique=True)
        choices=[Chem.MolToSmiles(m) for m in EnumerateStereoisomers(mol,options=opts)]
    centers=Chem.FindMolChiralCenters(mol,includeUnassigned=True,useLegacyImplementation=False)
    return dict(smiles=canonical,graph=Chem.MolToSmiles(graph),image=drawing(mol),choices=choices,
                mirror=None if unspecified else reflected, mirrorImage=None if unspecified else drawing(mirror),
                centers=[f"{mol.GetAtomWithIdx(i).GetSymbol()} {i+1}: {tag}" for i,tag in centers])


def compare(data):
    a=describe(data["a"])
    b=describe(data["b"]) if data.get("b","").strip() else None
    if b and a["graph"]!=b["graph"]:
        reason="Different molecular graphs. Enantiomers must have identical connectivity and isotope composition."
    elif a["choices"] or (b and b["choices"]):
        reason="Configuration is unspecified. Select a stereoisomer below to test a definite pair."
    elif not b:
        reason=("A distinct mirror image exists. Inverting every tetrahedral centre preserves connectivity and alkene geometry."
                if a["smiles"]!=a["mirror"] else "The mirror image is superimposable. This structure has no distinct tetrahedral enantiomer.")
    elif a["smiles"]==b["smiles"]:
        reason="Identical stereoisomers. The two structures are superimposable."
        if a["centers"] and a["mirror"]==a["smiles"]:
            reason+=" Internal symmetry also makes this molecule superimposable on its mirror image."
    elif a["mirror"]==b["smiles"]:
        reason="Enantiomers. The structures are distinct and reflecting every tetrahedral centre of A gives B."
    else:
        reason="Diastereomers. The structures have the same connectivity and different configurations, but reflecting A does not give B."
    return dict(a=a,b=b,reason=reason)


if __name__=="__main__":
    try:print(json.dumps(compare(json.load(sys.stdin))))
    except (KeyError,TypeError,ValueError) as exc:print(json.dumps({"error":str(exc)}))
