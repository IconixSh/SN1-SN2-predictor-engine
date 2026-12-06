import base64
import json
import sys
from urllib.parse import quote
from urllib.request import urlopen

from rdkit.Chem.Draw import rdMolDraw2D
from chemistry import (Chem, FALLBACK_NUCS, SOLVENTS, best_leaving_group,
                       elimination_products, model, predict, products)
from trajectory import Trajectory


def drawing(mol):
    drawer = rdMolDraw2D.MolDraw2DSVG(420, 250)
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return "data:image/svg+xml;base64," + base64.b64encode(drawer.GetDrawingText().encode()).decode()


def calculate(data):
    name = data["substrate"].strip()
    if not 0 < len(name) <= 160:
        raise ValueError("Enter a substrate name or SMILES (up to 160 characters).")
    mol = Chem.MolFromSmiles(name)
    if mol is None:
        try:
            with urlopen("https://opsin.ch.cam.ac.uk/opsin/" + quote(name, safe="") + ".json", timeout=8) as r:
                mol = Chem.MolFromSmiles(json.load(r)["smiles"])
        except Exception as exc:
            raise ValueError("Could not resolve this name. Try entering its SMILES.") from exc
    if mol is None or mol.GetNumAtoms() > 80:
        raise ValueError("Enter a supported molecule with at most 80 heavy atoms.")
    sub_smiles = Chem.MolToSmiles(mol)
    nuc_smiles = FALLBACK_NUCS[data["nucleophile"].lower()]
    solvent, nuc_strength, temp = data["solvent"], data["strength"], data["temperature"]
    pred, mol = predict(sub_smiles, solvent, nuc_strength, temp)
    if pred is None:
        raise ValueError("No supported substitution site or solvent.")
    sn1_prods = products(sub_smiles,nuc_smiles,rearr=True)
    sn2_prods = products(sub_smiles,nuc_smiles,rearr=False)
    weights=[]
    for p,shift,sc in sn1_prods: weights.append((p,f"SN1 via {shift}",sc*pred["SN1"]))
    for p,_,_ in sn2_prods: weights.append((p,"SN2 (direct)",pred["SN2"]))

    if pred["E1/E2"]>0:
        elim_prods = elimination_products(sub_smiles)
        for p in elim_prods: weights.append((p,"E1/E2",pred["E1/E2"]))

    total = sum(w for _,_,w in weights) or 1
    reaction = data.get("reaction", "Compare pathways")
    if reaction in ("SN1", "SN2"):
        weights = [row for row in weights if row[1].startswith(reaction)]
    weights.sort(key=lambda row: -row[2])
    solvent_type = SOLVENTS[solvent]["type"]
    solvent_reason = {
        "polar_protic": "can stabilize the ions formed during SN1",
        "polar_aprotic": "can leave anionic nucleophiles more available for SN2",
        "nonpolar": "provides little stabilization for separated ions",
    }[solvent_type]
    context = f"{solvent} {solvent_reason}. "
    if nuc_strength == "strong":
        context += "The strong nucleophile setting favors SN2. "
    elif nuc_strength == "weak":
        context += "The weak nucleophile setting favors SN1 in this model. "
    context += f"Mechanism scores: SN1 {pred['SN1']}%, SN2 {pred['SN2']}%."
    rows = []
    for product, path, weight in weights:
        row = dict(path=path, smiles=Chem.MolToSmiles(product), percent=round(100*weight/total,1),
                   image=drawing(product), frames=[])
        if not path.startswith("E"):
            try:
                track = Trajectory(mol, Chem.MolFromSmiles(nuc_smiles), product,
                                   best_leaving_group(mol).GetIdx(), path, model)
                row["cameraAtoms"] = {"nucleophile": track.donor, "target": track.target,
                                     "leaving group": track.leaving, "reaction center": track.center}
                if track.group is not None:
                    row["cameraAtoms"]["migrating atom"] = track.group
                row["teachingPoints"] = track.teaching_points()
                row["radii"] = track.radii.tolist()
                for i in range(101):
                    atoms, xyz, bonds, partial, contacts, note = track.frame(i/100)
                    row["frames"].append([atoms, xyz.round(3).tolist(), bonds, partial, contacts, note])
            except (RuntimeError, ValueError, IndexError, StopIteration):
                row["frames"] = []
        rows.append(row)
    return dict(reactant=drawing(mol), scores=pred, context=context, rows=rows)


if __name__ == "__main__":
    try:
        print(json.dumps(calculate(json.load(sys.stdin)), separators=(",", ":")))
    except (ValueError, KeyError, TypeError, AttributeError) as exc:
        print(json.dumps({"error": str(exc)}))
