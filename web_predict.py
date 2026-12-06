import base64
import json
import sys
from urllib.parse import quote
from urllib.request import urlopen

from rdkit.Chem.Draw import rdMolDraw2D
from chemistry import (Chem, FALLBACK_NUCS, SOLVENTS, best_leaving_group,
                       elimination_products, model, predict, products)
from trajectory import Trajectory
from elimination_trajectory import EliminationTrajectory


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
    reaction = data.get("reaction", "Compare pathways")
    mechanism = reaction if reaction in ("E1","E2") else data.get("mechanism", "Automatic")
    if mechanism not in ("Automatic", "E1", "E2"):
        raise ValueError("Select Automatic, E1 or E2.")
    weights = []
    if mechanism == "Automatic":
        for product, shift, score in products(sub_smiles,nuc_smiles,rearr=True):
            weights.append((product,f"SN1 via {shift}",score*pred["SN1"]))
        for product, _, _ in products(sub_smiles,nuc_smiles,rearr=False):
            weights.append((product,"SN2 (direct)",pred["SN2"]))
    if mechanism != "Automatic" or pred["E1/E2"] > 0:
        alkenes = elimination_products(sub_smiles)
        if not alkenes and mechanism != "Automatic":
            raise ValueError("Elimination requires an alkyl halide with a hydrogen on an adjacent sp3 carbon.")
        paths = ["E1", "E2"] if mechanism == "Automatic" else [mechanism]
        if mechanism == "Automatic" and alkenes:
            alpha = mol.GetAtomWithIdx(alkenes[0].GetIntProp("alpha"))
            neighbors = [a for a in alpha.GetNeighbors() if a.GetAtomicNum() == 6]
            stabilized = len(neighbors)>=2 or any(a.GetHybridization()==Chem.HybridizationType.SP2 for a in neighbors)
            if not stabilized:
                paths = ["E2"]
        for product in alkenes:
            for path in paths:
                weights.append((product,path,pred["E1/E2"]/(len(paths)*len(alkenes))))
    total = sum(w for _,_,w in weights) or 1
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
        try:
            leaving = best_leaving_group(mol).GetIdx()
            reagent = Chem.MolFromSmiles(nuc_smiles)
            if path in ("E1", "E2"):
                track = EliminationTrajectory(mol,reagent,product,leaving,path,model)
                row["cameraAtoms"] = track.camera_atoms
            else:
                track = Trajectory(mol,reagent,product,leaving,path,model)
                row["cameraAtoms"] = {"nucleophile": track.donor, "target": track.target,
                                      "leaving group": track.leaving, "reaction center": track.center}
                if track.group is not None:
                    row["cameraAtoms"]["migrating atom"] = track.group
                row["teachingPoints"] = track.teaching_points()
            row["radii"] = track.radii.tolist()
            for i in range(101):
                atoms, xyz, bonds, partial, contacts, note, *extra = track.frame(i/100)
                row["frames"].append([atoms, xyz.round(3).tolist(), bonds, partial, contacts, note, *extra])
        except (RuntimeError, ValueError, IndexError, StopIteration) as exc:
            row["frames"] = []
            if path in ("E1","E2"):
                row["geometryNote"] = str(exc) or "Could not generate this elimination geometry."
        if mechanism != "Automatic":
            row["percent"] = None
        rows.append(row)
    if mechanism == "Automatic" and any(row["path"] in ("E1","E2") for row in rows):
        context = "High temperature enables direct elimination candidates. The combined elimination weight is shared across these candidates. " + context
    if mechanism != "Automatic":
        pred = {}
        context = (f"Showing direct {mechanism} elimination products for the selected substrate. "
                   "These schematic pathways explore alkene connectivity; stereoisomer ratios and yields are not calculated.")
        if mechanism == "E1":
            context += " E1 requires carbocation stabilization; simple primary carbocations are unfavorable."
    return dict(reactant=drawing(mol), scores=pred, context=context, rows=rows)


if __name__ == "__main__":
    try:
        print(json.dumps(calculate(json.load(sys.stdin)), separators=(",", ":")))
    except (ValueError, KeyError, TypeError, AttributeError) as exc:
        print(json.dumps({"error": str(exc)}))
