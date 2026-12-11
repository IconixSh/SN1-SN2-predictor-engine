"""Product-first search for the web planner."""
import json
import os
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from chemical_library import ORD, fetch, structures
from route_planner import resolve
from web_predict import drawing


def step(inputs, product, label, title, detail):
    return dict(inputSmiles=inputs, product=product, name=product, evidence=label,
                title=title, reagent=detail, structures=[drawing(Chem.MolFromSmiles(s)) for s in inputs],
                image=drawing(Chem.MolFromSmiles(product)))


def reported(target,start):
    def exists(path,where):
        return dict(op="exists",path=path,where=where)
    def same(smiles):
        return dict(op="same_compound",path="smiles",smiles=smiles)
    query=exists("outcomes",exists("products",same(target)))
    required=start if isinstance(start,list) else ([start] if start else [])
    if required:
        clauses=[exists("inputs",exists("components",dict(op="and",clauses=[
            same(s),dict(op="eq",path="reaction_role",value={"literal":"REACTANT"})]))) for s in required]
        query=dict(op="and",clauses=[query,*clauses])
    ids=fetch(ORD+"/api/search",{"query":{"where":query,"limit":5}})["reaction_ids"]
    for rid in ids:
        blocks=fetch(ORD+"/api/reactions/"+rid)["molblocks"]
        products=structures(p["molblock"] for o in blocks["outcomes"] for p in o["products"])
        inputs=structures(b for values in blocks["inputs"].values() for b in values)
        if target not in products or not inputs or target in inputs or not set(required)<=set(inputs):
            continue
        result=step(inputs,target,"Reported","Product recorded in ORD","Inputs include all identified components. The target may be a secondary product.")
        result["ordUrl"]=ORD+"/reactions/"+rid
        return result


def order_tree(node,start):
    """Return a complete synthesis in forward order, or reject the tree."""
    leaves=set()
    sequence=[]
    def visit(molecule):
        smiles=Chem.CanonSmiles(molecule["smiles"])
        reactions=molecule.get("children",[])
        if not reactions:
            leaves.add(smiles)
            return molecule.get("in_stock",False) or smiles==start
        precursors=reactions[0].get("children",[])
        if not precursors or not all(visit(p) for p in precursors):
            return False
        sequence.append(([Chem.CanonSmiles(p["smiles"]) for p in precursors],smiles))
        return True
    return sequence if visit(node) and (not start or start in leaves) else []


def evidence(inputs,product):
    # Curated dehydration precedent. Require a cyclic alcohol -> cyclic alkene
    # edit yielding this very product, plus scaffold similarity on both sides.
    from rdkit.Chem import AllChem
    if len(inputs)!=1:return "Predicted"
    substrate=Chem.MolFromSmiles(inputs[0])
    rxn=AllChem.ReactionFromSmarts("[OH][C;R:1][C;R:2]>>[C:1]=[C:2]")
    if not any(Chem.MolToSmiles(p[0])==product for p in rxn.RunReactants((substrate,))):return "Predicted"
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2)
    pairs=zip((inputs[0],product),("OC1CCCCC1","C1=CCCCC1"))
    if all(DataStructs.TanimotoSimilarity(*(gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in pair))>=.5 for pair in pairs):
        return "Reported" if inputs==["OC1CCCCC1"] and product=="C1=CCCCC1" else "Analogous"
    return "Predicted"


def plan(data):
    target=Chem.MolToSmiles(resolve(data["target"]))
    start=Chem.MolToSmiles(resolve(data["reactant"])) if data.get("reactant","").strip() else None
    depth=data.get("depth",4)
    if type(depth)!=int or not 1<=depth<=6:raise ValueError("Choose one to six steps.")
    if start==target:return dict(steps=[],message="Starting material already matches the target.")
    try:
        record=reported(target,start)
        if record:return dict(steps=[record],message="Exact product found in ORD.")
        note="No exact preparation matched in the bounded ORD search."
    except (OSError,ValueError,KeyError):
        note="ORD lookup unavailable. Reported coverage is unknown."
    cache=Path.home()/".cache"
    default_config=cache/"pathway-retro/config.yml"
    if not default_config.is_file():
        default_config=cache/"pathway-retro-core/config.yml"
    config=Path(os.environ.get("AIZYNTH_CONFIG",default_config))
    default=Path.home()/"miniforge3/envs/pathway-retro/python.exe"
    import sys
    python=os.environ.get("AIZYNTH_PYTHON",str(default) if default.exists() else sys.executable)
    if not config.is_file():return dict(steps=[],message=note+" Configure the AiZynthFinder models and stock to enable prediction.")
    try:
        env=os.environ.copy()
        if os.name=="nt":
            root=Path(python).parent
            env["PATH"]=os.pathsep.join([str(root),str(root/"Library/bin"),env.get("PATH","")])
        proc=subprocess.run([python,str(Path(__file__).with_name("retro_worker.py")),str(config)],env=env,
            input=json.dumps(dict(target=target,start=start,depth=depth)),text=True,capture_output=True,timeout=110)
        if proc.returncode:raise RuntimeError()
        trees=json.loads(proc.stdout.strip().splitlines()[-1])
    except (OSError,RuntimeError,ValueError,IndexError,subprocess.TimeoutExpired):
        return dict(steps=[],message=note+" AiZynthFinder failed to finish. Check its environment and model configuration.")
    for tree in trees:
        sequence=order_tree(tree,start)
        if not sequence or len(sequence)>depth:continue
        def classify(edge):
            inputs,product=edge
            try:
                record=reported(product,inputs)
                if record:return record
            except (OSError,KeyError,ValueError):
                pass
            label=evidence(inputs,product)
            row=step(inputs,product,label,"AiZynthFinder disconnection","Reaction conditions require review.")
            if label!="Predicted":row["precedent"]="https://doi.org/10.15227/orgsyn.005.0033"
            return row
        with ThreadPoolExecutor(max_workers=3) as pool:
            steps=list(pool.map(classify,sequence))
        return dict(steps=steps,message=note+" AiZynthFinder proposed the following sequence.")
    return dict(steps=[],message=note+" No complete AiZynthFinder route met the starting-material and step constraints.")


if __name__=="__main__":
    import sys
    try:print(json.dumps(plan(json.load(sys.stdin))))
    except (TypeError,ValueError,KeyError) as exc:print(json.dumps({"error":str(exc)}))
