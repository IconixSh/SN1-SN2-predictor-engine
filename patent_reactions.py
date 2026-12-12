"""Index the raw_data splits of jablonkagroup/uspto for exact single-step lookup."""
import ast
import json
import os
from pathlib import Path
import sqlite3
from functools import lru_cache
from rdkit import Chem

INDEX=Path(__file__).with_name("patent-reactions.sqlite")
DATASET="https://huggingface.co/datasets/jablonkagroup/uspto"


@lru_cache(maxsize=50000)
def canonical(value):
    mol=Chem.MolFromSmiles(value)
    if mol is None: raise ValueError("Invalid structure")
    for atom in mol.GetAtoms(): atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


def build(directory):
    import duckdb
    from tempfile import NamedTemporaryFile
    with NamedTemporaryFile(dir=INDEX.parent,delete=False) as temp:
        path=Path(temp.name)
    db=sqlite3.connect(path)
    try:
        db.execute("CREATE TABLE reactions (start TEXT,target TEXT,split TEXT, row_number INTEGER,inputs TEXT,agents TEXT)")
        for split in ("train","test","val"):
            records=duckdb.read_parquet(str(directory/(split+".parquet"))).project("rxn_smiles").fetchall()
            for index,(raw,) in enumerate(records):
                try:
                    row=ast.literal_eval(raw)
                    inputs=[canonical(s) for s in row["reactants"]]
                    products=[canonical(s) for s in row["products"]]
                except (ValueError,KeyError,SyntaxError,TypeError):
                    continue
                pairs=[(s,p,split,index,json.dumps(inputs),json.dumps(row["agents"])) for s in set(inputs) for p in set(products) if p not in inputs]
                db.executemany("INSERT INTO reactions VALUES (?,?,?,?,?,?)",pairs)
        db.execute("CREATE INDEX exact_pair ON reactions(start,target)")
        db.commit()
        print(db.execute("SELECT count(*) FROM reactions").fetchone()[0],"indexed input/product pairs")
        db.close()
        os.replace(path,INDEX)
    finally:
        db.close()
        path.unlink(missing_ok=True)


def exact(start,target):
    if not INDEX.is_file(): return None
    db=sqlite3.connect(INDEX.as_uri()+"?mode=ro",uri=True)
    try:
        hit=db.execute("SELECT split,row_number,inputs,agents FROM reactions WHERE start=? AND target=? LIMIT 1",(start,target)).fetchone()
    finally:
        db.close()
    if hit:
        split,index,inputs,agents=hit
        return dict(inputs=json.loads(inputs),agents=json.loads(agents),url=f"{DATASET}/viewer/raw_data/{split}?row={index}")


if __name__=="__main__":
    import tempfile
    import sys
    from urllib.request import urlretrieve
    if sys.argv[1:]==["--download"]:
        with tempfile.TemporaryDirectory() as folder:
            for split in ("train","test","val"):
                urlretrieve(f"{DATASET}/resolve/main/raw_data/{split}-00000-of-00001.parquet",Path(folder)/(split+".parquet"))
            build(Path(folder))
    elif len(sys.argv)==2:
        build(Path(sys.argv[1]))
    else:
        sys.exit("Use --download or supply the directory containing train.parquet, test.parquet and val.parquet.")
