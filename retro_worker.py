"""Run in the separate AiZynthFinder environment."""
import json
import sys
# Initialize the ONNX DLLs before PyArrow and RDKit load their native libraries on Windows.
if sys.platform=="win32":
    import onnxruntime
from aizynthfinder.aizynthfinder import AiZynthFinder
from aizynthfinder.chem import Molecule
from aizynthfinder.context.stock.queries import StockQueryMixin

data=json.load(sys.stdin)
finder=AiZynthFinder(configfile=sys.argv[1])
finder.expansion_policy.select(finder.expansion_policy.items[0])
finder.stock.select(list(finder.stock.items))
if data["start"]:
    class StartingMaterial(StockQueryMixin):
        def __contains__(self,mol):
            return mol.inchi_key==key
    key=Molecule(smiles=data["start"]).inchi_key
    finder.stock.load(StartingMaterial(),"supplied")
    finder.stock.select([*finder.stock.selection,"supplied"])
finder.config.search.max_transforms=data["depth"]
finder.config.search.time_limit=45
finder.target_smiles=data["target"]
finder.tree_search()
finder.build_routes()
print(json.dumps([t.to_dict() for t in finder.routes.reaction_trees]))
