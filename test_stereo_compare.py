import unittest
from stereo_compare import compare
from route_planner import plan


class StereoLabTests(unittest.TestCase):
    def test_relationships(self):
        for a,b,description in [
            ("C[C@H](O)CC","C[C@@H](O)CC","Enantiomers"),
            ("F/C=C/F","F/C=C\\F","Diastereomers"),
            ("C[C@H](O)[C@H](O)C","C[C@@H](O)[C@@H](O)C","Identical"),
            ("CCO","COC","Different molecular graphs"),
            ("CC(O)CC","","unspecified")]:
            with self.subTest(a=a):
                self.assertIn(description,compare(dict(a=a,b=b))["reason"])

    def test_multi_reagent_and_spatial_mapping(self):
        result=plan(dict(reactant="CCBr",target="CCOCC",reagents=[],libraryReagents=[
            dict(name="Methylamine",smiles="CN"),dict(name="Ethoxide",smiles="CC[O-]")]))
        step,=result["steps"]
        self.assertEqual(step["reagent"],"Ethoxide")
        animation=step["animation"]
        self.assertTrue(animation["spatial"])
        self.assertTrue(all(len(p)==3 for p in animation["end"] if p))
