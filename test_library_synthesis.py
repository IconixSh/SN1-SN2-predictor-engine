import unittest
from chemistry import library_donor
from route_planner import plan
from web_predict import calculate


class LibrarySynthesis(unittest.TestCase):
    def test_default_library_and_exact_precedent(self):
        result=plan({"reactant":"cyclohexanol","target":"cyclohexene"})
        step,=result["steps"]
        self.assertTrue(step["publication"].endswith("005.0033"))
        self.assertEqual(step["reference"],result["targetLiterature"]["url"])
        self.assertFalse(plan({"reactant":"CCO","target":"C=C","reagents":["cyclohexanol-dehydration"]})["steps"])

    def test_searched_salt_supplies_ether_fragment(self):
        step,=plan({"reactant":"CCBr","target":"CCOCC","reagents":[],
                    "libraryReagent":{"name":"Sodium ethoxide","smiles":"[Na+].CC[O-]"}})["steps"]
        self.assertEqual(step["product"],"CCOCC")
        self.assertEqual(step["reagent"],"Sodium ethoxide")
        self.assertEqual(len(step["inputSmiles"]),2)

    def test_nucleophile_and_animation(self):
        row,=calculate(dict(substrate="CCBr",reaction="SN2",nucleophile="Ethylamine",nucleophileSmiles="CCN",
                            solvent="DMSO",strength="strong",temperature="Normal"))["rows"]
        self.assertEqual(row["smiles"],"CC[NH2+]CC")
        self.assertEqual(len(row["frames"]),101)
        for invalid in ["OCCO","CC(=O)N","c1ccccc1"]:
            with self.assertRaises(ValueError):
                library_donor(invalid)
