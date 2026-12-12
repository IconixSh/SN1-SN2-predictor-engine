import unittest
from chemistry import library_donor
from route_planner import plan
from web_predict import calculate


class LibrarySynthesis(unittest.TestCase):
    def test_branched_bromide_to_secondary_alcohol(self):
        steps=plan({"reactant":"2-bromo-2,4-dimethyl pentane","target":"2,4-dimethyl pentan-3-ol"})["steps"]
        self.assertEqual([s["name"] for s in steps],["2,4-dimethylpent-2-ene","2,4-dimethyl pentan-3-ol"])
        self.assertEqual(steps[0]["mechanism"],"E2")
        self.assertTrue(all(s["animation"]["spatial"] for s in steps))
        for source,target in [("CC=C","CC(O)C"),("C=CC=C","CCC=CO")]:
            self.assertFalse(plan({"reactant":source,"target":target,"reagents":["hydroboration-oxidation"]})["steps"])

    def test_default_library_and_exact_precedent(self):
        result=plan({"reactant":"cyclohexanol","target":"cyclohexene"})
        step,=result["steps"]
        self.assertTrue(step["publication"].endswith("005.0033"))
        self.assertNotIn("targetLiterature",result)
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
