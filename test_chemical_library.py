import unittest
from unittest.mock import patch

from rdkit import Chem
from chemical_library import RULES, examples, local, record, search
from molecule_builder import build


class LibraryTests(unittest.TestCase):
    def test_all_conditions_reachable_without_network(self):
        self.assertEqual({key for row in local("","name") for key in row["rules"]},set(RULES))
        self.assertEqual(local("DMP","name")[0]["rules"],["dmp"])
        self.assertTrue(any(r["element"]=="Si" for r in local("silicon","name")))
        self.assertIn("borohydride",[key for r in local("reducing","role") for key in r["rules"]])

    def test_merge_sources_and_keep_salt_distinct(self):
        ion=record("Hydroxide","[OH-]","ChEBI")
        salt=record("Sodium hydroxide","[OH-].[Na+]","PubChem")
        with patch("chemical_library.chebi",return_value=[ion]),patch("chemical_library.pubchem",return_value=[salt]):
            rows=search("sodium hydroxide","name")["results"]
        self.assertEqual(len(rows),2)
        self.assertFalse(rows[1]["rules"])
        self.assertEqual(len(rows[0]["sources"]),2)
        self.assertIn("hydroxide",rows[0]["rules"])

    def test_source_outage_and_empty_ord(self):
        with patch("chemical_library.chebi",side_effect=TimeoutError),patch("chemical_library.pubchem",return_value=[]):
            result=search("ethanol","name")
        self.assertEqual(result["results"][0]["name"],"Ethanol")
        self.assertTrue(result["warnings"])
        with patch("chemical_library.fetch",return_value={"reaction_ids":[]}) as fetch:
            self.assertEqual(examples("CCO"),{"examples":[]})
            self.assertEqual(fetch.call_args.args[1]["query"]["where"]["path"],"inputs")

    def test_library_builder_sites_and_undo(self):
        start={"structure":"c1ccccc1"}
        addition={"structure":"CCO","anchor":0,"order":1,"site":2}
        self.assertEqual(build({"actions":[start,addition]})["smiles"],"CCOc1ccccc1")
        self.assertEqual(build({"actions":[start]})["smiles"],"c1ccccc1")
        for smi in ["[Na+].[Cl-]","C(C)(C)(C)C","C"*81,"*"]:
            with self.subTest(smi=smi), self.assertRaises(ValueError):
                build({"actions":[start,{**addition,"site":0,"structure":smi}]})
        self.assertEqual(build({"actions":[{"structure":"[Cl]","element":True,"anchor":0,"order":1}]})["smiles"],"CCl")
        self.assertIsNone(build({"actions":[{"structure":"[Na+].[Cl-]"}]})["geometry"])

    def test_ord_uses_recorded_products(self):
        rid="ord-"+"a"*32
        block=Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))
        stored={"molblocks":{"inputs":{"vial":[block,None]},"outcomes":[{"products":[{"molblock":block}]}]}}
        with patch("chemical_library.fetch",side_effect=[{"reaction_ids":[rid]},stored]):
            example,=examples("CCO")["examples"]
        self.assertEqual(example["inputs"],["CCO"])
        self.assertEqual(example["products"],["CCO"])
        self.assertTrue(example["productImages"][0].startswith("data:image/svg+xml;base64,"))
        self.assertTrue(example["url"].endswith(rid))
