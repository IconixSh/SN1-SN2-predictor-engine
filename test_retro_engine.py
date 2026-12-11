import unittest
from unittest.mock import patch
from retro_engine import order_tree, evidence, plan


class RetroTests(unittest.TestCase):
    def test_required_leaf_and_stock(self):
        tree={"smiles":"CCOC","children":[{"children":[{"smiles":"CCO","in_stock":True},{"smiles":"CBr","in_stock":False}]}]}
        self.assertTrue(order_tree(tree,"CBr"))
        self.assertFalse(order_tree(tree,"N"))
        self.assertFalse(order_tree(tree,None))

    def test_reported_precedes_prediction(self):
        with patch("retro_engine.reported",return_value={"evidence":"Reported"}) as lookup:
            self.assertEqual(plan({"target":"ethanol"})["steps"][0]["evidence"],"Reported")
            lookup.assert_called_once_with("CCO",None)

    def test_precedent_specificity(self):
        self.assertEqual(evidence(["OC1CCCCC1"],"C1=CCCCC1"),"Reported")
        self.assertEqual(evidence(["OC1CCCCCC1"],"C1=CCCCCC1"),"Analogous")
        self.assertEqual(evidence(["CCO"],"CC=O"),"Predicted")
