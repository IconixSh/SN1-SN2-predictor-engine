"""Direct product and ranking regressions for the integrated web predictor."""
import unittest

from rdkit import Chem
from web_predict import calculate


def run(smiles, reagent="Hydroxide", **options):
    data = dict(substrate=smiles, solvent="DMSO", nucleophile=reagent,
                strength="strong", temperature="High")
    return calculate({**data, **options})


def structures(result, family):
    return {row["smiles"] for row in result["rows"] if row["family"] == family}


def canonical(*structures):
    return {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in structures}


class ComplexProducts(unittest.TestCase):
    def test_chiral_benzylic_center(self):
        result = run("C[C@H](Br)c1ccccc1")
        for row in result["rows"]:
            self.assertEqual(len(row["frames"]),101)
            strokes = row["aromaticStrokes"]
            self.assertEqual(len(strokes),3)
            for frame in row["frames"]:
                edges = {frozenset(edge) for edge in frame[2]}
                self.assertTrue(all(frozenset((a,b)) in edges for a,b,_ in strokes))
        self.assertEqual(structures(result,"SN2"),canonical("C[C@@H](O)c1ccccc1"))
        self.assertEqual(structures(result,"SN1"),canonical("CC(O)c1ccccc1"))
        for f in ("E1","E2"):
            self.assertEqual(structures(result,f),canonical("C=Cc1ccccc1"))
        self.assertEqual(structures(run("CC(Br)c1ccccc1","Water"),"SN1"),
                         canonical("CC([OH2+])c1ccccc1"))

    def test_allylic_diene(self):
        result = run("C/C=C/[C@H](Br)CC=C")
        self.assertEqual(structures(result,"SN2"),canonical("C/C=C/[C@@H](O)CC=C"))
        self.assertEqual(structures(result,"SN1"),canonical("C/C=C/C(O)CC=C"))
        for f in ("E1","E2"):
            self.assertEqual(structures(result,f),canonical("C/C=C/C=CC=C"))
        self.assertTrue(any("resonance-site" in note for note in result["uncertainties"]))
        self.assertTrue(all(len(r["frames"])==101 for r in result["rows"]))

    def test_polyene_elimination_isomers_and_tertiary_exclusion(self):
        result = run("C/C=C/C=C/CC(C)(Br)C")
        expected = canonical("C/C=C/C=C/C=C(C)C","C/C=C/C=C/CC(C)=C")
        for f in ("E1","E2"):
            self.assertEqual(structures(result,f),expected)
        self.assertFalse(structures(result,"SN2"))

    def test_saturated_and_unsaturated_rings(self):
        for substrate,alcohol,alkene in [("ClC1CCCC1","OC1CCCC1","C1=CCCC1"),
                                          ("BrC1C=CCCC1","OC1C=CCCC1","C1=CC=CCC1")]:
            with self.subTest(substrate=substrate):
                result = run(substrate)
                for f in ("SN1","SN2"):
                    self.assertEqual(structures(result,f),canonical(alcohol))
                for f in ("E1","E2"):
                    self.assertEqual(structures(result,f),canonical(alkene))

    def test_cyclohexane_epimers_and_scope(self):
        blocked = run("Br[C@H]1[C@H](C)CCCC1")
        accessible = run("Br[C@H]1[C@@H](C)CCCC1")
        self.assertNotIn("CC1=CCCCC1",structures(blocked,"E2"))
        self.assertIn("CC1=CCCCC1",structures(accessible,"E2"))
        self.assertIn("CC1=CCCCC1",structures(blocked,"E1"))
        self.assertTrue(any("excluded from scoring" in note for note in blocked["uncertainties"]))
        for smi in ("Brc1ccccc1","CC=C(Br)C"):
            with self.assertRaisesRegex(ValueError,"sp3"):
                run(smi)

    def test_menthyl_and_neomenthyl_e2(self):
        # PubChem CIDs 244509 and 11084384; OpenStax Organic Chemistry 11.9.
        menthyl = run("C[C@@H]1CC[C@H]([C@@H](C1)Cl)C(C)C",reaction="E2")
        neo = run("C[C@H]1CC[C@@H]([C@@H](C1)Cl)C(C)C",reaction="E2")
        self.assertEqual(structures(menthyl,"E2"),canonical("C[C@@H]1CC[C@H](C=C1)C(C)C"))
        self.assertEqual(structures(neo,"E2"),canonical("C[C@H]1CC[C@@H](C=C1)C(C)C",
                                                       "C[C@H]1CCC(=CC1)C(C)C"))

    def test_score_accounting_and_explanation(self):
        result = run("CC(Br)c1ccccc1",solvent="Water",strength="weak")
        self.assertAlmostEqual(sum(result["scores"].values()),100,delta=.2)
        self.assertGreater(result["scores"]["SN1"],result["scores"]["SN2"])
        for f,share in result["scores"].items():
            rows=[r for r in result["rows"] if r["family"]==f]
            self.assertAlmostEqual(sum(r["percent"] for r in rows),share,delta=.15)
            self.assertTrue(result["explanations"][f])
            self.assertTrue(all(r["explanation"] for r in rows))
        self.assertEqual(result["scores"]["E1"],result["scores"]["E2"])
        self.assertEqual(run("CC(Br)C",reaction="E2")["scores"],{})
        self.assertTrue(all(r["percent"] is None for r in run("CC(Br)C",reaction="E1")["rows"]))
