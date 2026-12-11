import unittest

import numpy as np
from rdkit import Chem
from chemistry import has_benzene_ring
from test_complex_products import run


class TeachingGeometry(unittest.TestCase):
    def test_ring_recognition(self):
        for smiles in ["c1ccccc1", "CCc1ccccc1", "c1ccc2ccccc2c1", "C1=CC=CC=C1"]:
            self.assertTrue(has_benzene_ring(Chem.MolFromSmiles(smiles)), smiles)
        for smiles in ["c1ccncc1", "c1ccoc1", "C1CCCCC1", "C1=CCC=CC1"]:
            self.assertFalse(has_benzene_ring(Chem.MolFromSmiles(smiles)), smiles)

    def test_substitution_directions_at_each_charge_center(self):
        rows=run("CC(Br)C(C)C")["rows"]
        self.assertTrue(any(len(r.get("teachingPoints", []))==2 for r in rows))
        for row in rows:
            if row["family"] in ("E1", "E2"):
                self.assertFalse(row.get("teachingPoints"))
                continue
            for point in row["teachingPoints"]:
                xyz=np.array(row["frames"][point["frame"]][1])
                center=xyz[point["center"]]
                poor, crowded=point["approaches"]
                for path in (poor,crowded):
                    start,stop=np.array(path["start"]),np.array(path["stop"])
                    self.assertGreater(np.linalg.norm(start-center),np.linalg.norm(stop-center))
                    if path["blocker"] is not None:
                        obstacle=xyz[path["blocker"]]
                        self.assertLess(np.linalg.norm(np.cross(stop-center,obstacle-center)),.01)
                        self.assertGreater(np.dot(stop-obstacle,obstacle-center),0)
                axes=[np.array(a)-b for a,b in point["arrows"]]
                if row["family"]=="SN1":
                    self.assertEqual(len(axes),2)
                    self.assertTrue(np.allclose(axes[0],-axes[1]))
                    self.assertIsNone(poor["blocker"])
                    self.assertAlmostEqual(np.dot(axes[0],poor["stop"]-center),0,delta=.01)
                else:
                    self.assertEqual(poor["blocker"],row["cameraAtoms"]["leaving group"])
                    self.assertLess(np.dot(axes[0],poor["start"]-center),0)
