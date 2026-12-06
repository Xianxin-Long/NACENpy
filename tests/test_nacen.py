"""Regression tests for chain boundaries, directed table lookup, and NACEN metrics."""

import os
import unittest
from math import isnan
from unittest.mock import patch

import networkx as nx
from Bio.PDB.Chain import Chain

from nacen import NACEN, parsePDB


def residue(chain, number, name, x, ss="X"):
    return {
        "id": f"{chain}:{number}:{name}", "chain": chain, "resno": number,
        "resid": name, "SS": ss, "ACC": 100, "x": x, "y": 0, "z": 0,
    }


def build(rows, **options):
    with patch("nacen._network.residues_from_structure", return_value=rows):
        return NACEN(None, weight_type="none", **options)


class ContactRuleTests(unittest.TestCase):
    def test_distant_chains_and_a_real_interface(self):
        rows = [
            residue("A", 1, "ALA", 0), residue("A", 5, "ALA", 20),
            residue("B", 1, "ILE", 3), residue("B", 2, "ILE", 40),
        ]
        net = build(rows)
        a1, a5, b1, b2 = [row["id"] for row in rows]
        self.assertIs(type(net.graph), nx.Graph)
        self.assertFalse(net.graph.has_edge(a5, b1))
        self.assertEqual(net.graph.edges[a1, b1], {"backbone": False, "contact": True})
        self.assertEqual(set(net.graph.edges), {(a1, a5), (a1, b1), (b1, b2)})

    def test_strict_cutoffs_and_chain_ends_in_real_contact(self):
        rows = [residue("A", 1, "ALA", 0), residue("B", 1, "ILE", 7)]
        self.assertTrue(build(rows).contact_energy.empty)
        rows[1]["x"] = 6.99
        net = build(rows, energy_threshold=-0.45)
        self.assertEqual(net.contact_energy[["row", "col", "CE"]].values.tolist(),
                         [[1, 2, -0.45]])
        self.assertEqual(net.graph.number_of_edges(), 0)
        self.assertEqual(build(rows).graph.number_of_edges(), 1)

    def test_original_asymmetric_cells_and_mixed_environment_order(self):
        cases = [
            ("PRO", "E", "ILE", "E", 1.59), ("ILE", "E", "PRO", "E", -1.59),
            ("ALA", "H", "ARG", "E", 1.26), ("ARG", "E", "ALA", "H", 1.26),
            ("ALA", "G", "ILE", "B", -0.45),
        ]
        for left, ss1, right, ss2, expected in cases:
            with self.subTest(left=left, ss1=ss1, right=right, ss2=ss2):
                rows = [residue("A", 1, left, 0, ss1), residue("A", 2, right, 3, ss2)]
                net = build(rows)
                self.assertEqual(net.contact_energy.loc[0, "CE"], expected)
                attrs = net.graph.edges[rows[0]["id"], rows[1]["id"]]
                self.assertEqual(attrs, {"backbone": True, "contact": expected < 0})

    def test_raw_and_weighted_metrics_after_chain_fix(self):
        rows = [residue("A", i, "ALA", 10*i) for i in (1, 2, 3)]
        rows.append(residue("B", 1, "ALA", 100))
        net = build(rows)
        result = net.analysis()
        middle = net.graph.nodes["A:2:ALA"]
        self.assertEqual((middle["K"], middle["B"], middle["C"], middle["Tr"]),
                         (2, 1, 1/6, 0))
        self.assertEqual((middle["Kw"], middle["Bw"], middle["Cw"]), (1, 1, 1))
        self.assertTrue(isnan(middle["Tw"]))
        leaf = net.graph.nodes["A:1:ALA"]
        self.assertTrue(isnan(leaf["Tr"]) and isnan(leaf["Tw"]))
        self.assertEqual(net.graph.nodes["B:1:ALA"]["C"], 1/12)
        self.assertEqual(result["NetP"]["ID"].tolist(), [r["id"] for r in rows])
        self.assertEqual(len(result["Edgelist"]), 2)


@unittest.skipUnless(os.getenv("NACEN_TEST_1VIE"), "Set NACEN_TEST_1VIE to the local 1VIE.pdb.")
class PaperExampleTests(unittest.TestCase):
    def test_supplementary_example_with_mkdssp(self):
        pdb = parsePDB(os.environ["NACEN_TEST_1VIE"])
        net = NACEN(pdb, weight_type="Polarity", mkdssp=os.getenv("MKDSSP", "mkdssp"))
        result = net.analysis()
        self.assertEqual((len(net.graph), len(result["Edgelist"]), len(net.contact_energy)),
                         (60, 151, 212))
        node = net.graph.nodes["A:24:PHE"]
        self.assertEqual((node["K"], node["B"]), (3, 270))
        self.assertAlmostEqual(node["C"], 0.004048583)
        self.assertAlmostEqual(node["Bw"], 0.39083170)

    def test_distant_copy_has_no_interchain_edge(self):
        pdb = parsePDB(os.environ["NACEN_TEST_1VIE"])
        model = next(pdb.get_models())
        second = model["A"].copy()
        second.id = "B"
        for atom in second.get_atoms():
            atom.coord[0] += 100
        model.add(second)
        net = NACEN(pdb, mkdssp=os.getenv("MKDSSP", "mkdssp"))
        self.assertEqual((len(net.graph), net.graph.number_of_edges(), len(net.contact_energy)),
                         (120, 302, 424))
        self.assertEqual(nx.number_connected_components(net.graph), 2)
        self.assertFalse(net.graph.has_edge("A:78:ASN", "B:19:PRO"))

    def test_chain_ends_follow_the_contact_energy_rule(self):
        cases = [
            (48, "A:48:THR", "B:49:ASN", 0.54, 150),
            (42, "A:42:ILE", "B:43:VAL", -0.90, 145),
        ]
        for cut, left, right, expected_energy, expected_edges in cases:
            with self.subTest(cut=cut):
                pdb = parsePDB(os.environ["NACEN_TEST_1VIE"])
                model = next(pdb.get_models())
                first, second = model["A"], Chain("B")
                for res in list(first):
                    if res.id[0] == " " and res.id[1] > cut:
                        first.detach_child(res.id)
                        second.add(res)
                model.add(second)
                net = NACEN(pdb, mkdssp=os.getenv("MKDSSP", "mkdssp"))
                pairs = net.contact_energy.set_index(["ResidueFrom", "ResidueTo"])
                self.assertEqual(pairs.at[(left, right), "CE"], expected_energy)
                self.assertEqual(net.graph.number_of_edges(), expected_edges)
                self.assertEqual(net.graph.has_edge(left, right), expected_energy < 0)
                if expected_energy < 0:
                    self.assertFalse(net.graph.edges[left, right]["backbone"])


if __name__ == "__main__":
    unittest.main()
