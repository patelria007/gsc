"""Unit tests. Run: python -m unittest test_vlib -v"""
import random
import unittest

import vlib as V
import verify


class TestNumbers(unittest.TestCase):
    def test_cn(self):
        self.assertEqual(V.c_connected_labelled(4), 38)
        self.assertEqual(V.c_connected_labelled(10), 34_496_488_594_816)
        self.assertEqual([V.c_connected_labelled(n) for n in (1, 2, 3)], [1, 1, 4])


class TestLC(unittest.TestCase):
    def test_path_to_paw(self):
        path = V.adj_from_edges([(0, 1), (1, 2), (2, 3)], 4)
        paw = V.adj_from_edges([(0, 1), (1, 2), (2, 3), (0, 2)], 4)
        self.assertEqual(V.lc(path, 1), paw)

    def test_involution_and_deg1(self):
        rng = random.Random(1)
        for _ in range(500):
            a = V.random_graph(rng, 10)
            for v in range(10):
                self.assertEqual(V.lc(V.lc(a, v), v), a)
                if a[v].bit_count() <= 1:
                    self.assertEqual(V.lc(a, v), a)

    def test_connectivity(self):
        self.assertTrue(V.is_connected(V.adj_from_edges([(i, 9) for i in range(9)], 10), 10))
        self.assertFalse(V.is_connected(V.adj_from_edges([(i, 8) for i in range(8)], 10), 10))


class TestKey(unittest.TestCase):
    def test_invariance_and_roundtrip(self):
        P = V.Params(10)
        rng = random.Random(2)
        for _ in range(2000):
            a = V.random_graph(rng, 10)
            k = V.key_of(a, P)
            self.assertLess(k, 1 << 45)
            self.assertEqual(V.key_of(V.permute(a, V.random_perm(rng, 10)), P), k)
            self.assertEqual(V.key_of(V.decode_key(k, P), P), k)

    def test_aut(self):
        P = V.Params(10)
        self.assertEqual(V.key_aut(V.adj_from_edges([(i, 9) for i in range(9)], 10), P)[1], 362880)


class TestToy(unittest.TestCase):
    def test_p3(self):
        r = verify.p3()
        self.assertEqual(r["result"], "PASS", r["checks"])


class TestLookup(unittest.TestCase):
    def test_graph6_roundtrip(self):
        import lookup as L
        rng = random.Random(3)
        for _ in range(500):
            a = V.random_graph(rng, 10)
            n, e = L.graph6_decode(L.graph6_encode(a))
            self.assertEqual((n, V.adj_from_edges(e, 10)), (10, a))

    def test_search(self):
        import lookup as L
        rng = random.Random(4)
        for cid in (587, 600, 1000):
            a = V.adj_from_edges(L.table()[cid]["rep_edges"], 10)
            for _ in range(20):
                a = V.lc(a, rng.randrange(10))
            a = V.permute(a, V.random_perm(rng, 10))
            r = L.lookup(a, "search", want_path=True)
            self.assertEqual(r["class_id"], cid)
            b = a
            for v in r["lc_sequence"]:
                b = V.lc(b, v)
            self.assertEqual(V.permute(b, r["qubit_map_after_lc_to_node0"]),
                             V.adj_from_edges(L.table()[cid]["rep_edges"], 10))


if __name__ == "__main__":
    unittest.main()
