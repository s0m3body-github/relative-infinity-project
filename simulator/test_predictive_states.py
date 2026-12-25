"""Try every binary-output machine up to three states, including all starts."""
from itertools import product
from unittest import TestCase
from .predictive_states import compile_stops


class PredictiveStates(TestCase):
    def test_exhaustive_small_machines(self):
        attainable = {}
        for m in (1,2,3):
            for nxt in product(range(m),repeat=m):
                for out in product("01",repeat=m):
                    words = {out[i]+out[nxt[i]]+out[nxt[nxt[i]]] for i in range(m)}
                    for key in product(words,repeat=2):
                        attainable.setdefault(key,m)
        words = ["".join(w) for w in product("01",repeat=3)]
        for pair in product(words,repeat=2):
            table = compile_stops(pair)
            if pair in attainable:
                self.assertEqual(len(table.output),attainable[pair])
            else:
                self.assertGreater(len(table.output),3)
            for word,initial in zip(pair,table.starts):
                self.assertEqual(table.sequence(initial,len(word)),word)

    def test_shared_tail_and_duplicate_starts(self):
        z = compile_stops(["1111","0111","1111","1"])
        self.assertEqual(len(z.output),2)
        self.assertEqual(z.starts[0],z.starts[2])
        self.assertEqual(z.state_bits,1)
        self.assertEqual(compile_stops(["000"]).state_bits,0)

    def test_invalid_queries(self):
        for words in ([],["1?0"],[""],["1",0],"101"):
            with self.assertRaises(ValueError):
                compile_stops(words)
        z = compile_stops(["01"])
        for request in ((-1,2),(0,-1),(3,1)):
            with self.assertRaises(ValueError):
                z.sequence(*request)
