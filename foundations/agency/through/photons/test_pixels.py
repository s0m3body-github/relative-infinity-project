from unittest import TestCase
from collections import Counter
from fractions import Fraction
from .pixels import counts, measures, keys, response, history
from .instrument import matrix, scan, inclusion


class Gates(TestCase):
    def test_constants_and_wire(self):
        for state in ((), tuple(range(16))):
            self.assertEqual(measures(counts(state)), (0.,0.))
        wire = tuple(range(1,16,2))
        self.assertEqual(measures(counts(wire)), (.5,.25))
        self.assertEqual(Counter(counts(wire)), {8:8, 16:8})
        for gate in (wire, (0,1,6,8), (1,5,8,10,14)):
            c = counts(gate)
            self.assertEqual(c,tuple(sum(s|f in gate for f in range(16)) for s in range(16)))
            self.assertEqual(sum(c),sum(3**x.bit_count() for x in gate))
            self.assertEqual(measures(c),measures(counts(set(range(16))-set(gate))))

    def test_collisions(self):
        first, second = (3,12), (3,5)
        self.assertEqual(keys(first)[0],keys(second)[0])
        self.assertNotEqual(keys(first)[1],keys(second)[1])
        self.assertNotEqual(measures(counts(first)),measures(counts(second)))
        self.assertEqual(keys(first),keys(tuple(reversed(first))))
        self.assertNotEqual(keys(first)[-1],keys((5,10))[-1])

    def test_closed_path(self):
        for bit in (0,1):
            self.assertEqual(response(bit,0)[-1],response(bit,1)[-1])
            self.assertNotEqual(response(bit,0)[-2],response(bit,1)[-2])
            self.assertEqual(response(bit,1,cut=0),response(bit,0))
        self.assertEqual(history((3,12),1,2),history((3,12),1,2,sealed=2))
        self.assertEqual(history((3,12),1,2,sealed=2),history((3,12),1,3,sealed=2))

    def test_detector(self):
        self.assertEqual(len(scan()),180)
        for n in range(11):
            a = matrix(n)
            self.assertEqual(sum(a),1)
            self.assertEqual(a,inclusion(n))
            self.assertEqual(a[0],Fraction(3,10)**n)
        self.assertEqual(matrix(1)[2],Fraction(7,400))
