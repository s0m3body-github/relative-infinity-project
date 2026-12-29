from unittest import TestCase
from .delay import codes,read
from .faults import lengths, damage, plan, estimate, distance


class Faults(TestCase):
    def test_isolated_and_adjacent(self):
        # One damaged frame can erase two consecutive checks.
        self.assertEqual(distance(0b01110),2)
        self.assertEqual(distance(0b10101),3)
        self.assertEqual(distance(0b00011),1)

    def test_code(self):
        for errors in range(10):
            word = plan(errors)
            self.assertEqual(len(word),5 if errors==0 else 5*errors+4)
            self.assertEqual(lengths(word)[0],2*errors+1)

    def test_one_frame(self):
        word = plan(1)
        for t in range(len(word)):
            for change in (1,2,3):
                bits = [0]*len(word)
                bits[t] = change
                self.assertEqual(read(bits,1),damage(len(word),t,change))

    def test_one_bit(self):
        book = codes(plan(1),1)
        for k,signal in enumerate(book):
            for j in range(8):
                self.assertEqual(estimate(book,signal^(1<<j),False),k)
