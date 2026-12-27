from unittest import TestCase
from . import service as s


class Teaching(TestCase):
    def test_two(self):
        plan = s.compile_plan(2)
        self.assertEqual(plan["table"],["1","01"])
        self.assertGreater(plan["score"],s.BLIND)

    def test_useful_loss(self):
        record = s.verify(32)
        self.assertFalse(record["flags"])
        self.assertTrue(record["witness"])
        self.assertGreater(record["score"],record["greedy"])

    def test_contact(self):
        for flag in (0,1):
            self.assertEqual(s.touch(flag,10,.04)["seen"],flag)
            self.assertEqual(s.touch(flag,2,.04)["seen"],0)
