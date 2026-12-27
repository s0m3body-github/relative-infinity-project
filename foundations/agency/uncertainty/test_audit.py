from unittest import TestCase
from . import audit


class Score(TestCase):
    def test_integer_changes(self):
        old = dict(samples=16, info=dict(answer=0.25))
        shifted = dict(samples=16, info=dict(answer=0.25+1e-14))
        self.assertFalse(audit.compare(old,shifted)[0])
        self.assertTrue(audit.compare(old,dict(shifted,samples=15))[0])
        self.assertTrue(audit.compare(old,dict(old, info=dict(answer=0.24)))[0])

    def test_target(self):
        from ..regulation import choice as c
        t = 1<<10
        words = c.react(t,c.TAPES)["action"]
        self.assertEqual(audit.final(words),1/2)
