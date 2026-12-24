import unittest
from . import orientation as o


class Orientation(unittest.TestCase):
    def test_choice(self):
        def losses(x):
            return dict(
                day=sum(x), bins=dict(enumerate(x)), omit={"a": {"day": sum(x)}}
            )

        a, b = losses([2.0, 3.0, 5.0]), losses([1.0, 2.0, 3.0])
        self.assertEqual(o.choose(a, b)["direction"], -1)
        self.assertEqual(o.choose(b, a)["direction"], 1)
        self.assertEqual(o.choose(a, a)["direction"], 1)
        self.assertEqual(o.choose(a, b)["retained_draws"], 0)
        self.assertEqual(o.choose(a, b)["deleted_baseline"], {"a": -1})
        self.assertRaises(ValueError, o.reduce, [])

    def test_calibration(self):
        y = o.r.archive(o.r.TRAIN)
        z = y.z
        cal = o.m.calibration(y)
        chosen = o.choose(o.m.score(y, z, cal, True), o.m.score(y, z.conj(), cal, True))
        self.assertEqual(chosen["direction"], 1)
        self.assertEqual(chosen["retained_draws"], o.DRAWS)
        self.assertEqual(set(chosen["deleted_baseline"].values()), {1})
