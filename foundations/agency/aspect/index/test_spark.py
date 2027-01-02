"""Reduced run of the one-unit study."""
import unittest
from foundations.agency.aspect.index import spark,ignite


class SparkTest(unittest.TestCase):
    def test_spark(self):
        ignite.BURN,spark.EVENTS,spark.MARK,spark.TRIALS = 16,(8,16),16,4
        out = spark.run("macaque71:0.6:1")
        self.assertEqual(sorted(out["decided"]),["1x1","all"])
        self.assertEqual(len(out["decided"]["1x1"]["16"]),2*4)
        self.assertGreater(sum(out["decided"]["all"]["16"]),0)


if __name__=="__main__":
    unittest.main()
