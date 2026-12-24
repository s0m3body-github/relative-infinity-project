"""Both 64-entry targets must survive at the originally printed detector limits."""

import unittest
import numpy as np
from . import coherence_final as f


class Final(unittest.TestCase):
    def test_stack(self):
        a = np.arange(106)
        v = f.stack(
            dict(signed=np.arange(974), fresh={"34-p1": {"result": {"signed": a}}})
        )
        self.assertEqual(len(v), 1038)
        np.testing.assert_array_equal(v[974:], a[f.o.ci.PICK])
