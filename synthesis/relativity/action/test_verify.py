import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from ..parity import verify


class Evidence(unittest.TestCase):
    def test_series_is_leaf_only(self):
        with tempfile.TemporaryDirectory(dir=Path("build")) as output:

            def check(recipe, after):
                r = dict(
                    id="run",
                    step=1,
                    total=1,
                    status="completed",
                    recipe=recipe,
                    revision="pinned",
                    after=after,
                )
                body = json.dumps(
                    dict(
                        run=r,
                        receipts=[dict(step=0, ok=True)],
                        files={"radial.json": {"data": [{"expected": 3}]}},
                    )
                ).encode()
                Path(output, "run.json").write_bytes(body)
                return verify.read(
                    "run", hashlib.sha256(body).hexdigest(), "pinned", Path(output)
                )

            self.assertEqual(
                check("action-radial", [])[1]["radial.json"][0]["expected"], 3
            )
            for args in (("action-radial", ["hidden"]), ("other", [])):
                with self.assertRaises(ValueError):
                    check(*args)
