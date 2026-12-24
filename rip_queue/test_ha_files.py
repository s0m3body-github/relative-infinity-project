from io import BytesIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from .data import sha
from .ha_files import Vault, receive
from .ha_store import Retry


class DurableCopies(unittest.TestCase):
    def setUp(self):
        # Numerical /tmp is a 512 MiB private mount. Exercise the real floor separately.
        self.enterContext(patch("rip_queue.ha_files.SPACE", 0))
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.v = object.__new__(Vault)
        self.v.root = self.root / "objects"
        self.v.root.mkdir()
        self.v.host = "brain-d1"
        self.v.last_good = None
        self.file = self.root / "evidence"
        self.file.write_bytes(b"only the verified payload")
        self.digest = sha(self.file)

    def test_disk_reserve_refuses_publication(self):
        with patch("rip_queue.ha_files.SPACE", 2**62):
            with self.assertRaisesRegex(OSError, "Insufficient disk"):
                self.v.publish(self.file)
        self.assertFalse((self.v.root / self.digest).exists())

    def test_partial_or_wrong_copy_never_published(self):
        target = self.root / "saved"
        for data in (b"partial", b"x" * self.file.stat().st_size):
            with self.assertRaises((ValueError, OSError)):
                receive(BytesIO(data), self.file.stat().st_size, target, self.digest)
            self.assertFalse(target.exists())

    def test_missing_peer_or_wrong_receipt_cannot_acknowledge(self):
        with patch.object(
            self.v,
            "request",
            side_effect=[OSError(), dict(host="brain-d1", digest=self.digest)],
        ):
            with self.assertRaises(Retry):
                self.v.publish(self.file)
        self.assertEqual(sha(self.v.root / self.digest), self.digest)

    def test_fallback_peer_and_repair(self):
        with patch.object(
            self.v,
            "request",
            side_effect=[OSError(), dict(host="brain", digest=self.digest)],
        ):
            ref = self.v.publish(self.file)
        self.assertEqual(ref["peer"], "brain")
        self.v.open(ref).write_bytes(b"damaged")

        def copy(host, op, output):
            self.assertEqual(host, "brain")
            self.assertEqual(op, "get/" + self.digest)
            receive(
                BytesIO(self.file.read_bytes()),
                self.file.stat().st_size,
                output,
                self.digest,
            )

        with patch.object(self.v, "request", side_effect=copy):
            self.assertEqual(sha(self.v.open(ref)), self.digest)

    def test_no_read_from_unverified_directory(self):
        with self.assertRaises(ValueError):
            self.v.open(dict(digest="../evidence"))
