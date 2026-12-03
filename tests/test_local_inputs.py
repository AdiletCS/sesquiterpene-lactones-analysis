import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from src import local_inputs


class LocalInputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / 'release'
        self.source = Path(self.temp.name) / 'source'
        (self.root / 'provenance').mkdir(parents=True)
        self.expected = {}
        for name, content in [('data/reference/a.json', b'{}'),
                              ('data/derived/b.csv', b'x\n1\n')]:
            target = self.source / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
            self.expected[name] = hashlib.sha256(content).hexdigest()
        (self.root / 'provenance/local_inputs_sha256.json').write_text(json.dumps(self.expected))
        self.patch = patch.object(local_inputs, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def test_matching_inputs_connect_and_repeat_without_changes(self):
        local_inputs.connect(self.source)
        local_inputs.connect(self.source)
        for name in self.expected:
            self.assertEqual((self.root / name).read_bytes(), (self.source / name).read_bytes())

    def test_bad_source_fails_before_copying_anything(self):
        (self.source / 'data/derived/b.csv').write_bytes(b'changed')
        with self.assertRaisesRegex(ValueError, 'Missing/different input'):
            local_inputs.connect(self.source)
        self.assertFalse((self.root / 'data').exists())

    def test_different_existing_input_is_preserved(self):
        target = self.root / 'data/derived/b.csv'
        target.parent.mkdir(parents=True)
        target.write_bytes(b'keep me')
        with self.assertRaisesRegex(ValueError, 'Refusing to overwrite'):
            local_inputs.connect(self.source)
        self.assertEqual(target.read_bytes(), b'keep me')
        self.assertFalse((self.root / 'data/reference/a.json').exists())
