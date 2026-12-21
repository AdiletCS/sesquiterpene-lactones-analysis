import hashlib
from pathlib import Path
import tempfile
import unittest
import zipfile

from src.release import unpack_verified


class ArchivePreparationTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.archive=self.root/'inputs.zip'
        self.destination=self.root/'prepared'
        self.values={'data/reference/a.json':b'{}','data/derived/b.csv':b'x\n1\n'}
        self.expected={n:hashlib.sha256(v).hexdigest() for n,v in self.values.items()}
        self.write_archive(self.values)

    def write_archive(self,values):
        with zipfile.ZipFile(self.archive,'w') as z:
            for name,value in values.items():z.writestr(name,value)

    def test_matching_inputs_unpack_and_repeat_without_changes(self):
        self.assertEqual(unpack_verified(self.archive,self.destination,self.expected),2)
        self.assertEqual(unpack_verified(self.archive,self.destination,self.expected),0)
        for name,value in self.values.items():self.assertEqual((self.destination/name).read_bytes(),value)

    def test_corrupt_member_fails_before_any_copy(self):
        changed=dict(self.values);changed['data/derived/b.csv']=b'changed'
        self.write_archive(changed)
        with self.assertRaisesRegex(ValueError,'SHA256 mismatch'):
            unpack_verified(self.archive,self.destination,self.expected)
        self.assertFalse(self.destination.exists())

    def test_different_existing_input_is_preserved(self):
        target=self.destination/'data/derived/b.csv'
        target.parent.mkdir(parents=True);target.write_bytes(b'keep me')
        with self.assertRaisesRegex(ValueError,'Refusing to overwrite'):
            unpack_verified(self.archive,self.destination,self.expected)
        self.assertEqual(target.read_bytes(),b'keep me')
        self.assertFalse((self.destination/'data/reference/a.json').exists())
