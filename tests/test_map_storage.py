"""Provider choices follow the active map directory without touching a scene."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import map_fixture
from fixture.map_overlay.storage import Choice


class Choices(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.config = Path(temp.name)/'config'
        self.data = Path(temp.name)/'map'

    def choice(self,root,name='area-source.txt'):
        return Choice(name,'osm',root,lambda create=True:self.config)

    def test_seed_and_switch(self):
        self.choice(None).save('google_hybrid')
        self.assertEqual(self.choice(self.data).value,'google_hybrid')
        self.assertEqual((self.data/'area-source.txt').read_text(),'google_hybrid')
        self.choice(self.data).save('google_satellite')
        self.assertEqual(self.choice(None).value,'google_hybrid')
        self.assertEqual(self.choice(self.data).value,'google_satellite')
        self.assertEqual(self.choice(self.data.parent/'another').value,'google_hybrid')

    def test_geocoder_default_and_saved_choice(self):
        def provider():
            return Choice('geocoder.txt','nominatim',self.data,lambda create=True:self.config)
        self.assertEqual(provider().value,'nominatim')
        self.assertFalse((self.data/'geocoder.txt').exists())
        provider().save('custom')
        self.assertEqual(provider().value,'custom')
        self.assertEqual((self.data/'geocoder.txt').read_text(),'custom')
        provider().save('nominatim')
        self.assertEqual(provider().value,'nominatim')
        self.assertFalse(self.config.exists())

    def test_unusable_paths_and_failed_write(self):
        self.data.touch()
        self.choice(self.data).save('custom')
        self.assertEqual(self.choice(None).value,'custom')
        other = self.data.parent/'other'
        (other/'area-source.txt').mkdir(parents=True)
        self.choice(other).save('another')
        self.assertEqual(self.choice(None).value,'another')
        self.choice(other,'geocoder.txt').save('local')
        self.assertEqual((other/'geocoder.txt').read_text(),'local')
        writable = self.choice(self.data.parent/'writable')
        with patch('fixture.map_overlay.storage.atomic',side_effect=[PermissionError(),None]) as write:
            writable.save('satellite')
        self.assertEqual(write.call_args.args,(self.config/'area-source.txt',b'satellite'))

    def test_corrupt_choices_are_ignored(self):
        self.data.mkdir()
        for value in (b'../outside',b'',b'a'*64,b'\xff'):
            (self.data/'area-source.txt').write_bytes(value)
            self.assertEqual(self.choice(self.data).value,'osm')
