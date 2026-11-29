"""Focused pairing and ambiguity controls; uses only temporary header placeholders."""
import importlib.util, os, tempfile, unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,HERE/path)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj

class PairingTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        self.gopro=self.root/'GoPro';self.gopro.mkdir();self.rec=self.root/'Recorder';self.rec.mkdir()
        os.environ['SYNC_DRIFT_SOURCE']=str(self.root)
        self.inv=module('sync_inventory_under_test','sync_drift_inventory.py')
    def tearDown(self):self.temp.cleanup()
    def make(self,folder,name):(folder/name).write_bytes(b'')
    def test_default_same_folder_only(self):
        self.make(self.rec,'250930_001_0001.WAV');self.inv.ALLOW_SIBLINGS=False
        same,candidate,rule,dirs,error=self.inv.choose_pairing(self.gopro)
        self.assertEqual((same,candidate,rule,dirs,error),({}, {}, 'none', [], None))
    def test_sibling_split_takes_and_precedence(self):
        self.make(self.rec,'250930_001_0002.WAV');self.make(self.rec,'250930_001_0001.WAV');self.inv.ALLOW_SIBLINGS=True
        _,takes,rule,dirs,error=self.inv.choose_pairing(self.gopro)
        self.assertEqual(rule,'sibling');self.assertEqual([Path(p).name for p in takes['250930_001']],['250930_001_0001.WAV','250930_001_0002.WAV'])
        self.make(self.gopro,'250930_002.WAV')
        same,takes,rule,_,_=self.inv.choose_pairing(self.gopro)
        self.assertEqual(rule,'same_folder');self.assertEqual(takes,same);self.assertEqual(list(takes),['250930_002'])
    def test_ambiguous_sibling_folders_are_not_paired(self):
        self.make(self.rec,'250930_001_0001.WAV');other=self.root/'recorder';other.mkdir();self.make(other,'250930_002.WAV');self.inv.ALLOW_SIBLINGS=True
        _,takes,rule,dirs,error=self.inv.choose_pairing(self.gopro)
        self.assertEqual(rule,'ambiguous_sibling_folders');self.assertFalse(takes);self.assertEqual(len(dirs),2);self.assertTrue(error)
    def test_multiple_valid_takes_are_ambiguous(self):
        obj=module('sync_analysis_under_test','sync_drift_analyze.py')
        yes={'dense_fit':{'status':'valid','rms_residual_s':.001},'dense_anchors':[{'fit_inlier':True}]}
        no={'dense_fit':{'status':'coarse_sync_failed'},'dense_anchors':[]}
        best,ambiguous=obj.choose_candidate([no,yes]);self.assertIs(best,yes);self.assertFalse(ambiguous)
        _,ambiguous=obj.choose_candidate([yes,dict(yes)]);self.assertTrue(ambiguous)

if __name__=='__main__':unittest.main()
