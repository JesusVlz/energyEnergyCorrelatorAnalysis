import os
from pathlib import Path
import subprocess
import tempfile
import unittest
REPO=Path(__file__).resolve().parents[2]
class Wrapper(unittest.TestCase):
 @unittest.skipUnless((REPO/'plotting/DrawingClasses.so').is_file(),'requires compiled plotting/DrawingClasses.so')
 def test_forwarding_and_failure(self):
  with tempfile.TemporaryDirectory(prefix='eec-wrapper-') as tmp:
   d=Path(tmp);(d/'input.root').write_text('fixture');(d/'response.root').write_text('fixture')
   binary=d/'bin';binary.mkdir();root=binary/'root';root.write_text('#!/bin/bash\ncp "${@: -1}" "$CAPTURE_DRIVER"\nexit "${FAKE_STATUS:-0}"\n');root.chmod(0o755)
   env=dict(os.environ,PATH=str(binary)+':'+os.environ['PATH'],CAPTURE_DRIVER=str(d/'captured.C'))
   args=['bash',str(REPO/'unfoldEnergyEnergyCorrelators.sh'),str(d/'input.root'),'-o',str(d/'out.root'),'-r',str(d/'response.root'),'-i','6','-c','1','-t','2','-w','1','-e','3','-u','10','-S','456']
   r=subprocess.run(args,env=env,capture_output=True,text=True);self.assertEqual(r.returncode,0,r.stderr)
   driver=(d/'captured.C').read_text();self.assertIn(',0,10,3,1,',driver);self.assertIn(',6,456U,1,2)',driver)
   env['FAKE_STATUS']='17';r=subprocess.run(args,env=env,capture_output=True,text=True);self.assertEqual(r.returncode,17)
   self.assertIn('exit_status=17',(d/'out.root.unfold.log.meta').read_text())
 def test_invalid_args_rejected(self):
  with tempfile.TemporaryDirectory(prefix='eec-wrapper-') as tmp:
   f=Path(tmp)/'a.root';f.write_text('fixture')
   for args in [['-i','6'],['-r',str(f)],['-S','0'],['-u','99'],['-i'],['-t','nan']]:
    r=subprocess.run(['bash',str(REPO/'unfoldEnergyEnergyCorrelators.sh'),str(f),*args],capture_output=True,text=True)
    self.assertNotEqual(r.returncode,0,args)
if __name__=='__main__':unittest.main()
