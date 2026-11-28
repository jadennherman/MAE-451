"""Execution timing must survive normal completion and the user's failure case."""
from pathlib import Path
from unittest.mock import patch
import contextlib
import io
import json
import tempfile
import unittest
import Project2


class RuntimeTests(unittest.TestCase):
    def test_normal_run_writes_actual_wall_time(self):
        with tempfile.TemporaryDirectory() as folder:
            def execute():
                Project2._RUNTIME['output_folder']=Path(folder)
                Project2._RUNTIME['geometry_load_build_s']=0.0
            out=io.StringIO()
            with patch.object(Project2,'_main',execute),contextlib.redirect_stdout(out):
                Project2.main()
            record=json.loads((Path(folder)/'runtime_report.json').read_text())
            self.assertGreater(record['total_wall_time_s'],0.)
            self.assertEqual(record['execution_status'],'completed')
            self.assertIn('Actual computer runtime:',out.getvalue())

    def test_error_keeps_exception_and_saves_runtime(self):
        with tempfile.TemporaryDirectory() as folder:
            def execute():
                Project2._RUNTIME['output_folder']=Path(folder)
                raise ValueError('deliberate polar-domain failure')
            with patch.object(Project2,'_main',execute),contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError,'polar-domain'):
                    Project2.main()
            record=json.loads((Path(folder)/'runtime_report.json').read_text())
            self.assertEqual(record['execution_status'],'error')
            self.assertGreater(record['total_wall_time_s'],0.)
            self.assertIn('polar-domain',record['exception'])


if __name__=='__main__':unittest.main()
