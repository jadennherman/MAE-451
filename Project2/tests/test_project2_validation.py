"""Confidence provenance, ground recording and independent benchmark conditions."""
from pathlib import Path
from copy import deepcopy
import contextlib,io,json,tempfile,unittest
import numpy as np
from Project2 import make_configuration,derive_geometry
from project2_models import DemoSection,raymer_weights,LBF,G0
from project2_mission import MissionSimulator
from project2_validation import fixed_mass_simulator,run_validation

class ValidationTests(unittest.TestCase):
    def setUp(self):
        self.cfg=make_configuration();self.cfg['mission']['print_phase_progress']=False
        self.cfg['aero']['wing_table_cache_directory']=None
        self.p=self.cfg['demo']['baseline_DESPMTR'];self.g=derive_geometry(self.p)
        self.g['fuselage_wetted_area_ft2']=160.
        self.wing,self.tail=DemoSection(),DemoSection(0)
        self.sim=MissionSimulator(self.p,self.g,self.cfg,
            raymer_weights(self.p,self.g,self.cfg,2400),self.wing,self.tail)

    def test_confidence_contexts_preserve_conservative_raw_minimum(self):
        state=np.array([0.,100.,40.,0.,30.])
        self.sim.current_phase='approach'
        self.sim.note_confidence('airborne',.83,state,flap_deg=25.)
        state[2]=0.;self.sim.current_phase='landing_roll'
        self.sim.note_confidence('ground_reference',.69,state,aerodynamic_force_fraction_of_weight=0.)
        self.sim.note_confidence('stall_limit_flap_25',.91)
        self.assertEqual(self.sim.confidence_min,.69)
        self.assertEqual(self.sim.confidence_audit['airborne']['minimum'],.83)
        ground=self.sim.confidence_audit['ground_reference']
        self.assertEqual(ground['speed_kt'],0.)
        self.assertEqual(ground['aerodynamic_force_fraction_of_weight'],0.)
        self.assertEqual(ground['phase'],'landing_roll')

    def test_ground_recording_resolves_rollout_without_changing_solution(self):
        state=np.array([0.,0.,5.,0.,30.])
        last,t=self.sim.integrate(state,0.,'landing_roll',lambda t,y:[y[2],0.,-1.,0.,0.],
            lambda t,y:y[2],direction=-1,recorder=lambda t,y:dict(braking=True,
                braking_force_N=100.,coefficient_reference_active=True))
        self.assertAlmostEqual(t,5.,places=5)
        self.assertAlmostEqual(last[0],12.5,places=5)
        self.assertGreaterEqual(len(self.sim.rows),6)
        self.assertTrue(all(r['braking'] for r in self.sim.rows))
        self.assertTrue(all(r['braking_force_N']==100 for r in self.sim.rows))

    def test_reference_test_mass_preserves_estimated_cg_and_inputs(self):
        before=deepcopy(self.cfg)
        sim,fuel,cg,weights=fixed_mass_simulator(self.p,self.g,self.cfg,self.wing,self.tail)
        mass,actual=sim.mass_cg(fuel)
        self.assertAlmostEqual(mass*G0/LBF,2400.,places=8)
        np.testing.assert_allclose(actual,cg)
        self.assertEqual(self.cfg,before)
        sim.cfg['mission']['landing_flap_deg']=40
        self.assertEqual(self.cfg['mission']['landing_flap_deg'],25)

    def test_validation_writes_comparisons_without_resizing_or_closure(self):
        before=deepcopy(self.cfg);geometry=deepcopy(self.p)
        with tempfile.TemporaryDirectory() as folder,contextlib.redirect_stdout(io.StringIO()):
            report=run_validation(self.p,self.g,self.cfg,self.wing,self.tail,folder,demo=True)
            stored=json.loads((Path(folder)/'validation_report.json').read_text())
            self.assertTrue(stored['demo_only'])
            self.assertEqual(stored['test_gross_weight_lbf'],2400.)
            self.assertTrue((Path(folder)/'validation_ground_history.csv').exists())
            self.assertTrue((Path(folder)/'handbook_comparison.csv').exists())
            cases={r['case'] for r in report['results']}
            self.assertIn('maximum_level_speed',cases)
            self.assertIn('landing_40deg_handbook_stall_1.15Vs',cases)
            self.assertIn('landing_25deg_handbook_stall_1.15Vs',cases)
        self.assertEqual(self.cfg,before);self.assertEqual(self.p,geometry)

if __name__=='__main__':unittest.main()
