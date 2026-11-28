"""Independent beam/gear checks and sizing/report policy regressions."""
import copy,math,unittest
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from scipy.integrate import trapezoid
from Project2 import make_configuration,derive_geometry
from project2_models import DemoSection,raymer_weights,PistonPropulsion,FT,LBF,G0
from project2_mission import MissionResult,ClosureResult,size_aircraft
from project2_report import wing_structure,gear_metrics,loading_cases,design_studies

class SubmissionTests(unittest.TestCase):
    def setUp(self):
        self.c=make_configuration();self.c['mission']['print_phase_progress']=False
        self.c['aero']['wing_table_cache_directory']=None
        self.p=self.c['demo']['baseline_DESPMTR'];self.g=derive_geometry(self.p)
        self.g['fuselage_wetted_area_ft2']=160.
        self.w=raymer_weights(self.p,self.g,self.c,2400.)

    def test_elliptic_ultimate_loads_and_box_strength(self):
        W=2400*LBF;r=wing_structure(self.p,self.g,self.c,W)
        L=W*1.5*self.c['weights']['flight_limit_load_factor'];b=self.g['wing_span_m']
        self.assertLess(abs(2*trapezoid(r['load_N_m'],r['y_m'])/L-1),.002)
        self.assertLess(abs(r['moment_Nm'][0]/(L*b/(3*math.pi))-1),.005)
        self.assertGreater(r['mass_kg'],r['primary_box_mass_kg'])
        for field in ['normal_margin','shear_margin','cap_buckling_margin','web_buckling_margin']:
            self.assertGreaterEqual(r[field],-1e-10)
        self.assertGreater(r['tip_deflection_ultimate_m'],0)

    def test_gear_overturn_uses_nose_main_contact_edge(self):
        xn=self.g['gear_nose_cad_ft'][0];xm=self.g['gear_main_cad_ft'][0]
        case=dict(pilot_present=True,within_design_gross=True,seats='1000',fuel_gal=0,
                  x_cg_ft=(xn+xm)/2,z_cg_ft=3.)
        r=gear_metrics(self.p,self.g,self.c,[case])[0]
        d=(self.p['gear_track']/2)*(xm-xn)/2/math.hypot(xm-xn,self.p['gear_track']/2)
        self.assertAlmostEqual(r['nose_load_fraction'],.5)
        self.assertAlmostEqual(r['overturn_deg'],math.degrees(math.atan2(3.,d)))
        self.assertAlmostEqual(r['overturn_deg']+r['lateral_tip_angle_deg'],90.)

    def test_loading_cases_include_partial_fuel_at_design_gross(self):
        rows=loading_cases(self.p,self.g,self.c,self.w)
        self.assertTrue(any(0<r['fuel_gal']<48 and abs(r['weight_lbf']-2400)<1e-6 for r in rows))
        self.assertTrue(any(not r['within_design_gross'] for r in rows))
        self.assertTrue(all(0<=r['fuel_gal']<=48 for r in rows))

    def test_advisory_confidence_does_not_exempt_runway_failure(self):
        c=copy.deepcopy(self.c);c['sizing']['confidence_blocks_sizing']=False
        missions=[MissionResult(True,'complete','fixture',range_m=501*1852,
            takeoff_ground_roll_m=700*FT,landing_ground_roll_m=landing*FT,
            fuel_remaining_kg=8.,reserve_required_kg=8.,confidence_min=.5) for landing in (1100,900)]
        closures=[ClosureResult(True,'converged',2400.,27.,0.,0.,[],m,self.w) for m in missions]
        class FixtureSim:
            def __init__(this,p,g,cfg,*args):
                this.prop=PistonPropulsion(p['prop_diameter']*FT,cfg)
                this.aero=SimpleNamespace(trim=lambda *args,**kw:dict(alpha_body_deg=0.,drag_N=500.))
            def mass_cg(this,fuel):return 1000.,np.array([9.,0.,3.5])
        with patch('project2_mission.close_weight',side_effect=closures) as close,patch('project2_mission.MissionSimulator',FixtureSim):
            result=size_aircraft(self.p,self.g,c,None,None,derive_geometry)
        self.assertTrue(result['converged']);self.assertEqual(close.call_count,2)
        self.assertGreater(result['p']['wing_area'],self.p['wing_area'])
        self.assertFalse(result['history'][-1]['section_confidence'])
        self.assertIn('confidence_warning',result['reason'])
        c['sizing']['confidence_blocks_sizing']=True
        with patch('project2_mission.close_weight',return_value=closures[0]),patch('project2_mission.MissionSimulator',FixtureSim):
            strict=size_aircraft(self.p,self.g,c,None,None,derive_geometry)
        self.assertFalse(strict['converged']);self.assertEqual(strict['reason'],'section_data_validation')

if __name__=='__main__':unittest.main()
