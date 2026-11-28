"""Physical limits, event handling, coupled closure and sizing-geometry checks.
Run with python -m unittest -v. No ESP/NeuralFoil needed for these tests.
"""
import copy
import unittest
from unittest.mock import patch
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from Project2 import make_configuration,derive_geometry
from project2_models import raymer_weights,DemoSection,FT,LBF,G0
from project2_mission import (point_mass_rhs,MissionSimulator,MissionFailure,MissionResult,
    close_weight,estimated_tank_capacity_gal,resize_wing_and_tails,fuel_kg_per_gal)


class MissionTests(unittest.TestCase):
    def setUp(self):
        self.cfg=make_configuration();self.cfg['mission']['print_phase_progress']=False
        self.p=self.cfg['demo']['baseline_DESPMTR'];self.g=derive_geometry(self.p)
        self.g['fuselage_wetted_area_ft2']=160.
        self.w=raymer_weights(self.p,self.g,self.cfg,2400.)
        self.sim=MissionSimulator(self.p,self.g,self.cfg,self.w,DemoSection(),DemoSection(0))

    def test_ballistic_trajectory_and_energy(self):
        initial=np.array([0.,1000.,50.,.15,10.])
        sol=solve_ivp(lambda t,y:point_mass_rhs(y,1000,0,0,0,0,0),(0,3),initial,
                      rtol=1e-10,atol=1e-11)
        x,h,V,gamma,fuel=sol.y[:,-1]
        self.assertAlmostEqual(x,50*np.cos(.15)*3,places=6)
        self.assertAlmostEqual(h,1000+50*np.sin(.15)*3-.5*G0*9,places=6)
        self.assertAlmostEqual(.5*V*V+G0*h,.5*50**2+G0*1000,places=6)
        self.assertEqual(fuel,10.)

    def test_steady_glide_force_balance(self):
        gamma=-.06;m=1000.;V=40.
        state=[0,1000,V,gamma,20]
        rhs=point_mass_rhs(state,m,m*G0*np.cos(gamma),-m*G0*np.sin(gamma),0,0,.01)
        np.testing.assert_allclose(rhs[2:4],[0,0],atol=1e-12)
        self.assertEqual(rhs[4],-.01)

    def test_fuel_burn_changes_mass_and_cg(self):
        full,cgfull=self.sim.mass_cg(100.)
        empty,cgempty=self.sim.mass_cg(0.)
        self.assertAlmostEqual(full-empty,100.)
        np.testing.assert_allclose(cgempty,self.sim.dry_cg)
        self.assertTrue(min(cgempty[0],self.sim.fuel_cg[0])<=cgfull[0]<=max(cgempty[0],self.sim.fuel_cg[0]))

    def test_events_and_fuel_exhaustion_are_not_success(self):
        state=np.array([0.,100.,1.,0.,5.])
        rhs=lambda t,y:[1,0,0,0,-.1]
        y,t=self.sim.integrate(state,0,'unit_segment',rhs,lambda t,y:y[0]-10,max_time_s=30)
        self.assertAlmostEqual(t,10.,places=6);self.assertAlmostEqual(y[4],4.,places=6)
        self.assertGreater(self.sim.phase_timings[-1]['wall_time_s'],0.)
        self.assertGreater(self.sim.phase_timings[-1]['rhs_evaluations'],0)
        state[4]=.5
        with self.assertRaises(MissionFailure) as caught:
            self.sim.integrate(state,0,'unit_segment',rhs,lambda t,y:y[0]-10,max_time_s=30)
        self.assertEqual(caught.exception.reason,'fuel_exhausted')

    def test_control_saturation_does_not_invent_extra_engine_power(self):
        state=np.array([0.,1500.,55.,0.,90.])
        # Deliberately request acceleration at a steep climb angle with low power.
        self.sim.prop.cfg=copy.deepcopy(self.sim.prop.cfg)
        self.sim.prop.cfg['rated_power_hp']=50.
        r=self.sim.control(state,75.,np.radians(5.),0.)
        self.assertTrue(r['throttle_saturated']);self.assertEqual(r['throttle'],1.)
        d=point_mass_rhs(state,r['mass_kg'],r['lift_N'],r['drag_N'],r['thrust_N'],
                         np.radians(r['alpha_body_deg']),r['fuel_flow_kg_s'])
        self.assertLess(d[2],self.cfg['mission']['max_acceleration_mps2'])
        self.assertLess(abs(r['moment_Nm']),.1)

    def test_tail_volume_rules_and_aft_stations(self):
        p=resize_wing_and_tails(self.p,200.,derive_geometry);g=derive_geometry(p)
        def vols(g):return [g['htail_area_ft2']*g['wing_to_htail_c4_dx_ft']/(g['wing_area_ft2']*g['wing_MAC_ft']),
            g['vtail_area_ft2']*g['wing_to_vtail_c4_dx_ft']/(g['wing_area_ft2']*g['wing_span_ft'])]
        np.testing.assert_allclose(vols(g),vols(self.g),rtol=1e-5)
        self.assertAlmostEqual(p['tail_x']+p['tail_chord'],self.p['tail_x']+self.p['tail_chord'],places=9)
        self.assertAlmostEqual(p['fin_x']+p['fin_root_chord'],self.p['fin_x']+self.p['fin_root_chord'],places=9)
        self.assertGreater(estimated_tank_capacity_gal(p,g,self.cfg),estimated_tank_capacity_gal(self.p,self.g,self.cfg))

    def test_sizing_report_serializes_numpy_checks_and_explains_validation_stop(self):
        # Exercise the actual report writer: the calculation used to complete,
        # then fail on nested np.bool_ sizing checks before writing the summary.
        import json,tempfile,io
        from pathlib import Path
        from contextlib import redirect_stdout
        from project2_mission import ClosureResult,run_project_workflow
        mission=MissionResult(np.bool_(True),'complete','report regression',
            range_m=np.float64(500.84*1852),confidence_min=np.float64(.692),
            rows=[dict(phase='landing_roll',time_s=1.,speed_kt=0.,section_confidence_min=.692)])
        closure=ClosureResult(np.bool_(True),'converged',2281.85,27.007,0.,-.0001,[],mission,self.w)
        history=[dict(dash=np.bool_(False),range=np.bool_(True),
                      index=np.int64(1),undefined=np.float64('nan'))]
        sizing=dict(converged=np.bool_(False),reason='section_data_validation',
            history=history,closure=closure,p=self.p,g=self.g,cfg=self.cfg)
        with tempfile.TemporaryDirectory() as folder:
            with patch('project2_mission.size_aircraft',return_value=sizing), \
                 patch('project2_mission.plot_mission'),redirect_stdout(io.StringIO()):
                run_project_workflow('sizing',self.p,self.g,self.cfg,None,None,
                    derive_geometry,None,Path(folder),demo=True)
            saved=json.loads((Path(folder)/'mission_closure_report.json').read_text())
            self.assertIs(saved['sizing']['history'][0]['dash'],False)
            self.assertIs(saved['sizing']['history'][0]['range'],True)
            self.assertIs(saved['mission']['success'],True)
            self.assertIsNone(saved['sizing']['history'][0]['undefined'])
            self.assertEqual(saved['sizing']['history'][0]['index'],1)
            text=(Path(folder)/'mission_summary.txt').read_text()
            self.assertIn('Sizing paused:',text)
            self.assertIn('0.692',text);self.assertIn('0.800',text)
            self.assertTrue((Path(folder)/'sizing_history.csv').exists())
            self.assertTrue((Path(folder)/'confidence_by_phase.csv').exists())

    def test_coupled_closure_against_independent_scalar_root(self):
        cfg=copy.deepcopy(self.cfg)
        # An analytic fuel-demand law isolates the coupled fixed-point algorithm.
        # Actual mission dynamics have separate energy/event/control tests above.
        class AnalyticMission:
            def __init__(this,p,g,cfg,weights,*sections):
                this.cfg=cfg;this.weights=weights
                case=weights.loading(cfg['design']['occupant_weights_lbf'],0,p,g,cfg)
                this.dry_mass=case['mass_kg']
            def simulate(this,fuel):
                W=(this.dry_mass+fuel)*G0/LBF
                burn=(15+.002*W)*fuel_kg_per_gal(this.cfg)
                return MissionResult(True,'complete','analytic test',fuel_burn_kg=burn,
                    reserve_required_kg=5*fuel_kg_per_gal(this.cfg),fuel_remaining_kg=fuel-burn)
        with patch('project2_mission.MissionSimulator',AnalyticMission):
            result=close_weight(self.p,self.g,cfg,None,None)
        payload=sum(cfg['design']['occupant_weights_lbf'])+cfg['weights']['baggage_lbf']
        f=lambda W:raymer_weights(self.p,self.g,cfg,W).empty_weight_lbf+payload+6*(20+.002*W)-W
        expected=brentq(f,1500,3500)
        self.assertTrue(result.converged)
        self.assertLess(abs(result.gross_weight_lbf-expected),1.5)
        self.assertLess(abs(result.fuel_residual_gal),cfg['closure']['fuel_tolerance_gal'])
        cfg['weights']['usable_fuel_gal']=20.;cfg['design']['trial_usable_fuel_gal']=20.
        with patch('project2_mission.MissionSimulator',AnalyticMission):
            failed=close_weight(self.p,self.g,cfg,None,None)
        self.assertFalse(failed.converged);self.assertEqual(failed.reason,'fuel_capacity')


if __name__=='__main__':unittest.main()
