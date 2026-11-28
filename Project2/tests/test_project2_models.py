"""Independent limit/conservation checks. Run: python -m unittest -v.
Synthetic section curves validate numerics, not actual aircraft performance.
"""
import copy
from pathlib import Path
import tempfile
import unittest
import numpy as np
from Project2 import derive_geometry, loaded_cg_cad_ft, cad_position_to_body_m, make_configuration
from project2_models import (FT,LBF,HP,KNOT,atmosphere,raymer_weights,DemoSection,
    TabulatedSection,NonlinearLiftingLine,PistonPropulsion,AircraftAerodynamics,naca4_coordinates)


class LinearSection:
    def evaluate(self,alpha_deg,Re,mach=0.,flap_deg=0.):
        alpha=np.asarray(alpha_deg)
        return dict(cl=2*np.pi*np.radians(alpha),cd=np.zeros_like(alpha)+.01,
                    cm=np.zeros_like(alpha),confidence=np.ones_like(alpha))


class ModelTests(unittest.TestCase):
    def setUp(self):
        self.cfg=make_configuration()
        self.p=self.cfg['demo']['baseline_DESPMTR']
        self.g=derive_geometry(self.p)
        self.g['fuselage_wetted_area_ft2']=160.
        self.weights=raymer_weights(self.p,self.g,self.cfg,2400.)
        self.case=self.weights.loading([190]*4,40.,self.p,self.g,self.cfg)

    def test_standard_atmosphere(self):
        air=atmosphere(0)
        self.assertAlmostEqual(air['rho'],1.225,places=4)
        self.assertAlmostEqual(air['a'],340.294,places=2)
        self.assertLess(atmosphere(3000)['rho'],air['rho'])
        with self.assertRaises(ValueError):atmosphere(12000)

    def test_geometry_and_axis_conversion(self):
        np.testing.assert_allclose([self.g['wing_span_ft'],self.g['wing_MAC_ft']],[30.,160/30])
        np.testing.assert_allclose(loaded_cg_cad_ft([1,3],[[0,0,0],[4,0,2]]),[3,0,1.5])
        np.testing.assert_allclose(cad_position_to_body_m([4,2,3],[3,0,1]),[-FT,2*FT,-2*FT])

    def test_sharp_te_geometry_and_flap(self):
        neutral=naca4_coordinates(.02,.15)
        flap=naca4_coordinates(.02,.15,flap_deg=20)
        np.testing.assert_allclose(neutral[0],neutral[-1],atol=1e-14)
        self.assertLess(flap[0,1],neutral[0,1])

    def test_raymer_weight_bookkeeping_and_fuel_burn(self):
        self.assertAlmostEqual(self.weights.ultimate_load_factor,5.7)
        self.assertAlmostEqual(sum(c.weight_lbf for c in self.weights.components),self.weights.empty_weight_lbf)
        engine=next(c.weight_lbf for c in self.weights.components if c.name=='installed_engine_prop_mounts')
        self.assertAlmostEqual(engine,2.575*285**.922)
        empty_tanks=self.weights.loading([190]*4,0.,self.p,self.g,self.cfg)
        self.assertAlmostEqual(self.case['weight_lbf']-empty_tanks['weight_lbf'],240.)
        self.assertTrue(np.all(np.isfinite(self.case['cg_cad_ft'])))

    def test_fixed_gear_correction_once(self):
        cfg=copy.deepcopy(self.cfg);cfg['weights']['retractable_gear']=True
        retract=raymer_weights(self.p,self.g,cfg,2400.)
        gear=lambda w:sum(c.weight_lbf for c in w.components if c.name.endswith('_gear'))
        self.assertAlmostEqual(gear(retract)-gear(self.weights),.014*2400.)

    def test_zero_wing_fuel_does_not_zero_wing_weight(self):
        cfg=copy.deepcopy(self.cfg);cfg['weights']['wing_fuel_fraction']=0.
        result=raymer_weights(self.p,self.g,cfg,2400.)
        self.assertGreater(result.components[0].weight_lbf,100.)

    def test_elliptical_wing_linear_analytic_limit(self):
        S,b=10.,10.
        wing=NonlinearLiftingLine(b,S,1.,LinearSection(),terms=15,chord_elliptic=True)
        alpha=5.
        result=wing.solve(alpha,50.,atmosphere(0))
        # Our induced angle is atan(w/V), so finite-angle correction is ~0.02%.
        expected=2*np.pi*np.radians(alpha)/(1+2/(b*b/S))
        self.assertLess(abs(result.CL/expected-1),.001)
        self.assertAlmostEqual(result.e,1.,places=6)
        self.assertAlmostEqual(result.CD_induced,result.CL**2/(np.pi*wing.AR),places=8)
        self.assertLess(result.residual_max,1e-6)

    def test_lifting_line_flaps_and_grid_refinement(self):
        kw=dict(span_m=30*FT,area_m2=160*FT**2,taper=1.,section=DemoSection(),
                flap_start_fraction=.13,flap_end_fraction=.6)
        a=NonlinearLiftingLine(**kw,terms=15).solve(5,60,atmosphere(0))
        b=NonlinearLiftingLine(**kw,terms=25).solve(5,60,atmosphere(0))
        flap=NonlinearLiftingLine(**kw,terms=15).solve(5,60,atmosphere(0),flap_deg=10)
        self.assertLess(abs(a.CL/b.CL-1),.015)
        self.assertGreater(flap.CL,a.CL)
        self.assertGreater(flap.CD_profile,a.CD_profile)

    def test_polar_data_interpolation_and_no_extrapolation(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'linear.csv'
            text='flap_deg,Re,alpha_deg,cl,cd,cm\n'
            for Re in [1e6,4e6]:
                for alpha in [-10.,10.]:text+=f'0,{Re},{alpha},{alpha/10},0.01,0\n'
            path.write_text(text)
            polar=TabulatedSection(path)
            self.assertAlmostEqual(float(polar.evaluate(5.,2e6)['cl']),.5)
            with self.assertRaises(ValueError):polar.evaluate(11.,2e6)
            with self.assertRaises(ValueError):polar.evaluate(0.,1e5)

    def test_vector_polar_interpolation_across_flap_brackets(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'grid.csv'
            text='flap_deg,Re,alpha_deg,cl,cd,cm\n'
            for flap in [0.,20.]:
                for Re in [1e6,4e6]:
                    for alpha in [-10.,10.]:
                        cl=.1*alpha+.02*flap+.01*np.log(Re/1e6)
                        text+=f'{flap},{Re},{alpha},{cl},.01,0\n'
            path.write_text(text);polar=TabulatedSection(path)
            alpha=np.array([[-5.,0.],[3.,8.]])
            flap=np.array([[0.,10.],[20.,5.]])
            out=polar.evaluate(alpha,2e6,flap_deg=flap)
            np.testing.assert_allclose(out['cl'],.1*alpha+.02*flap+.01*np.log(2.))
            self.assertEqual(out['cl'].shape,(2,2))

    def test_propeller_static_energy_and_speed_altitude_effects(self):
        prop=PistonPropulsion(self.p['prop_diameter']*FT,self.cfg)
        static=prop.evaluate(0.,0.,1.)
        rho=atmosphere(0)['rho'];power=180*HP*.85
        ideal=(2*rho*prop.area*power**2)**(1/3)
        self.assertAlmostEqual(static['thrust_N']/ideal,1.,places=8)
        self.assertEqual(static['propulsive_efficiency'],0.)
        cruise=prop.evaluate(60.,0.,1.)
        self.assertLess(cruise['thrust_N'],static['thrust_N'])
        self.assertLess(cruise['propulsive_efficiency'],.85)
        self.assertAlmostEqual(cruise['thrust_N']*(60+cruise['induced_velocity_mps']),power,places=5)
        high=prop.evaluate(60.,2000.,1.)
        self.assertLess(high['shaft_power_W'],cruise['shaft_power_W'])
        off=prop.evaluate(60.,0.,engine_on=False)
        self.assertEqual(off['fuel_flow_kg_s'],0.)
        self.assertEqual(off['thrust_N'],0.)

    def test_trim_moment_and_force_balance_and_cg_sensitivity(self):
        aero=AircraftAerodynamics(self.p,self.g,self.cfg,DemoSection(),DemoSection(0.))
        cg=self.case['cg_cad_ft']
        trim=aero.trim(60.,1000.,self.case['weight_N'],cg)
        self.assertLess(abs(trim['moment_Nm']),.02)
        self.assertLess(abs(trim['normal_force_residual_N']),.1)
        aft=aero.trim(60.,1000.,self.case['weight_N'],cg+[.5,0,0])
        self.assertGreater(aft['tail_lift_N'],trim['tail_lift_N'])
        self.assertAlmostEqual(trim['CD'],trim['CD_profile']+trim['CD_induced'],places=12)
        self.assertTrue(np.isfinite(trim['trim_drag_increment_N']))


if __name__=='__main__':unittest.main()
