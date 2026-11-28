"""Validate reduced mission model against direct physics and cache behavior."""
import copy
from pathlib import Path
import tempfile
import unittest
import numpy as np
from Project2 import make_configuration,derive_geometry
from project2_models import (AircraftAerodynamics,FiniteWingTable,PreliminaryTail,
    NonlinearLiftingLine,DemoSection,atmosphere,TabulatedSection)

class TableTests(unittest.TestCase):
    def setUp(self):
        self.cfg=make_configuration();self.cfg['aero']['wing_table_cache_directory']=None
        self.p=self.cfg['demo']['baseline_DESPMTR'];self.g=derive_geometry(self.p)
        self.g['fuselage_wetted_area_ft2']=160.
        self.direct=AircraftAerodynamics(self.p,self.g,self.cfg,DemoSection(),DemoSection(0))
        self.table=FiniteWingTable(self.direct.wing,self.cfg['aero'])

    def test_off_grid_coefficients_against_direct(self):
        for alpha,V,h,flap in [(2.3,52.,750.,0.),(7.4,34.,300.,10.),(-2.4,39.,500.,40.)]:
            air=atmosphere(h)
            exact=self.direct.wing.solve(alpha,V,air,flap)
            table=self.table.solve(alpha,V,air,flap)
            self.assertLess(abs(table.CL-exact.CL),.015)
            self.assertLess(abs(table.CD_profile-exact.CD_profile),.0015)
            self.assertLess(abs(table.CD_induced-exact.CD_induced),.001)
            self.assertLess(abs(table.CM_c4-exact.CM_c4),.002)

    def test_disk_cache_and_geometry_invalidation(self):
        with tempfile.TemporaryDirectory() as folder:
            options=copy.deepcopy(self.cfg['aero']);options['wing_table_cache_directory']=folder
            table=FiniteWingTable(self.direct.wing,options);table._memory.clear()
            expected=table.solve(3.,50.,atmosphere(0))
            self.assertGreater(table.build_solves,0);self.assertTrue(list(Path(folder).glob('*.npz')))
            table._memory.clear();second=FiniteWingTable(self.direct.wing,options)
            actual=second.solve(3.,50.,atmosphere(0))
            self.assertEqual(second.build_solves,0);self.assertEqual(actual.CL,expected.CL)
            self.direct.wing.S*=1.01
            changed=FiniteWingTable(self.direct.wing,options)
            self.assertNotEqual(table.key,changed.key)

    def test_no_extrapolation_or_filling_invalid_nodes(self):
        with self.assertRaises(ValueError):self.table.solve(30.,50.,atmosphere(0))
        values=self.table.slice(1,1,0.).copy();values[10]=np.nan
        self.table._memory[(self.table.key,1,1,0.)]=values
        air=dict(rho=self.table.re[1],mu=1.,a=1/self.table.mach[1])
        with self.assertRaises(ValueError):self.table.solve(self.table.alpha[10],1.,air)
        self.table._memory.clear()

    def test_tail_and_trim_conservation(self):
        reduced=AircraftAerodynamics(self.p,self.g,self.cfg,DemoSection(),DemoSection(0),mission_model=True)
        tail=reduced.tail.solve(3.,50.,atmosphere(0))
        direct=self.direct.tail.solve(3.,50.,atmosphere(0))
        self.assertLess(abs(tail.CL-direct.CL),.025)
        self.assertAlmostEqual(tail.CD_induced,tail.CL**2/(np.pi*reduced.tail.e*reduced.tail.AR))
        cg=np.array([9.,0.,3.5])
        trim=reduced.trim(55.,750.,10500.,cg,compute_trim_drag=False)
        self.assertLess(abs(trim['moment_Nm']),.03)
        self.assertLess(abs(trim['normal_force_residual_N']),.1)
        self.assertTrue(trim['tail_model_valid'])
        self.assertEqual(reduced.tail.solve_calls,0)

    def test_flap_edge_quadrature_does_not_query_unsolved_fourier_angles(self):
        # Reproduces the approach failure mechanism with strict +/- polar bounds.
        # At the solved stations the wing is in-domain. The former dense Fourier
        # downwash lookup queried below -24 deg and incorrectly rejected it.
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'flapped.csv'
            rows=['flap_deg,Re,alpha_deg,cl,cd,cm']
            for flap in [0.,25.]:
                for Re in [2e5,1.6e7]:
                    for alpha in np.arange(-24.,26.01,.25):
                        v=DemoSection().evaluate(alpha,Re,flap_deg=flap)
                        rows.append(','.join(map(str,[flap,Re,alpha,v['cl'],v['cd'],v['cm']])))
            path.write_text('\n'.join(rows))
            aero=AircraftAerodynamics(self.p,self.g,self.cfg,TabulatedSection(path),DemoSection(0))
            wing=aero.wing;air=atmosphere(200.)
            solved=wing.solve(1.73,55.,air,25.)
            raw=1.73-np.degrees(np.arctan(wing.q_D@solved.coefficients))
            self.assertLess(raw.min(),-24.)
            self.assertGreater(solved.alpha_effective_deg.min(),-24.)
            self.assertLess(solved.residual_max,2e-6)
            self.assertGreater(solved.CD_profile,0.)
            table=FiniteWingTable(wing,self.cfg['aero'])
            interpolated=table.solve(1.73,55.,air,25.)
            self.assertTrue(np.isfinite(interpolated.CD_profile))
            self.assertLess(abs(interpolated.CL-solved.CL),.015)
            self.assertLess(abs(interpolated.CD_profile-solved.CD_profile),.002)

    def test_bounded_section_solver_keeps_real_domain(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'section.csv'
            rows=['flap_deg,Re,alpha_deg,cl,cd,cm']
            section=DemoSection()
            for Re in [2e5,1.6e7]:
                for alpha in np.arange(-24.,26.01,.5):
                    v=section.evaluate(alpha,Re)
                    rows.append(f"0,{Re},{alpha},{float(v['cl'])},{float(v['cd'])},{float(v['cm'])}")
            path.write_text('\n'.join(rows))
            wing=NonlinearLiftingLine(9.,14.,1.,TabulatedSection(path))
            for alpha in [-5.,5.,12.]:
                result=wing.solve(alpha,45.,atmosphere(0))
                self.assertLess(result.residual_max,2e-6)
                self.assertTrue(np.all(result.alpha_effective_deg>=-24))
                self.assertTrue(np.all(result.alpha_effective_deg<=26))

if __name__=='__main__':unittest.main()
