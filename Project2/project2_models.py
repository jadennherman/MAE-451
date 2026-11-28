"""MAE 451 discipline models. SI at model boundaries; Raymer equations in
specified British units. See METHODS.md for assumptions and provenance.

This module supplies discipline models. project2_mission.py handles integration,
closure and sizing; numerical results still require validation before design use.
"""
from dataclasses import dataclass, field
from pathlib import Path
import csv
import math
import warnings
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import trapezoid

FT = 0.3048
LBF = 4.4482216152605
LBM = 0.45359237
HP = 745.69987158227
G0 = 9.80665
KNOT = 1852 / 3600
USGAL = 0.003785411784


def atmosphere(altitude_m, delta_T_K=0.0):
    """ISA troposphere, 0-11 km; temperature offset at fixed ISA pressure.
    Returns density, dynamic viscosity (Sutherland), sound speed and pressure.
    Altitudes are geopotential, suitable for this preliminary GA model.
    """
    if not np.isfinite(altitude_m) or not 0 <= altitude_m <= 11000:
        raise ValueError("Atmosphere supports 0 <= geopotential altitude <= 11000 m.")
    standard_T = 288.15 - .0065 * altitude_m
    T = standard_T + delta_T_K
    if T <= 0:
        raise ValueError("Atmospheric temperature must be positive.")
    pressure = 101325 * (standard_T / 288.15)**(G0 / (287.05287 * .0065))
    rho = pressure / (287.05287 * T)
    mu = 1.716e-5 * (T / 273.15)**1.5 * (273.15 + 110.4) / (T + 110.4)
    return {"rho": rho, "mu": mu, "a": math.sqrt(1.4 * 287.05287 * T),
            "p": pressure, "T": T}


@dataclass
class Component:
    name: str
    weight_lbf: float
    cg_cad_ft: np.ndarray
    basis: str


@dataclass
class WeightResult:
    components: list
    empty_weight_lbf: float
    empty_cg_cad_ft: np.ndarray
    trial_gross_weight_lbf: float
    q_cruise_psf: float
    ultimate_load_factor: float

    def loading(self, occupants_lbf, fuel_usable_gal, p, g, cfg):
        """Loading case; pilot is occupant 0. Unusable fuel already in empty.
        Four weights are explicit, permitting empty seats; loading order and
        fuel station are assumptions, not Piper certified W&B data.
        """
        occupants = np.asarray(occupants_lbf, dtype=float)
        if occupants.shape != (4,) or np.any(occupants < 0) or not np.all(np.isfinite(occupants)):
            raise ValueError("Supply four finite nonnegative occupant weights in lbf.")
        if not 0 <= fuel_usable_gal <= cfg["weights"]["usable_fuel_gal"]:
            raise ValueError("Usable fuel is outside configured tank capacity.")
        wcfg = cfg["weights"]
        components = list(self.components)
        lx = p["fuse_length"] / 23.5
        for i, w in enumerate(occupants):
            x = wcfg["front_occupant_x_ft"] if i < 2 else wcfg["rear_occupant_x_ft"]
            components.append(Component(f"occupant_{i+1}", float(w),
                np.array([x*lx, (-1 if i % 2 == 0 else 1)*.75, wcfg["occupant_cg_z_ft"]]),
                "Assumed seated body CG; not seat-box centroid"))
        components += [
            Component("baggage", wcfg["baggage_lbf"],
                      np.array([wcfg["baggage_x_ft"]*lx, 0, 3.5]), "Assumed payload"),
            Component("usable_fuel", fuel_usable_gal*wcfg["fuel_density_lbf_per_gal"],
                      fuel_cg(p, g, cfg), "Assumed symmetric wing tanks, fixed CG")]
        weights = np.array([c.weight_lbf for c in components])
        cg = np.average([c.cg_cad_ft for c in components], axis=0, weights=weights)
        weight = float(weights.sum())
        xle = g["wing_MAC_LE_cad_ft"][0]
        # %MAC uses the reference chord's longitudinal projection in CAD axes.
        mac_x = g["wing_MAC_ft"]*math.cos(math.radians(p["wing_incidence"]))
        return {"components": components, "weight_lbf": weight, "weight_N": weight*LBF,
                "mass_kg": weight*LBF/G0, "cg_cad_ft": cg,
                "cg_percent_MAC": 100*(cg[0]-xle)/mac_x,
                "gross_weight_margin_lbf": self.trial_gross_weight_lbf-weight}


def fuel_cg(p, g, cfg):
    fraction = cfg["weights"]["fuel_cg_root_chord_fraction"]
    iw = math.radians(p["wing_incidence"])
    return np.array([p["wing_x"]+fraction*g["wing_root_chord_ft"]*math.cos(iw),
                     0.0, p["wing_z"]-.1])


def raymer_weights(p, g, cfg, gross_weight_lbf):
    """Raymer 15.46-15.59, supplied pp. 575-579: GA metal-aircraft regressions.

    Weights: lbf (numerically Raymer's 'lb'); areas ft^2; q lbf/ft^2;
    lengths ft EXCEPT extended landing gear lengths in inches; fuel US gal.
    Nz = 1.5 * limit flight factor; Nl = 1.5 * selected limit landing factor.
    No arbitrary safety/growth multiplier is hidden in these equations.
    """
    w = cfg["weights"]
    W = float(gross_weight_lbf)
    if W <= 0 or not math.isfinite(W):
        raise ValueError("Gross-weight trial must be finite and positive.")
    Nz = 1.5 * w["flight_limit_load_factor"]
    Nl = 1.5 * w["landing_limit_load_factor"]
    air = atmosphere(cfg["design"]["cruise_altitude_ft"]*FT)
    q = .5*air["rho"]*(cfg["design"]["cruise_speed_kt"]*KNOT)**2 / (LBF/FT**2)
    if Nz <= 0 or Nl <= 0 or q <= 0:
        raise ValueError("Load factors and design cruise q must be positive.")
    Sw, A, lam, tc = g["wing_area_ft2"], g["wing_AR"], p["wing_taper"], p["wing_tc"]
    cw = math.cos(math.radians(g["wing_sweep_c4_deg"]))
    ch = 1.0  # current rectangular, unswept horizontal tail
    cv = math.cos(math.radians(g["vtail_sweep_c4_deg"]))
    Sh, Sv = g["htail_area_ft2"], g["vtail_area_ft2"]
    total_gal = w["usable_fuel_gal"] + w["unusable_fuel_gal"]
    # Wfw = fuel in wing at design loading, not guessed from wing solid volume.
    Wfw = total_gal * w["fuel_density_lbf_per_gal"] * w["wing_fuel_fraction"]
    wing_fuel_term = Wfw**.0035 if Wfw > 0 else 1.0
    wing = .036*Sw**.758*wing_fuel_term*(A/cw**2)**.6*q**.006*lam**.04*(100*tc/cw)**-.3*(Nz*W)**.49
    ht = .016*(Nz*W)**.414*q**.168*Sh**.896*(100*w["htail_tc"]/ch)**-.12*(g["htail_AR"]/ch**2)**.043
    # Horizontal-tail taper = 1, so lambda_ht^-0.02 = 1.
    vt = .073*(1+.2*w["Ht_over_Hv"])*(Nz*W)**.376*q**.122*Sv**.873*(100*w["vtail_tc"]/cv)**-.49*(g["vtail_AR"]/cv**2)**.357*max(.2,g["vtail_taper"])**.039
    # Use structural fuselage length, NOT overall spinner-to-tail length.
    structural_L = w["fuselage_structural_length_ft_at_baseline"] * p["fuse_length"]/23.5
    depth = w["fuselage_structural_depth_ft"]
    Sf = g["fuselage_wetted_area_ft2"]
    Lt = g["wing_to_htail_c4_dx_ft"]
    if min(structural_L, depth, Sf, Lt) <= 0:
        raise ValueError("Raymer structural fuselage dimensions/wetted area/tail arm must be positive.")
    fuse = .052*Sf**1.086*(Nz*W)**.177*Lt**-.051*(structural_L/depth)**-.072*q**.241
    fuse += w["pressurization_weight_lbf"]
    # Landing weight is an explicit fraction of the gross-weight trial.
    Wl = W * w["landing_weight_fraction"]
    main = .095*(Nl*Wl)**.768*(w["main_gear_extended_length_in"]/12)**.409
    nose = .125*(Nl*Wl)**.566*(w["nose_gear_extended_length_in"]/12)**.845
    # Raymer's note: reduce TOTAL gear weight by 1.4% of TOGW if not retractable.
    if not w["retractable_gear"]:
        reduction = .014*W
        if reduction >= main+nose:
            raise ValueError("Fixed-gear empirical correction exceeds predicted gear weight.")
        factor = (main+nose-reduction)/(main+nose)
        main, nose = main*factor, nose*factor
    engine = 2.575*w["engine_dry_weight_lbf"]**.922*w["engine_count"]
    # Eq 15.52 already includes propeller and engine mounts; don't add them twice.
    Vi_over_Vt = w["integral_tank_volume_fraction"]
    fuel_system = 2.49*total_gal**.726*(1/(1+Vi_over_Vt))**.363*w["fuel_tank_count"]**.242*w["engine_count"]**.157
    controls = .053*structural_L**1.536*g["wing_span_ft"]**.371*(Nz*W*1e-4)**.8
    mach = cfg["design"]["dash_speed_kt"]*KNOT/air["a"]
    hydraulics = w["Kh"]*W**.8*mach**.5
    avionics = 2.117*w["uninstalled_avionics_lbf"]**.933
    electrical = 12.57*(fuel_system+avionics)**.51
    aircon = (0.0 if not w["air_conditioning"] else .265*W**.52*4**.68*avionics**.17*mach**.08)
    furnishings = .0582*W-65
    if furnishings < 0:
        raise ValueError("Furnishings regression is outside its applicable weight range.")
    lx = p["fuse_length"]/23.5
    wing_cg = np.array([p["wing_x"]+.40*g["wing_MAC_ft"], 0, p["wing_z"]])
    entries = [
        ("wing", wing, wing_cg, "Raymer 15.46"),
        ("horizontal_tail", ht, g["htail_quarter_MAC_cad_ft"]+np.array([.15*p["tail_chord"],0,0]), "Raymer 15.47"),
        ("vertical_tail", vt, g["vtail_quarter_MAC_cad_ft"], "Raymer 15.48"),
        ("fuselage", fuse, [10.7*lx,0,3.8], "Raymer 15.49"),
        ("main_gear", main, [p["gear_main_x"]*lx,0,1.6], "Raymer 15.50; fixed-gear correction if selected"),
        ("nose_gear", nose, [(p["gear_main_x"]-p["gear_wheelbase"])*lx,0,1.6], "Raymer 15.51; fixed-gear correction if selected"),
        ("installed_engine_prop_mounts", engine, [w["engine_cg_x_ft"]*lx,0,p["prop_z"]], "Raymer 15.52, combined installed group"),
        ("fuel_system", fuel_system, fuel_cg(p,g,cfg), "Raymer 15.53"),
        ("flight_controls", controls, [11*lx,0,3.3], "Raymer 15.54"),
        ("hydraulics_brakes", hydraulics, [9*lx,0,2.8], "Raymer 15.55, selected Kh"),
        ("electrical", electrical, [6.5*lx,0,3.4], "Raymer 15.56"),
        ("installed_avionics", avionics, [6.0*lx,0,4.2], "Raymer 15.57"),
        ("air_conditioning", aircon, [8*lx,0,3.5], "Raymer 15.58, zero if absent"),
        ("furnishings", furnishings, [9*lx,0,3.5], "Raymer 15.59"),
        ("instruments", w["instruments_allowance_lbf"], [6*lx,0,4.2], "Explicit allowance: GA excerpt has no separate instrument equation"),
        ("operating_fluids", w["operating_fluids_lbf"], [3*lx,0,3.5], "Explicit oil/other fluid allowance; avoid duplication with engine basis"),
        ("unusable_fuel", w["unusable_fuel_gal"]*w["fuel_density_lbf_per_gal"], fuel_cg(p,g,cfg), "Included in operational empty-weight convention"),
    ]
    components = [Component(n,float(v),np.asarray(cg,dtype=float),basis) for n,v,cg,basis in entries]
    values = np.array([c.weight_lbf for c in components])
    if np.any(~np.isfinite(values)) or np.any(values < 0):
        raise ValueError("Nonphysical empirical component weight.")
    return WeightResult(components, float(sum(values)), np.average(
        [c.cg_cad_ft for c in components],axis=0,weights=values), W, q, Nz)


def naca4_coordinates(camber, thickness, camber_position=.4, n=121, flap_deg=0.0, hinge=.75):
    """Sharp-TE NACA four-digit coordinates matching stock CSM naca geometry.
    Selig ordering. Positive plain flap deflection is trailing edge down.
    Deflected shape is ANALYTICAL: visible CSM control surfaces remain neutral.
    """
    x = .5*(1-np.cos(np.linspace(0,np.pi,n)))
    t = 5*thickness*(.2969*np.sqrt(x)-.126*x-.3516*x*x+.2843*x**3-.1036*x**4)
    yc = np.zeros_like(x); slope = np.zeros_like(x)
    if camber:
        p = camber_position
        yc = np.where(x < p, camber/p**2*(2*p*x-x*x), camber/(1-p)**2*((1-2*p)+2*p*x-x*x))
        slope = np.where(x < p, 2*camber/p**2*(p-x), 2*camber/(1-p)**2*(p-x))
    angle = np.arctan(slope)
    upper = np.column_stack([x-t*np.sin(angle), yc+t*np.cos(angle)])
    lower = np.column_stack([x+t*np.sin(angle), yc-t*np.cos(angle)])
    coords = np.vstack([upper[::-1],lower[1:]])
    if flap_deg:
        p = camber_position
        yh = 0 if not camber else (camber/p**2*(2*p*hinge-hinge**2) if hinge < p else
                                   camber/(1-p)**2*((1-2*p)+2*p*hinge-hinge**2))
        a = math.radians(-flap_deg)
        rot = np.array([[math.cos(a),-math.sin(a)],[math.sin(a),math.cos(a)]])
        mask = coords[:,0] > hinge
        coords[mask] = (coords[mask]-[hinge,yh]) @ rot.T + [hinge,yh]
    return coords


class DemoSection:
    """Synthetic engineering curves for SOFTWARE CHECKS ONLY, not airfoil data.
    Deliberately explicit: never used silently if NeuralFoil/CSV is unavailable.
    """
    label = "DEMO synthetic polar: not suitable for aircraft conclusions"
    def __init__(self, camber=0.02): self.camber=camber
    def evaluate(self, alpha_deg, Re, mach=0.0, flap_deg=0.0):
        a,Re,flap = np.broadcast_arrays(alpha_deg,Re,flap_deg)
        a0 = -100*self.camber - .55*flap
        raw = 2*np.pi*np.radians(a-a0)
        maximum = 1.5 + .018*np.abs(flap)
        cl = raw/(1+(np.abs(raw)/maximum)**8)**.125
        cl *= np.maximum(.2, 1-.025*np.maximum(np.abs(a-a0)-16,0))
        cd = .008*(np.maximum(Re,1e4)/3e6)**-.2 + .009*cl**2 + .00004*flap**2
        cd += .025*np.maximum(np.abs(a-a0)-14,0)**1.2
        cm = np.zeros_like(cl)-2.5*self.camber-.004*flap
        return {"cl":cl,"cd":cd,"cm":cm,"confidence":np.ones_like(cl)}


class TabulatedSection:
    """Real-data adapter: CSV columns flap_deg,Re,alpha_deg,cl,cd,cm.
    Optional confidence column; all tables must share a complete rectangular
    Re/alpha grid at each flap. No Re/alpha/flap extrapolation or clipping.
    Interpolates log(Re); include multiple Re for a nonrectangular wing.
    """
    def __init__(self, path):
        self.label = f"CSV: {path}"
        self.tables = {}
        data = np.genfromtxt(path,delimiter=",",names=True)
        for flap in np.unique(data["flap_deg"]):
            rows = data[data["flap_deg"] == flap]
            re = np.unique(rows["Re"]); alpha = np.unique(rows["alpha_deg"])
            if np.any(re <= 0) or not np.all(np.isfinite(re)):
                raise ValueError("Polar Reynolds numbers must be finite and positive.")
            if min(len(re),len(alpha)) < 2 or len(rows) != len(re)*len(alpha):
                raise ValueError(f"{path}: provide a complete grid with >=2 Re/alpha values per flap.")
            cube = np.empty((len(re),len(alpha),4))
            seen = set()
            for row in rows:
                i,j = np.searchsorted(re,row["Re"]),np.searchsorted(alpha,row["alpha_deg"])
                if (i,j) in seen: raise ValueError("Duplicate polar grid point.")
                seen.add((i,j))
                cube[i,j] = [row["cl"],row["cd"],row["cm"],
                             row["confidence"] if "confidence" in data.dtype.names else 1]
            if not np.all(np.isfinite(cube)) or np.any(cube[:,:,1] < 0):
                raise ValueError("Nonfinite or negative-drag section data.")
            self.tables[float(flap)] = RegularGridInterpolator((np.log(re),alpha),cube,bounds_error=True)
        self.flaps = np.array(sorted(self.tables))

    def evaluate(self, alpha_deg, Re, mach=0.0, flap_deg=0.0):
        a,re,f = np.broadcast_arrays(alpha_deg,Re,flap_deg)
        if np.any(re <= 0) or np.any(np.abs(mach) > .35):
            raise ValueError("Section model requires Re>0 and Mach <=0.35.")
        if np.any(f < self.flaps[0]) or np.any(f > self.flaps[-1]):
            raise ValueError("Flap deflection outside supplied polar data.")
        # Batch equal flap brackets; avoid hundreds of Python interpolation calls
        # at every ODE evaluation. Same interpolation law and strict bounds.
        flat_a,flat_re,flat_f=a.ravel(),re.ravel(),f.ravel()
        out_flat=np.empty((flat_a.size,4))
        # Most calls have one uniform flap setting (tail or a clean wing).
        # A 1D unique avoids repeatedly sorting 2D bracket arrays in ODE loops.
        flap_values=[flat_f[0]] if np.all(flat_f==flat_f[0]) else np.unique(flat_f)
        for fval in flap_values:
            j=min(int(np.searchsorted(self.flaps,fval)),len(self.flaps)-1)
            i=j if self.flaps[j]==fval else max(j-1,0)
            mask=flat_f==fval
            pts=np.column_stack([np.log(flat_re[mask]),flat_a[mask]])
            def interpolate(k):
                table=self.tables[self.flaps[k]]
                outside=np.zeros(len(pts),dtype=bool)
                for dimension,grid in enumerate(table.grid):
                    outside|=(pts[:,dimension]<grid[0])|(pts[:,dimension]>grid[-1])
                if np.any(outside):
                    point=pts[np.flatnonzero(outside)[0]]
                    raise ValueError(
                        f"Section polar query outside coverage: effective alpha={point[1]:.3f} deg "
                        f"(allowed {table.grid[1][0]:g} to {table.grid[1][-1]:g}); "
                        f"Re={np.exp(point[0]):.4g} "
                        f"(allowed {np.exp(table.grid[0][0]):.4g} to {np.exp(table.grid[0][-1]):.4g}); "
                        f"flap={fval:g} deg. Solver trial values may differ from converged flight angles."
                    )
                return table(pts)
            v0=interpolate(i)
            if i==j:out_flat[mask]=v0
            else:
                t=(fval-self.flaps[i])/(self.flaps[j]-self.flaps[i])
                out_flat[mask]=(1-t)*v0+t*interpolate(j)
        out=out_flat.reshape(a.shape+(4,))
        # Tables describe incompressible sections. Low-Mach PG correction only
        # to lift and moment; no invented wave drag in this GA Mach range.
        beta=np.sqrt(1-np.asarray(mach)**2)
        return {"cl":out[...,0]/beta,"cd":out[...,1],"cm":out[...,2]/beta,
                "confidence":out[...,3]}


class NeuralFoilSection(TabulatedSection):
    """Generate/cache nonlinear section tables using real NeuralFoil inference.
    Requires optional neuralfoil package (and its dependencies). No fake fallback.
    Negative/large deflections require appropriate tables; grid bounds are strict.
    NACA geometry is generated from ESP camber/thickness, not a hardcoded name.
    """
    def __init__(self, camber, thickness, flaps=(0,10,25,40), hinge=.75):
        try:
            import neuralfoil as nf
        except ImportError as exc:
            raise ImportError("Install neuralfoil in the selected ESP Python environment, "
                "or supply --polar-dir with wing.csv and tail.csv. --demo uses synthetic "
                "curves for checking software only.") from exc
        self.label="NeuralFoil xlarge, sharp-TE NACA geometry; inspect confidence"
        self.tables={};self.flaps=np.asarray(sorted(flaps),dtype=float)
        re=np.array([2e5,5e5,1e6,2e6,4e6,8e6,1.6e7])
        alpha=np.arange(-24.,26.01,.25)
        RR,AA=np.meshgrid(re,alpha,indexing="ij")
        for flap in self.flaps:
            coordinates=naca4_coordinates(camber,thickness,flap_deg=flap,hinge=hinge)
            result=nf.get_aero_from_coordinates(coordinates=coordinates,
                       alpha=AA.ravel(),Re=RR.ravel(),n_crit=9.0,model_size="xlarge")
            values=np.stack([np.asarray(result[k]).reshape(RR.shape)
                for k in ["CL","CD","CM","analysis_confidence"]],axis=-1)
            if not np.all(np.isfinite(values)) or np.any(values[...,1] < 0):
                raise ValueError("NeuralFoil produced invalid section data.")
            self.tables[float(flap)]=RegularGridInterpolator((np.log(re),alpha),values,bounds_error=True)


@dataclass
class WingSolution:
    CL: float
    CD_profile: float
    CD_induced: float
    CM_c4: float
    e: float
    y_m: np.ndarray
    chord_m: np.ndarray
    section_cl: np.ndarray
    alpha_effective_deg: np.ndarray
    confidence_min: float
    residual_max: float
    coefficients: np.ndarray = field(repr=False)


class NonlinearLiftingLine:
    """Symmetric straight-wing Fourier LLT driven by nonlinear 2D polar data.
    L06 slides 25-27,37-39. Nonlinear airfoil -> induced angle -> circulation
    iteration, not CL=cl or a prescribed wing CL. Unswept/modest-dihedral model;
    classic planar LLT neglects explicit 3D dihedral/wake deformation.
    """
    def __init__(self, span_m, area_m2, taper, section, terms=15,
                 flap_start_fraction=0.0, flap_end_fraction=0.0,
                 exposed_center_width_m=0.0, chord_elliptic=False):
        if min(span_m,area_m2,taper) <= 0 or terms < 3:
            raise ValueError("Positive span, area, taper and >=3 Fourier terms required.")
        self.b,self.S,self.taper,self.section=span_m,area_m2,taper,section
        self.AR=span_m**2/area_m2
        self.n=np.arange(1,2*terms,2)
        self.theta=np.arange(1,terms+1)*np.pi/(2*terms)
        self.y=.5*self.b*np.cos(self.theta)
        self.elliptic=chord_elliptic
        self.B=np.sin(self.theta[:,None]*self.n)
        self.D=self.B*self.n/np.sin(self.theta[:,None])
        self.c=self.chord(self.y)
        self.flap_start,self.flap_end=flap_start_fraction,flap_end_fraction
        self.exposed_width=exposed_center_width_m
        self.solve_calls=0
        # Geometry-only quadrature matrices are identical at every flight step.
        self.q_theta=np.linspace(1e-5,np.pi/2,401)
        self.q_y=.5*self.b*np.cos(self.q_theta)
        self.q_c=self.chord(self.q_y)
        self.q_B=np.sin(self.q_theta[:,None]*self.n)
        self.q_D=self.q_B*self.n/np.sin(self.q_theta[:,None])
        self.q_exposed=(self.q_y>=self.exposed_width/2).astype(float)
        self.q_MAC=-2*trapezoid(self.q_c*self.q_c,self.q_y)/self.S

    def chord(self,y):
        if self.elliptic:
            return 4*self.S/(np.pi*self.b)*np.sqrt(np.maximum(1e-12,1-(2*y/self.b)**2))
        cr=2*self.S/(self.b*(1+self.taper))
        return cr*(1-(1-self.taper)*np.abs(y)/(.5*self.b))

    def flap(self,y,flap_deg):
        f=np.abs(y)/(.5*self.b)
        return np.where((f>=self.flap_start)&(f<=self.flap_end),flap_deg,0.0)

    def solve(self,alpha_deg,V_mps,air,flap_deg=0.0,initial=None):
        self.solve_calls+=1
        if V_mps <= 0: raise ValueError("LLT requires positive airspeed.")
        mach=V_mps/air["a"]
        Re=air["rho"]*V_mps*self.c/air["mu"]
        flap=self.flap(self.y,flap_deg)
        def residual(A):
            effective=alpha_deg-np.degrees(np.arctan(self.D@A))
            cl=self.section.evaluate(effective,Re,mach,flap)["cl"]
            return 4*self.b/self.c*(self.B@A)-cl
        if initial is None:
            zero=self.section.evaluate(np.zeros_like(Re),Re,mach,flap)["cl"]
            plus=self.section.evaluate(np.ones_like(Re),Re,mach,flap)["cl"]
            slope=np.maximum(.1,(plus-zero)/np.radians(1.))
            initial=np.linalg.solve(4*self.b/self.c[:,None]*self.B+slope[:,None]*self.D,
                                    zero+slope*np.radians(alpha_deg))
        def jacobian(A):
            downwash_ratio=self.D@A
            effective=alpha_deg-np.degrees(np.arctan(downwash_ratio))
            da=.002
            plus=self.section.evaluate(effective+da,Re,mach,flap)["cl"]
            minus=self.section.evaluate(effective-da,Re,mach,flap)["cl"]
            slope=(plus-minus)/np.radians(2*da)
            return (4*self.b/self.c)[:,None]*self.B+(slope/(1+downwash_ratio**2))[:,None]*self.D
        # Damped Newton: reject invalid trial steps rather than extrapolating
        # section data or aborting on the first out-of-domain root trial.
        A=np.asarray(initial,dtype=float).copy()
        for _ in range(12):
            try:
                r=residual(A);break
            except ValueError:A*=.5
        else:raise ValueError("No in-domain LLT initialization.")
        for _ in range(45):
            err=float(np.max(np.abs(r)))
            if err<2e-7:break
            step=np.linalg.solve(jacobian(A),-r)
            for damping in 0.5**np.arange(18):
                trial=A+damping*step
                try:rr=residual(trial)
                except ValueError:continue
                if np.linalg.norm(rr)<np.linalg.norm(r):
                    A,r=trial,rr;break
            else:raise RuntimeError("LLT could not find an improving in-domain step.")
        err=float(np.max(np.abs(residual(A))))
        if err>2e-6 or not np.all(np.isfinite(A)):
            raise RuntimeError(f"Nonlinear LLT did not converge (max cl residual {err:.3g}).")
        CL=np.pi*self.AR*A[0]
        CDi=np.pi*self.AR*np.sum(self.n*A*A)
        e=CL*CL/(np.pi*self.AR*CDi) if CDi>1e-14 else 1.0
        # Dense semispan integration, avoiding derivative singularity at tips.
        y,c,B=self.q_y,self.q_c,self.q_B
        # Evaluate section data ONLY at the nonlinear collocation stations.
        # Fourier downwash can ring near a discontinuous flap edge. Querying
        # polars at extra, unsolved quadrature stations can then demand invalid
        # effective angles even though every solved section is in-domain.
        nodal_alpha=alpha_deg-np.degrees(np.arctan(self.D@A))
        nodal=self.section.evaluate(nodal_alpha,Re,mach,flap)
        def strip_interpolate(values):
            result=np.empty_like(y)
            # Distinguish the inboard and outboard clean strips as well.
            def regions(stations):
                fraction=np.abs(stations)/(.5*self.b)
                if flap_deg==0:return np.zeros_like(fraction,dtype=int)
                return np.where(fraction<self.flap_start,0,
                       np.where(fraction<=self.flap_end,1,2))
            nodal_region,dense_region=regions(self.y),regions(y)
            for region in np.unique(dense_region):
                nodes=nodal_region==region;points=dense_region==region
                if not np.any(nodes):
                    raise ValueError("No LLT stations within a flap region; increase Fourier terms.")
                # Do not interpolate across the physical flap discontinuity.
                result[points]=np.interp(y[points],self.y[nodes][::-1],
                                         np.asarray(values)[nodes][::-1])
            return result
        effective=strip_interpolate(nodal_alpha)
        vals={key:strip_interpolate(nodal[key]) for key in ('cd','cm','confidence')}
        exposed=self.q_exposed
        integrate=lambda z: -2*trapezoid(z,y)
        CDp=integrate(vals["cd"]*c*exposed)/self.S
        mac=self.q_MAC
        CM=integrate(vals["cm"]*c*c)/(self.S*mac)
        cl=4*self.b/c*(B@A)
        return WingSolution(float(CL),float(CDp),float(CDi),float(CM),float(e),
            y.copy(),c.copy(),cl,effective,float(np.min(nodal["confidence"])),err,A)


class FiniteWingTable:
    """Reusable nonlinear LLT coefficients versus alpha, log(unit Re), Mach.

    Reynolds/Mach slices are built on demand, then cached in memory and on disk.
    Invalid LLT nodes stay invalid; interpolation never fills/extrapolates them.
    Spanwise distributions remain available through the direct LLT model.
    """
    _memory={}
    _failures={}
    fields=("CL","CD_profile","CD_induced","CM_c4","e","confidence_min","residual_max")

    def __init__(self,direct,options):
        import hashlib
        self.direct=direct
        for name in ("S","b","AR","section"):setattr(self,name,getattr(direct,name))
        self.solve_calls=0;self.table_queries=0;self.build_solves=0
        self.alpha=np.asarray(options['wing_table_alpha_deg'],float)
        self.re=np.asarray(options['wing_table_unit_re_per_m'],float)
        self.mach=np.asarray(options['wing_table_mach'],float)
        for axis in (self.alpha,self.re,self.mach):
            if len(axis)<2 or np.any(np.diff(axis)<=0):raise ValueError("Increasing wing-table axes required.")
        section=direct.section
        digest=hashlib.sha256(Path(__file__).read_bytes())
        digest.update(repr((direct.b,direct.S,direct.taper,direct.n.tolist(),direct.flap_start,
            direct.flap_end,direct.exposed_width,self.alpha.tolist(),self.re.tolist(),self.mach.tolist())).encode())
        if hasattr(section,'tables'):
            for flap,table in sorted(section.tables.items()):
                digest.update(str(flap).encode())
                for axis in table.grid:digest.update(axis.tobytes())
                digest.update(table.values.tobytes())
        elif isinstance(section,DemoSection):digest.update(repr(('demo',section.camber)).encode())
        else:raise ValueError("Wing tables require DemoSection or tabulated real section data.")
        self.key=digest.hexdigest()[:24]
        directory=options.get('wing_table_cache_directory')
        self.directory=Path(directory) if directory else None

    @staticmethod
    def bracket(axis,value):
        if value<axis[0]-1e-9 or value>axis[-1]+1e-9:
            raise ValueError(f"Wing table query {value:g} outside [{axis[0]:g}, {axis[-1]:g}].")
        i=int(np.clip(np.searchsorted(axis,value,side='right')-1,0,len(axis)-2))
        t=float(np.clip((value-axis[i])/(axis[i+1]-axis[i]),0,1))
        return [(j,w) for j,w in ((i,1-t),(i+1,t)) if w>1e-12]

    def slice(self,ir,im,flap):
        key=(self.key,ir,im,float(flap))
        if key in self._memory:return self._memory[key]
        path=None if self.directory is None else self.directory/f'{self.key}_{ir}_{im}_{flap:g}.npz'
        values=None
        if path is not None and path.exists():
            try:
                with np.load(path,allow_pickle=False) as saved:
                    values=saved['values']
                    self._failures[key]=saved['errors'] if 'errors' in saved else np.full(len(self.alpha),'No saved diagnostic.')
                if values.shape!=(len(self.alpha),len(self.fields)):values=None
            except (ValueError,OSError):values=None
        if values is None:
            values=np.full((len(self.alpha),len(self.fields)),np.nan)
            errors=np.full(len(self.alpha),'',dtype='<U1024')
            # Synthetic atmosphere preserves independently specified Re/m and Mach.
            air=dict(rho=self.re[ir],mu=1.,a=1/max(self.mach[im],1e-12))
            for i,alpha in enumerate(self.alpha):
                self.build_solves+=1
                try:
                    result=self.direct.solve(alpha,1.,air,flap)
                    values[i]=[getattr(result,k) for k in self.fields]
                except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:errors[i]=str(exc)
            self._failures[key]=errors
            if path is not None:
                path.parent.mkdir(parents=True,exist_ok=True)
                temporary=path.with_suffix('.tmp.npz')
                np.savez_compressed(temporary,values=values,errors=errors);temporary.replace(path)
        self._memory[key]=values
        return values

    def solve(self,alpha_deg,V_mps,air,flap_deg=0.,initial=None):
        self.table_queries+=1
        brackets=(self.bracket(self.alpha,alpha_deg),
            self.bracket(np.log(self.re),np.log(air['rho']*V_mps/air['mu'])),
            self.bracket(self.mach,V_mps/air['a']))
        value=np.zeros(len(self.fields));confidence=1.;error=0.
        for ir,wr in brackets[1]:
            for im,wm in brackets[2]:
                rows=self.slice(ir,im,float(flap_deg))
                for ia,wa in brackets[0]:
                    row=rows[ia]
                    if not np.all(np.isfinite(row)):
                        errors=self._failures.get((self.key,ir,im,float(flap_deg)))
                        why=str(errors[ia]) if errors is not None and errors[ia] else 'Unresolved LLT node.'
                        raise ValueError(f"Unvalidated wing-table cell near alpha={alpha_deg:.2f} deg, flap={flap_deg:g}. "
                            f"Failed node: alpha={self.alpha[ia]:g}, Re/m={self.re[ir]:g}, Mach={self.mach[im]:g}: {why}")
                    value+=wr*wm*wa*row
                    confidence=min(confidence,row[5]);error=max(error,row[6])
        value[5]=confidence;value[6]=error
        return WingSolution(**dict(zip(self.fields,value)),y_m=np.array([]),chord_m=np.array([]),
            section_cl=np.array([]),alpha_effective_deg=np.array([]),coefficients=np.array([]))


class PreliminaryTail:
    """Attached-flow finite-wing tail: linear lift and moment, quadratic drag.

    Fit section coefficients locally at each Re/Mach. No tail LLT/root solve.
    The 12-degree effective-angle validity limit is checked on accepted trim,
    while algebraic trial values remain smooth for the numerical optimizer.
    """
    def __init__(self,direct,options):
        self.S,self.b,self.AR,self.section=direct.S,direct.b,direct.AR,direct.section
        self.e=options.get('tail_oswald_efficiency',.85)
        self.limit=options.get('tail_effective_alpha_limit_deg',12.)
        self.solve_calls=0;self.table_queries=0

    def solve(self,alpha_deg,V_mps,air,flap_deg=0.,initial=None):
        self.table_queries+=1
        Re=air['rho']*V_mps*(self.S/self.b)/air['mu']
        vals=self.section.evaluate(np.array([-4.,0.,4.]),Re,V_mps/air['a'],0.)
        cl=np.asarray(vals['cl']);cd=np.asarray(vals['cd']);cm=np.asarray(vals['cm'])
        slope=(cl[2]-cl[0])/8
        factor=180/np.pi/(np.pi*self.e*self.AR)
        CL=(cl[1]+slope*alpha_deg)/(1+slope*factor)
        effective=alpha_deg-factor*CL
        profile=float(cd[1]+(cd[2]-cd[0])/8*effective+(cd[2]+cd[0]-2*cd[1])/32*effective**2)
        CM=float(cm[1]+(cm[2]-cm[0])/8*effective)
        confidence=0.
        if abs(effective)<=self.limit:
            local=self.section.evaluate(effective,Re,V_mps/air['a'],0.)
            confidence=min(float(np.min(vals['confidence'])),float(local['confidence']))
        return WingSolution(float(CL),max(0.,profile),float(CL**2/(np.pi*self.e*self.AR)),CM,self.e,
            np.array([]),np.array([]),np.array([CL]),np.array([effective]),
            confidence,0.,np.array([]))


class PistonPropulsion:
    """Normally aspirated piston + generic CONSTANT-SPEED propeller.

    L12+13 slides 9-10,29,33-36. P_available=P_SL*rho/rho_SL (assumption).
    ADT: T=2*rho*A*vi*(V+vi), eta_loss*Pshaft=T*(V+vi).
    Finite static thrust; no T=P/V singularity, no constant thrust vs speed.
    eta_loss accounts for blade/profile/swirl losses; it is NOT total propulsive
    efficiency. A fixed-pitch prop needs measured CT/CP(J) or a BEM replacement.
    """
    def __init__(self,diameter_m,cfg):
        self.diameter=diameter_m;self.cfg=cfg["propulsion"]
        if diameter_m<=0 or not 0<self.cfg["disk_power_efficiency"]<=1:
            raise ValueError("Positive prop diameter and 0<disk efficiency<=1 required.")
        self.area=np.pi*diameter_m**2/4

    def evaluate(self,V_mps,altitude_m,throttle=1.0,engine_on=True):
        if V_mps<0 or not 0<=throttle<=1:raise ValueError("V>=0 and 0<=throttle<=1 required.")
        a=atmosphere(altitude_m)
        sigma=a["rho"]/atmosphere(0)["rho"]
        available=self.cfg["rated_power_hp"]*HP*sigma
        shaft=throttle*available if engine_on else 0.0
        useful_disk_power=self.cfg["disk_power_efficiency"]*shaft
        if useful_disk_power>0:
            upper=(useful_disk_power/(2*a["rho"]*self.area))**(1/3)
            vi=brentq(lambda v:2*a["rho"]*self.area*v*(V_mps+v)**2-useful_disk_power,
                      0.,max(upper*1.001,1e-6),xtol=1e-10)
            T=2*a["rho"]*self.area*vi*(V_mps+vi)
        else:vi,T=0.,0.
        fraction=shaft/(self.cfg["rated_power_hp"]*HP)
        bsfc=float(np.interp(fraction,self.cfg["bsfc_power_fractions"],self.cfg["bsfc_lb_per_hp_hr"]))
        fuel=bsfc*(shaft/HP)*LBM/3600
        if engine_on:fuel=max(fuel,self.cfg["idle_fuel_lb_hr"]*LBM/3600)
        else:fuel=0.
        rpm=self.cfg["governed_rpm"] if engine_on else 0.
        tip_speed=np.hypot(np.pi*self.diameter*rpm/60,V_mps+vi)
        return {"thrust_N":float(T),"shaft_power_W":float(shaft),
                "available_shaft_power_W":float(available),"fuel_flow_kg_s":float(fuel),
                "bsfc_lb_hp_hr":bsfc,"induced_velocity_mps":float(vi),
                "propulsive_efficiency":float(T*V_mps/shaft) if shaft else 0.,
                "tip_mach":float(tip_speed/a["a"]),"power_fraction_SL":float(fraction)}


class AircraftAerodynamics:
    """Wing + horizontal-tail nonlinear LLT, component profile drag, trim.
    Section moments use quarter-chord convention (positive nose up).
    Wing/tail load reference points are quarter-MAC approximations, not solved
    aerodynamic centers. Tail sees estimated uniform wing downwash; mutual
    tail->wing influence, propwash and fuselage pitching derivatives omitted.
    """
    def __init__(self,p,g,cfg,wing_section,tail_section,mission_model=False):
        self.p,self.g,self.cfg=p,g,cfg
        a=cfg["aero"]
        self.S=g["wing_area_m2"];self.mac=g["wing_MAC_m"]
        self.wing=NonlinearLiftingLine(g["wing_span_m"],self.S,p["wing_taper"],wing_section,
            terms=a["fourier_terms"],flap_start_fraction=a["flap_start_semispan"],
            flap_end_fraction=a["flap_end_semispan"],exposed_center_width_m=p["cabin_width"]*FT)
        self.tail=NonlinearLiftingLine(p["tail_span"]*FT,g["htail_area_ft2"]*FT**2,1.,tail_section,
            terms=a["fourier_terms"],exposed_center_width_m=a["htail_buried_width_ft"]*FT)
        self.tail_section=tail_section
        self.direct_wing=self.wing
        if mission_model and a.get('use_wing_tables',False):self.wing=FiniteWingTable(self.wing,a)
        if mission_model and a.get('use_preliminary_tail',False):self.tail=PreliminaryTail(self.tail,a)

    def evaluate(self,alpha_body_deg,V_mps,altitude_m,cg_cad_ft,flap_deg=0.,stabilator_deg=0.,thrust_N=0.):
        air=atmosphere(altitude_m)
        q=.5*air["rho"]*V_mps**2
        if V_mps<=0 or V_mps/air["a"]>.35:raise ValueError("Aero model supports 0<Mach<=0.35.")
        if not np.all(np.isfinite(cg_cad_ft)):raise ValueError("Finite CG required.")
        p,g,cfg=self.p,self.g,self.cfg
        a=cfg["aero"]
        try:
            wing=self.wing.solve(alpha_body_deg+p["wing_incidence"],V_mps,air,flap_deg)
        except ValueError as exc:
            raise ValueError(f"Main wing: {exc}") from exc
        # Far-wake-like preliminary estimate, applied at tail as a uniform angle.
        epsilon=math.degrees(math.atan2(2*wing.CL,np.pi*max(.1,wing.e)*g["wing_AR"]))
        tail_V=V_mps*math.sqrt(a["tail_q_ratio"])
        try:
            tail=self.tail.solve(alpha_body_deg+p["tail_incidence"]+stabilator_deg-epsilon,tail_V,air)
        except ValueError as exc:
            raise ValueError(f"Horizontal tail: {exc}") from exc
        qh=q*a["tail_q_ratio"]
        Lw=q*self.S*wing.CL
        Lh=qh*self.tail.S*tail.CL
        Dwi=q*self.S*wing.CD_induced
        Dhi=qh*self.tail.S*tail.CD_induced
        Dwp=q*self.S*wing.CD_profile*a["wing_interference_factor"]
        Dhp=qh*self.tail.S*tail.CD_profile*a["tail_interference_factor"]
        # Fin: beta=0, no lift-induced drag in symmetric longitudinal flight.
        cfin=(p["fin_root_chord"]+p["fin_tip_chord"])*.5*FT
        fin=self.tail_section.evaluate(0.,air["rho"]*V_mps*cfin/air["mu"],V_mps/air["a"],0.)
        Dvp=q*g["vtail_area_ft2"]*FT**2*float(fin["cd"])*a["tail_interference_factor"]
        # L06 Eq 15-16: equivalent cf includes a factor 1.5 for pressure drag.
        Re_f=air["rho"]*V_mps*p["fuse_length"]*FT/air["mu"]
        cfe=1.5*.42/np.log(.056*Re_f)**2
        Df=q*g["fuselage_wetted_area_ft2"]*FT**2*cfe*a["fuselage_interference_factor"]
        # Gear/misc are explicit equivalent flat-plate areas, not wetted areas.
        Dg=q*a["gear_flat_plate_area_ft2"]*FT**2
        Dm=q*a["cooling_excrescence_flat_plate_area_ft2"]*FT**2
        profile=Dwp+Dhp+Dvp+Df+Dg+Dm
        induced=Dwi+Dhi
        lift=Lw+Lh;drag=profile+induced
        alpha=math.radians(alpha_body_deg)
        # Wind-axis lift/drag -> body Fx,Fz, x forward and z down.
        def force(L,D):return np.array([L*math.sin(alpha)-D*math.cos(alpha),0.,-L*math.cos(alpha)-D*math.sin(alpha)])
        def moment(position,F):
            r=(np.asarray(position)-np.asarray(cg_cad_ft))*np.array([-1,1,-1])*FT
            return float(np.cross(r,F)[1])
        Mw_sec=q*self.S*self.mac*wing.CM_c4
        Mh_sec=qh*self.tail.S*p["tail_chord"]*FT*tail.CM_c4
        wing_moment=moment(g["wing_quarter_MAC_cad_ft"],force(Lw,Dwp+Dwi))+Mw_sec
        tail_moment=moment(g["htail_quarter_MAC_cad_ft"],force(Lh,Dhp+Dhi))+Mh_sec
        thrust_moment=moment([0.,0.,p["prop_z"]],np.array([thrust_N,0,0]))
        # Drag of symmetric fin/fuselage/gear/misc approximated at CG: no moment.
        fuselage_moment=q*self.S*self.mac*a["fuselage_CM0"]
        My=wing_moment+tail_moment+thrust_moment+fuselage_moment
        # Downwash rotates tail lift aft relative to freestream: interaction drag.
        # Independent tail LLT already computes its self-induced drag; add the
        # leading-order wing-wake term Lh*sin(epsilon) (can be negative downforce).
        # Apply consistently to both total drag and tail force/moment.
        D_interaction=Lh*math.sin(math.radians(epsilon))
        My+=moment(g["htail_quarter_MAC_cad_ft"],force(0,D_interaction))
        drag+=D_interaction
        induced+=D_interaction
        return {"alpha_body_deg":float(alpha_body_deg),"stabilator_deg":float(stabilator_deg),
                "flap_deg":float(flap_deg),"CL":float(lift/(q*self.S)),
                "CD":float(drag/(q*self.S)),"CD_profile":float(profile/(q*self.S)),
                "CD_induced":float(induced/(q*self.S)),"CM":float(My/(q*self.S*self.mac)),
                "lift_N":float(lift),"drag_N":float(drag),"moment_Nm":float(My),
                "wing_lift_N":float(Lw),"tail_lift_N":float(Lh),
                "wing_moment_without_tail_Nm":float(wing_moment+thrust_moment+fuselage_moment),
                "downwash_deg":float(epsilon),"wing_e":wing.e,
                "drag_wing_profile_N":float(Dwp),"drag_wing_induced_N":float(Dwi),
                "drag_tail_profile_N":float(Dhp),"drag_tail_self_induced_N":float(Dhi),
                "drag_wake_interaction_N":float(D_interaction),
                "drag_fin_profile_N":float(Dvp),"drag_fuselage_N":float(Df),
                "drag_gear_N":float(Dg),"drag_misc_N":float(Dm),
                "section_confidence_min":min(wing.confidence_min,tail.confidence_min,float(fin["confidence"])),
                "tail_model_valid":bool(not isinstance(self.tail,PreliminaryTail) or
                    np.max(np.abs(tail.alpha_effective_deg))<=self.tail.limit),
                "LLT_residual_max":max(wing.residual_max,tail.residual_max)}

    def trim(self,V_mps,altitude_m,weight_N,cg_cad_ft,flap_deg=0.,thrust_N=0.,gamma_deg=0.,initial=(2.,-2.), gamma_rate_rad_s=0., compute_trim_drag=True):
        """Solve normal force and pitching moment at prescribed V,gamma,T.
        Positive stabilator angle increases tail incidence. Not yet longitudinal
        force equilibrium; mission EOM will determine acceleration from T-D.
        """
        if weight_N<=0:raise ValueError("Positive loaded weight required.")
        a=self.cfg["aero"]
        def residual(x):
            r=self.evaluate(x[0],V_mps,altitude_m,cg_cad_ft,flap_deg,x[1],thrust_N)
            normal=r["lift_N"]+thrust_N*math.sin(math.radians(x[0]))-weight_N*math.cos(math.radians(gamma_deg))-(weight_N/G0)*V_mps*gamma_rate_rad_s
            return np.array([normal/weight_N,r["moment_Nm"]/(weight_N*self.mac)])
        solution=least_squares(residual,np.asarray(initial,dtype=float),
            bounds=([a["trim_alpha_min_deg"],a["stabilator_min_deg"]],
                    [a["trim_alpha_max_deg"],a["stabilator_max_deg"]]),
            xtol=1e-8,ftol=1e-8,gtol=1e-8,max_nfev=100)
        if np.max(np.abs(residual(solution.x)))>2e-5:
            raise RuntimeError("No trim within alpha/stabilator limits; stall/control authority or model domain.")
        r=self.evaluate(solution.x[0],V_mps,altitude_m,cg_cad_ft,flap_deg,solution.x[1],thrust_N)
        if not r['tail_model_valid']:raise RuntimeError("Trim exceeds preliminary tail attached-flow limit.")
        r["normal_force_residual_N"]=float(residual(solution.x)[0]*weight_N)
        if not compute_trim_drag:
            return r
        # Trim drag needs a reference. Define same-speed/same-normal-force case
        # with zero tail lift; keep its zero-lift profile drag and all other drag.
        # Difference includes wing reloading, tail induced/wake drag and section
        # profile changes. It can be signed; do not clamp it to zero.
        def force_residual(alpha):
            air=atmosphere(altitude_m);q=.5*air["rho"]*V_mps**2
            w=self.wing.solve(alpha+self.p["wing_incidence"],V_mps,air,flap_deg)
            return q*self.S*w.CL+thrust_N*math.sin(math.radians(alpha))-weight_N*math.cos(math.radians(gamma_deg))-(weight_N/G0)*V_mps*gamma_rate_rad_s
        reference_solution=least_squares(
            lambda x: [force_residual(float(x[0]))/weight_N], [solution.x[0]],
            bounds=([a["trim_alpha_min_deg"]],[a["trim_alpha_max_deg"]]),
            xtol=1e-9,ftol=1e-9,gtol=1e-9)
        alpha0=float(reference_solution.x[0])
        if abs(force_residual(alpha0))/weight_N>2e-5:
            raise RuntimeError("Could not establish the defined zero-tail-lift trim-drag reference.")
        wing0=self.wing.solve(alpha0+self.p["wing_incidence"],V_mps,atmosphere(altitude_m),flap_deg)
        epsilon0=math.degrees(math.atan2(2*wing0.CL,np.pi*max(.1,wing0.e)*self.g["wing_AR"]))
        # Symmetric NACA0010 tail zero lift at local alpha=0; this reference need
        # not satisfy stabilator travel limits because it is a bookkeeping datum.
        stab0=epsilon0-alpha0-self.p["tail_incidence"]
        reference=self.evaluate(alpha0,V_mps,altitude_m,cg_cad_ft,flap_deg,stab0,thrust_N)
        r["trim_drag_increment_N"]=r["drag_N"]-reference["drag_N"]
        r["trim_drag_reference"]="same V/normal force, symmetric tail at zero lift"
        r["untrimmed_moment_at_reference_Nm"]=reference["moment_Nm"]
        return r
