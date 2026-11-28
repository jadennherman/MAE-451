"""MAE 451: planar mission integration, fuel/weight closure and constraint sizing.
Sources: L04 slides 8,66,68,75; L14-15 slides 24-27,34-36; Project 2 p.3.
Edit mission/closure/sizing assumptions in Project2.py. SI internally.
"""
from copy import deepcopy
from dataclasses import dataclass, field
import math
from time import perf_counter
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, brentq
from project2_models import (FT,LBF,LBM,HP,G0,KNOT,USGAL,atmosphere,fuel_cg,
    raymer_weights,AircraftAerodynamics,PistonPropulsion)
NM=1852.0


class MissionFailure(RuntimeError):
    def __init__(self,reason,message):
        super().__init__(message);self.reason=reason


def point_mass_rhs(state,mass_kg,lift_N,drag_N,thrust_N,alpha_rad,fuel_flow_kg_s):
    """State [x m, h m, V m/s, gamma rad, usable fuel kg]; h positive up.
    Algebraically equivalent to L04 slide 8's inertial x/z force equations.
    Pitch is trimmed algebraically; no pitch/roll/yaw rotational DOFs.
    """
    x,h,V,gamma,fuel=state
    if mass_kg<=0 or V<=0:raise ValueError("Positive mass and airborne airspeed required.")
    return np.array([V*math.cos(gamma),V*math.sin(gamma),
        (thrust_N*math.cos(alpha_rad)-drag_N)/mass_kg-G0*math.sin(gamma),
        (lift_N+thrust_N*math.sin(alpha_rad))/(mass_kg*V)-G0*math.cos(gamma)/V,
        -fuel_flow_kg_s])


def fuel_kg_per_gal(cfg):return cfg['weights']['fuel_density_lbf_per_gal']*LBF/G0


@dataclass
class MissionResult:
    success: bool
    reason: str
    message: str
    rows: list = field(default_factory=list)
    fuel_burn_kg: float = 0.
    reserve_required_kg: float = 0.
    fuel_remaining_kg: float = 0.
    range_m: float = 0.
    time_s: float = 0.
    takeoff_ground_roll_m: float = math.nan
    landing_ground_roll_m: float = math.nan
    end_mass_kg: float = math.nan
    confidence_min: float = 1.
    max_trim_residual: float = 0.
    stall_estimates: dict = field(default_factory=dict)
    wall_time_s: float = 0.
    phase_timings: list = field(default_factory=list)
    control_calls: int = 0
    wing_solve_calls: int = 0
    tail_solve_calls: int = 0
    wing_table_queries: int = 0
    wing_table_build_solves: int = 0
    aero_model: str = ''
    confidence_audit: dict = field(default_factory=dict)


class MissionSimulator:
    def __init__(self,p,g,cfg,weights,wing_section,tail_section):
        self.p,self.g,self.cfg,self.weights=p,g,cfg,weights
        self.aero=AircraftAerodynamics(p,g,cfg,wing_section,tail_section,mission_model=True)
        self.prop=PistonPropulsion(p['prop_diameter']*FT,cfg)
        self.mi=cfg['mission']
        if not (0 < self.mi['approach_altitude_ft'] < cfg['design']['cruise_altitude_ft']):
            raise ValueError('Cruise altitude must exceed positive approach altitude.')
        if not (0 < self.mi['flap_retraction_altitude_ft'] < cfg['design']['cruise_altitude_ft']):
            raise ValueError('Flap-retraction altitude must be between runway and cruise altitude.')
        if self.mi['descent_gamma_deg'] >= 0 or self.mi['climb_gamma_deg'] <= 0:
            raise ValueError('Climb gamma must be positive and descent gamma negative.')
        dry=weights.loading(cfg['design']['occupant_weights_lbf'],0.,p,g,cfg)
        self.dry_mass=dry['mass_kg'];self.dry_cg=np.asarray(dry['cg_cad_ft'])
        self.fuel_cg=fuel_cg(p,g,cfg)
        self.last=np.array([2.,-2.,.07])
        self.rows=[];self.confidence_min=1.;self.max_residual=0.
        self.phase_timings=[];self.control_calls=0
        self.confidence_audit={};self.current_phase="preflight"

    def note_confidence(self,category,value,state=None,**details):
        """Keep raw screening conservative, but identify its physical context.

        Includes converged force evaluations at RK trial stages and recorder
        samples. This is model support, not an error probability.
        """
        value=float(value);self.confidence_min=min(self.confidence_min,value)
        previous=self.confidence_audit.get(category)
        count=1 if previous is None else previous['evaluations']+1
        if previous is None or value<previous['minimum']:
            entry=dict(minimum=value,evaluations=count,phase=self.current_phase,**details)
            if state is not None:
                entry.update(speed_kt=float(max(0.,state[2])/KNOT),
                    altitude_ft=float(state[1]/FT),range_nmi=float(state[0]/NM))
            self.confidence_audit[category]=entry
        else:previous['evaluations']=count

    def mass_cg(self,fuel_kg):
        # Trial integrations stop on fuel exhaustion; stage extrapolation by the
        # event solver can briefly sample below zero. Never use negative fuel mass.
        fuel=max(0.,float(fuel_kg));mass=self.dry_mass+fuel
        cg=(self.dry_mass*self.dry_cg+fuel*self.fuel_cg)/mass
        return mass,cg

    def throttle_for_thrust(self,T,V,h):
        """Invert this package's actuator-disk model; bound actual shaft power."""
        air=atmosphere(max(0.,h));T=max(0.,float(T))
        vi=.5*(math.sqrt(V*V+2*T/(air['rho']*self.prop.area))-V)
        P=T*(V+vi)/self.cfg['propulsion']['disk_power_efficiency']
        available=self.prop.evaluate(V,max(0.,h),1.)['available_shaft_power_W']
        return float(np.clip(P/available,0.,1.))

    def control(self,state,V_target,gamma_target,flap):
        """Dynamic inversion of normal/axial force + zero pitch moment.
        Saturated throttle preserves normal/pitch trim; airspeed then evolves
        from available force rather than a fictitious unbounded engine.
        """
        self.control_calls+=1
        x,h,V,gamma,fuel=state
        if V<self.mi['minimum_airborne_speed_mps']:
            raise MissionFailure('airspeed','Airspeed fell below the numerical/flight-domain floor.')
        mass,cg=self.mass_cg(fuel);W=mass*G0
        acceleration=np.clip((V_target-V)/self.mi['speed_time_constant_s'],
                             -self.mi['max_deceleration_mps2'],self.mi['max_acceleration_mps2'])
        gamma_rate=np.clip((gamma_target-gamma)/self.mi['gamma_time_constant_s'],
                           -math.radians(self.mi['max_gamma_rate_deg_s']),math.radians(self.mi['max_gamma_rate_deg_s']))
        a=self.cfg['aero'];h=max(0.,h)
        def residual(z):
            alpha,stab,tw=z;T=tw*W
            r=self.aero.evaluate(alpha,V,h,cg,flap,stab,T)
            ar=math.radians(alpha)
            return [(T*math.cos(ar)-r['drag_N'])/W-math.sin(gamma)-acceleration/G0,
                    (r['lift_N']+T*math.sin(ar))/W-math.cos(gamma)-V*gamma_rate/G0,
                    r['moment_Nm']/(W*self.aero.mac)]
        seed=np.clip(self.last,[a['trim_alpha_min_deg']+.01,a['stabilator_min_deg']+.01,-1.],
                               [a['trim_alpha_max_deg']-.01,a['stabilator_max_deg']-.01,2.])
        sol=least_squares(residual,seed,
              bounds=([a['trim_alpha_min_deg'],a['stabilator_min_deg'],-2.],
                      [a['trim_alpha_max_deg'],a['stabilator_max_deg'],3.]),
              xtol=2e-7,ftol=2e-7,gtol=2e-7,max_nfev=35)
        err=float(np.max(np.abs(residual(sol.x))))
        if err>self.mi['trim_residual_tolerance']:
            raise MissionFailure('trim','Flight-path/speed request cannot be trimmed within alpha/stabilator limits.')
        alpha,stab,tw=sol.x
        throttle=self.throttle_for_thrust(tw*W,V,h)
        pr=self.prop.evaluate(V,h,throttle)
        saturated=tw*W<0 or abs(pr['thrust_N']-tw*W)>1.
        if saturated:
            r=self.aero.trim(V,h,W,cg,flap_deg=flap,thrust_N=pr['thrust_N'],
                gamma_deg=math.degrees(gamma),initial=(alpha,stab),
                gamma_rate_rad_s=gamma_rate,compute_trim_drag=False)
            alpha,stab=r['alpha_body_deg'],r['stabilator_deg']
        else:r=self.aero.evaluate(alpha,V,h,cg,flap,stab,pr['thrust_N'])
        self.last=np.array([alpha,stab,pr['thrust_N']/W])
        if not r['tail_model_valid']:
            raise MissionFailure('tail_domain','Accepted trim exceeds preliminary tail attached-flow limit.')
        self.note_confidence('reserve' if self.current_phase=='reserve' else 'airborne',
            r['section_confidence_min'],state,alpha_body_deg=float(alpha),flap_deg=float(flap))
        self.max_residual=max(self.max_residual,err)
        r.update(pr);r.update(throttle=throttle,throttle_saturated=bool(saturated),
                               mass_kg=mass,cg_station_ft=cg[0])
        return r

    def _record(self,t,state,phase,controls=None):
        x,h,V,gamma,fuel=state;mass,cg=self.mass_cg(fuel)
        row=dict(phase=phase,time_s=float(t),range_nmi=float(x/NM),altitude_ft=float(h/FT),
            speed_kt=float(V/KNOT),gamma_deg=float(math.degrees(gamma)),
            mass_kg=mass,usable_fuel_kg=float(fuel),cg_station_ft=float(cg[0]))
        if controls:
            for key in ['alpha_body_deg','stabilator_deg','flap_deg','CL','CD','CD_profile','CD_induced',
                        'throttle','throttle_saturated','thrust_N','drag_N','lift_N','moment_Nm',
                        'fuel_flow_kg_s','section_confidence_min','propulsive_efficiency','tip_mach',
                        'shaft_power_W','available_shaft_power_W','normal_reaction_N',
                        'wing_moment_without_tail_Nm','tail_lift_N',
                        'ground_acceleration_mps2','braking','friction_coefficient','braking_force_N','ground_friction_force_N',
                        'coefficient_evaluation_speed_mps','coefficient_reference_active',
                        'aerodynamic_force_fraction_of_weight']:
                if key in controls:row[key]=controls[key]
        self.rows.append(row)

    def integrate(self,state,t0,phase,rhs,finish,direction=1,max_time_s=None,recorder=None,max_step=None):
        """Event-driven adaptive integration, including fuel exhaustion."""
        def target(t,y):return finish(t,y)
        target.terminal=True;target.direction=direction
        def fuel_empty(t,y):return y[4]
        fuel_empty.terminal=True;fuel_empty.direction=-1
        duration=max_time_s or self.mi['phase_time_limit_s']
        if self.mi.get('print_phase_progress',False):
            print(f"    {phase}: sim t={t0/60:.1f} min, x={state[0]/NM:.1f} nmi",flush=True)
        self.current_phase=phase
        phase_started=perf_counter()
        rhs_calls=0
        sol=None
        def counted_rhs(t,y):
            nonlocal rhs_calls
            rhs_calls+=1
            return rhs(t,y)
        try:
            sol=solve_ivp(counted_rhs,(t0,t0+duration),state,rtol=self.mi['rtol'],
                atol=[.05,.03,.003,1e-5,1e-5],events=[target,fuel_empty],
                max_step=max_step or self.mi['max_step_s'],dense_output=True)
            record_step=(self.mi.get('ground_record_step_s',1.)
                if phase in ('takeoff_roll','rotation','landing_roll') else self.mi['record_step_s'])
            ts=np.unique(np.append(np.arange(t0,sol.t[-1],record_step),sol.t[-1]))
            for t in ts:
                y=sol.sol(t)
                self._record(t,y,phase,recorder(t,y) if recorder else None)
            if not sol.success:raise MissionFailure('integration',sol.message)
            if len(sol.t_events[1]):raise MissionFailure('fuel_exhausted',f'Fuel exhausted in {phase}.')
            if not len(sol.t_events[0]):raise MissionFailure('phase_timeout',f'{phase} did not reach its endpoint.')
            return sol.y[:,-1],float(sol.t[-1])
        finally:
            elapsed=perf_counter()-phase_started
            self.phase_timings.append(dict(phase=phase,wall_time_s=elapsed,
                rhs_evaluations=rhs_calls,accepted_steps=(len(sol.t)-1 if sol is not None else None),
                simulated_duration_s=(float(sol.t[-1]-t0) if sol is not None else None)))
            if self.mi.get('print_phase_progress',False):
                print(f"      computer time: {elapsed:.2f} s; ODE force evaluations: {rhs_calls}",flush=True)

    def usable_clmax(self,weight_N,cg,flap,V_ref=30.):
        """Maximum CONVERGED pitch-trimmed lift across sampled body alpha.
        A configurable margin is applied. If a peak is not bracketed, label the
        result a sampled limit, never claim the true stall peak was established.
        """
        samples=[];stab=0.
        for alpha in np.arange(self.mi['stall_alpha_min_deg'],self.cfg['aero']['trim_alpha_max_deg']+.001,
                               self.mi['stall_alpha_step_deg']):
            try:
                air=atmosphere(0.)
                def moment(z):return [self.aero.evaluate(alpha,V_ref,0.,cg,flap,float(z[0]),0.)['CM']]
                sol=least_squares(moment,[stab],bounds=([self.cfg['aero']['stabilator_min_deg']],
                    [self.cfg['aero']['stabilator_max_deg']]),max_nfev=25)
                if abs(moment(sol.x)[0])>1e-4:continue
                stab=float(sol.x[0]);r=self.aero.evaluate(alpha,V_ref,0.,cg,flap,stab,0.)
                if not r['tail_model_valid']:continue
                samples.append((float(alpha),r['CL'],r['section_confidence_min']))
            except (ValueError,RuntimeError):continue
        if len(samples)<4:raise MissionFailure('stall_data','Insufficient converged trimmed lift samples.')
        i=int(np.argmax([v[1] for v in samples]));maximum=samples[i][1]
        self.note_confidence(f'stall_limit_flap_{flap:g}',samples[i][2],
            alpha_body_deg=samples[i][0],reference_speed_kt=float(V_ref/KNOT),flap_deg=float(flap))
        if maximum<=0:raise MissionFailure('stall_data','No positive trimmed lift limit.')
        cl=self.mi['usable_clmax_fraction']*maximum
        vs=math.sqrt(2*weight_N/(atmosphere(0.)['rho']*self.aero.S*cl))
        return dict(CL_sampled_max=maximum,CL_usable=cl,Vs_mps=vs,
            alpha_at_max_deg=samples[i][0],peak_bracketed=bool(0<i<len(samples)-1),
            reference_speed_mps=V_ref,flap_deg=flap,confidence=samples[i][2],
            sampled_points=[dict(alpha_body_deg=v[0],CL=v[1],confidence=v[2]) for v in samples],
            note='Sampled nonlinear pitch-trimmed lift limit; validate stall/flap data before final sizing')

    def ground_forces(self,state,alpha,stab,flap,throttle,braking=False):
        x,h,V,gamma,fuel=state;mass,cg=self.mass_cg(fuel);W=mass*G0
        # At very low speed, hold section coefficients at a reference Re while
        # scaling dimensional lift/drag with actual V^2. No singular Re=0 query.
        v_eval=max(V,self.mi['ground_coefficient_reference_speed_mps'])
        r=self.aero.evaluate(alpha,v_eval,0.,cg,flap,stab,0.)
        factor=(max(V,0.)/v_eval)**2
        L=r['lift_N']*factor;D=r['drag_N']*factor
        pr=self.prop.evaluate(max(0.,V),0.,throttle)
        ar=math.radians(alpha);N=max(0.,W-L-pr['thrust_N']*math.sin(ar))
        mu=self.mi['braking_friction'] if braking else self.mi['rolling_friction']
        force=pr['thrust_N']*math.cos(ar)-D-mu*N
        reference_active=V<self.mi['ground_coefficient_reference_speed_mps']
        force_fraction=max(abs(L),abs(D))/W
        self.note_confidence('ground_reference' if reference_active else 'ground_actual',
            r['section_confidence_min'],state,flap_deg=float(flap),
            coefficient_evaluation_speed_mps=float(v_eval),
            aerodynamic_force_fraction_of_weight=float(force_fraction),braking=bool(braking))
        r.update(pr);r.update(lift_N=L,drag_N=D,throttle=throttle,
            normal_reaction_N=N,ground_acceleration_mps2=force/mass,
            braking=bool(braking),friction_coefficient=mu,braking_force_N=mu*N if braking else 0.,ground_friction_force_N=mu*N,
            coefficient_evaluation_speed_mps=v_eval,coefficient_reference_active=bool(reference_active),
            aerodynamic_force_fraction_of_weight=force_fraction)
        return r

    def takeoff(self,state,t):
        mass,cg=self.mass_cg(state[4]);flap=self.mi['takeoff_flap_deg']
        stall=self.usable_clmax(mass*G0,cg,flap)
        Vrot=self.mi['takeoff_speed_factor']*stall['Vs_mps']
        T=self.prop.evaluate(Vrot,0.,1.)['thrust_N']
        trim=self.aero.trim(Vrot,0.,mass*G0,cg,flap_deg=flap,thrust_N=T,compute_trim_drag=False)
        a0=self.mi['ground_alpha_deg'];d0=0.
        def forces(t,y):return self.ground_forces(y,a0,d0,flap,1.)
        def rhs(t,y):
            r=forces(t,y)
            return [y[2],0.,r['ground_acceleration_mps2'],0.,-r['fuel_flow_kg_s']]
        state,t=self.integrate(state,t,'takeoff_roll',rhs,lambda t,y:y[2]-Vrot,
            max_time_s=180.,max_step=.5,recorder=forces)
        rotate_start=t
        def rotated(t,y):
            f=np.clip((t-rotate_start)/self.mi['rotation_time_s'],0.,1.)
            return self.ground_forces(y,a0+f*(trim['alpha_body_deg']-a0),
                f*trim['stabilator_deg'],flap,1.)
        def rhs_rotation(t,y):
            r=rotated(t,y)
            return [y[2],0.,r['ground_acceleration_mps2'],0.,-r['fuel_flow_kg_s']]
        def liftoff(t,y):
            mass,_=self.mass_cg(y[4]);r=rotated(t,y)
            f=np.clip((t-rotate_start)/self.mi['rotation_time_s'],0.,1.)
            ar=math.radians(a0+f*(trim['alpha_body_deg']-a0))
            return r['lift_N']+r['thrust_N']*math.sin(ar)-mass*G0
        state,t=self.integrate(state,t,'rotation',rhs_rotation,liftoff,max_time_s=15.,
                                max_step=.1,recorder=rotated)
        return state,t,stall

    def flight_phase(self,state,t,name,V_target,gamma_command,flap,finish,direction=1):
        def controls(t,y):return self.control(y,V_target,gamma_command(t,y),flap)
        def rhs(t,y):
            r=controls(t,y)
            return point_mass_rhs(y,r['mass_kg'],r['lift_N'],r['drag_N'],r['thrust_N'],
                                  math.radians(r['alpha_body_deg']),r['fuel_flow_kg_s'])
        return self.integrate(state,t,name,rhs,finish,direction=direction,recorder=controls)

    def landing(self,state,t):
        start_x=state[0];start_t=t;flap=self.mi['landing_flap_deg']
        def forces(t,y):return self.ground_forces(y,self.mi['ground_alpha_deg'],0.,flap,0.,
                                                braking=t-start_t>=self.mi['brake_delay_s'])
        def rhs(t,y):
            r=forces(t,y)
            return [max(0.,y[2]),0.,r['ground_acceleration_mps2'],0.,-r['fuel_flow_kg_s']]
        state,t=self.integrate(state,t,'landing_roll',rhs,lambda t,y:y[2],direction=-1,
                               max_time_s=180.,max_step=.25,recorder=forces)
        state[2]=0.;state[1]=0.;state[3]=0.
        return state,t,float(state[0]-start_x)

    def simulate(self,initial_fuel_kg):
        mission_started=perf_counter()
        self.rows=[];self.confidence_min=1.;self.max_residual=0.
        self.phase_timings=[];self.control_calls=0
        self.confidence_audit={};self.current_phase="preflight"
        self.aero.wing.solve_calls=0;self.aero.tail.solve_calls=0
        result=MissionResult(False,'not_started','')
        state=np.array([0.,0.,0.,0.,initial_fuel_kg],dtype=float);t=0.
        try:
            if not 0 < initial_fuel_kg <= self.cfg['weights']['usable_fuel_gal']*fuel_kg_per_gal(self.cfg)+1e-8:
                raise MissionFailure('fuel_capacity','Dispatch fuel is outside installed usable tank capacity.')
            taxi_burn=self.cfg['propulsion']['idle_fuel_lb_hr']*LBM/3600*self.mi['taxi_time_s']
            if taxi_burn>=state[4]:raise MissionFailure('fuel_exhausted','Insufficient fuel for taxi.')
            self._record(0.,state,'taxi');state[4]-=taxi_burn;t=self.mi['taxi_time_s']
            state,t,to_stall=self.takeoff(state,t)
            result.takeoff_ground_roll_m=float(state[0])
            # The route begins at runway start; taxi distance is not credited.
            gamma_climb=math.radians(self.mi['climb_gamma_deg'])
            retract_h=self.mi['flap_retraction_altitude_ft']*FT
            state,t=self.flight_phase(state,t,'initial_climb',self.mi['initial_climb_speed_kt']*KNOT,
                lambda t,y:gamma_climb,self.mi['takeoff_flap_deg'],lambda t,y:y[1]-retract_h)
            cruise_h=self.cfg['design']['cruise_altitude_ft']*FT
            state,t=self.flight_phase(state,t,'climb',self.mi['climb_speed_kt']*KNOT,
                lambda t,y:gamma_climb,0.,lambda t,y:y[1]-cruise_h)
            descent_angle=math.radians(self.mi['descent_gamma_deg'])
            route_target=self.mi['range_nmi']*NM
            descent_distance=(cruise_h-self.mi['flare_altitude_ft']*FT)/math.tan(abs(descent_angle))
            cruise_end=route_target-descent_distance
            if cruise_end<=state[0]:raise MissionFailure('route','Range is too short for the selected climb/descent profile.')
            def altitude_hold(t,y):
                return float(np.clip((cruise_h-y[1])/(max(1.,y[2])*self.mi['altitude_time_constant_s']),
                    -math.radians(3.),math.radians(3.)))
            state,t=self.flight_phase(state,t,'cruise',self.cfg['design']['cruise_speed_kt']*KNOT,
                altitude_hold,0.,lambda t,y:y[0]-cruise_end)
            approach_h=self.mi['approach_altitude_ft']*FT
            state,t=self.flight_phase(state,t,'descent',self.mi['descent_speed_kt']*KNOT,
                lambda t,y:descent_angle,0.,lambda t,y:y[1]-approach_h,direction=-1)
            mass,cg=self.mass_cg(state[4]);ld_stall=self.usable_clmax(mass*G0,cg,self.mi['landing_flap_deg'])
            approach_V=self.mi['approach_speed_factor']*ld_stall['Vs_mps']
            state,t=self.flight_phase(state,t,'approach',approach_V,lambda t,y:descent_angle,
                self.mi['landing_flap_deg'],lambda t,y:y[1]-self.mi['flare_altitude_ft']*FT,direction=-1)
            # Prescribed flare guidance; speed and gamma remain integrated states.
            # No instantaneous reset to touchdown speed or zero flight-path angle.
            state,t=self.flight_phase(state,t,'flare',self.mi['touchdown_speed_factor']*ld_stall['Vs_mps'],
                lambda t,y:math.radians(self.mi['flare_gamma_target_deg']),self.mi['landing_flap_deg'],
                lambda t,y:y[1],direction=-1)
            touchdown_x=float(state[0]);touchdown_gamma=float(state[3])
            touchdown_sink=-state[2]*math.sin(state[3])
            # Runway contact removes vertical velocity through the gear reaction.
            # Preserve horizontal velocity entering the constrained ground roll.
            state[2]*=math.cos(state[3]);state[3]=0.
            state,t,result.landing_ground_roll_m=self.landing(state,t)
            result.range_m=touchdown_x
            # Reserve is carried, not credited toward the 500-nmi route. Estimate
            # its allowance at the end-of-mission mass (constant-mass conservative
            # burn at the selected hold speed/altitude), using actual model power.
            reserve_state=state.copy();reserve_state[1]=self.mi['reserve_altitude_ft']*FT
            reserve_state[2]=self.mi['reserve_speed_kt']*KNOT;reserve_state[3]=0.
            self.current_phase='reserve'
            hold=self.control(reserve_state,reserve_state[2],0.,0.)
            if hold['throttle_saturated']:raise MissionFailure('reserve_power','Reserve-hold condition cannot maintain speed.')
            result.reserve_required_kg=hold['fuel_flow_kg_s']*self.mi['reserve_time_min']*60
            result.stall_estimates={'takeoff':to_stall,'landing':ld_stall,
                'touchdown_gamma_deg':math.degrees(touchdown_gamma),'touchdown_sink_mps':touchdown_sink}
            result.success=True;result.reason='complete';result.message='Mission integrated; reserve allowance evaluated separately.'
        except MissionFailure as exc:
            result.reason=exc.reason;result.message=str(exc)
        except (ValueError,RuntimeError) as exc:
            result.reason='model_domain';result.message=str(exc)
        result.rows=self.rows;result.time_s=t
        if self.rows:
            last=self.rows[-1]
            result.fuel_remaining_kg=max(0.,last['usable_fuel_kg'])
            result.fuel_burn_kg=initial_fuel_kg-result.fuel_remaining_kg
            result.end_mass_kg=last['mass_kg']
            if not result.success:result.range_m=last['range_nmi']*NM;result.time_s=last['time_s']
        result.confidence_min=self.confidence_min;result.max_trim_residual=self.max_residual
        result.confidence_audit=deepcopy(self.confidence_audit)
        result.wall_time_s=perf_counter()-mission_started
        result.phase_timings=self.phase_timings
        result.control_calls=self.control_calls
        result.wing_solve_calls=self.aero.wing.solve_calls
        result.tail_solve_calls=self.aero.tail.solve_calls
        result.wing_table_queries=getattr(self.aero.wing,'table_queries',0)
        result.wing_table_build_solves=getattr(self.aero.wing,'build_solves',0)
        result.aero_model=f'{type(self.aero.wing).__name__} + {type(self.aero.tail).__name__}' 
        return result


@dataclass
class ClosureResult:
    converged: bool
    reason: str
    gross_weight_lbf: float
    required_fuel_gal: float
    mass_residual_lbf: float
    fuel_residual_gal: float
    iterations: list
    mission: object = None
    weights: object = None


def close_weight(p,g,cfg,wing_section,tail_section,progress=None):
    """Nested coupled closure: exact mass balance for a dispatch-fuel trial,
    then a safeguarded secant iteration on mission burn + reserve - loaded fuel.
    Every outer iteration flies the mission; no Breguet substitute is used.
    Installed capacity and both convergence tolerances are enforced.
    """
    c=cfg['closure'];W=float(cfg['design']['trial_MTOW_lbf'])
    fuel_gal=min(cfg['design']['trial_usable_fuel_gal'],cfg['weights']['usable_fuel_gal'])
    capacity=cfg['weights']['usable_fuel_gal'];hist=[];mission=None;weights=None
    previous=None;mass_res=math.nan;fuel_res=math.nan
    payload=sum(cfg['design']['occupant_weights_lbf'])+cfg['weights']['baggage_lbf']
    rho_f=cfg['weights']['fuel_density_lbf_per_gal']
    for i in range(c['max_iterations']):
        iteration_started=perf_counter()
        def mass_balance(trial):
            return raymer_weights(p,g,cfg,trial).empty_weight_lbf+payload+fuel_gal*rho_f-trial
        try:
            W=brentq(mass_balance,c['min_gross_weight_lbf'],c['max_gross_weight_lbf'],xtol=1e-6)
        except ValueError:
            return ClosureResult(False,'weight_bounds',W,fuel_gal,math.nan,math.nan,hist,mission,weights)
        weights=raymer_weights(p,g,cfg,W)
        sim=MissionSimulator(p,g,cfg,weights,wing_section,tail_section)
        actual_W=(sim.dry_mass+fuel_gal*fuel_kg_per_gal(cfg))*G0/LBF
        mission=sim.simulate(fuel_gal*fuel_kg_per_gal(cfg))
        mass_res=actual_W-W
        if not mission.success:
            hist.append(dict(iteration=i+1,trial_gross_weight_lbf=W,dispatch_fuel_gal=fuel_gal,
                actual_loaded_weight_lbf=actual_W,status=mission.reason,message=mission.message))
            hist[-1].update(iteration_wall_time_s=perf_counter()-iteration_started,
                mission_wall_time_s=mission.wall_time_s,control_calls=mission.control_calls)
            if progress:progress(hist[-1])
            if mission.reason=='fuel_exhausted' and fuel_gal<capacity-1e-6:
                fuel_gal=min(capacity,max(fuel_gal*1.2,fuel_gal+3.));previous=None
                continue
            reason='fuel_capacity' if mission.reason=='fuel_exhausted' else mission.reason
            return ClosureResult(False,reason,W,fuel_gal,mass_res,math.nan,hist,mission,weights)
        required=(mission.fuel_burn_kg+mission.reserve_required_kg)/fuel_kg_per_gal(cfg)
        fuel_res=required-fuel_gal
        hist.append(dict(iteration=i+1,trial_gross_weight_lbf=W,dispatch_fuel_gal=fuel_gal,
            actual_loaded_weight_lbf=actual_W,required_fuel_gal=required,
            mass_residual_lbf=mass_res,fuel_residual_gal=fuel_res,status='mission_complete'))
        hist[-1].update(iteration_wall_time_s=perf_counter()-iteration_started,
            mission_wall_time_s=mission.wall_time_s,control_calls=mission.control_calls)
        if progress:progress(hist[-1])
        if required>capacity+1e-6:
            return ClosureResult(False,'fuel_capacity',W,required,mass_res,fuel_res,hist,mission,weights)
        if abs(mass_res)<=c['weight_tolerance_lbf'] and abs(fuel_res)<=c['fuel_tolerance_gal']:
            return ClosureResult(True,'converged',actual_W,fuel_gal,mass_res,fuel_res,hist,mission,weights)
        proposed=fuel_gal+c['relaxation']*fuel_res
        if previous is not None and abs(fuel_gal-previous[0])>1e-8:
            slope=(fuel_res-previous[1])/(fuel_gal-previous[0])
            if slope<-.1:
                secant=fuel_gal-fuel_res/slope
                if .5*fuel_gal<=secant<=1.5*fuel_gal:proposed=secant
        previous=(fuel_gal,fuel_res)
        fuel_gal=float(np.clip(proposed,.01,capacity))
    return ClosureResult(False,'iteration_limit',W,fuel_gal,mass_res,fuel_res,hist,mission,weights)


def estimated_tank_capacity_gal(p,g,cfg):
    """Conceptual wing tank usable volume, not a structural tank CAD proof.
    Integrate c(y)^2 over the specified symmetric tank bays, then multiply by
    NACA area factor*t/c and configured usable cross-section packing fraction.
    """
    s=cfg['sizing'];a,b=s['tank_start_semispan'],s['tank_end_semispan']
    cr=g['wing_root_chord_ft'];d=cr-g['wing_tip_chord_ft']
    integral=g['wing_span_ft']*(cr*cr*(b-a)-cr*d*(b*b-a*a)+d*d*(b**3-a**3)/3)
    ft3=integral*p['wing_tc']*s['airfoil_section_area_factor']*s['tank_packing_fraction']
    return max(0.,ft3*FT**3/USGAL-cfg['weights']['unusable_fuel_gal'])


def resize_wing_and_tails(p0,area_ft2,derive_geometry):
    """Hold baseline tail-volume coefficients approximately fixed during S sizing.
    Preserve tail AR and aft trailing-edge stations; iterate arm changes.
    This is a geometry rule, not proof of stability/control or structural sizing.
    """
    p=deepcopy(p0);old=derive_geometry(p0);p['wing_area']=float(area_ft2)
    lx=p['fuse_length']/23.5
    Vh=old['htail_area_ft2']*old['wing_to_htail_c4_dx_ft']/(old['wing_area_ft2']*old['wing_MAC_ft'])
    Vv=old['vtail_area_ft2']*old['wing_to_vtail_c4_dx_ft']/(old['wing_area_ft2']*old['wing_span_ft'])
    cos_h=math.cos(math.radians(p0['tail_incidence']))
    aft_h=p0['tail_x']*lx+p0['tail_chord']*cos_h
    aft_v=p0['fin_x']*lx+p0['fin_root_chord']
    aft_tip=(p0['fin_x']+p0['fin_sweep'])*lx+p0['fin_tip_chord']
    for _ in range(8):
        new=derive_geometry(p)
        Sh=Vh*new['wing_area_ft2']*new['wing_MAC_ft']/new['wing_to_htail_c4_dx_ft']
        p['tail_span']=math.sqrt(Sh*old['htail_AR']);p['tail_chord']=Sh/p['tail_span']
        p['tail_x']=(aft_h-p['tail_chord']*cos_h)/lx
        Sv=Vv*new['wing_area_ft2']*new['wing_span_ft']/new['wing_to_vtail_c4_dx_ft']
        factor=math.sqrt(Sv/old['vtail_area_ft2'])
        p['fin_height']=p0['fin_height']*factor
        p['fin_root_chord']=p0['fin_root_chord']*factor;p['fin_tip_chord']=p0['fin_tip_chord']*factor
        p['fin_x']=(aft_v-p['fin_root_chord'])/lx
        p['fin_sweep']=(aft_tip-p['fin_tip_chord'])/lx-p['fin_x']
    return p


def size_aircraft(p0,g0,cfg0,wing_section,tail_section,derive_geometry,rebuild_geometry=None,progress=None,initial_closure=None):
    """Bounded constraint-repair sizing in wing area, engine power and capacity.
    Not an optimizer or required S/AR/airfoil trade study. Re-close every candidate.
    Actual runs must rebuild candidate ESP geometry through rebuild_geometry(p).
    """
    cfg=deepcopy(cfg0);p=deepcopy(p0);cfg['design']['trial_MTOW_lbf']=cfg0['design']['trial_MTOW_lbf']
    history=[];s=cfg['sizing'];best=None
    hp0=cfg0['propulsion']['rated_power_hp'];engine0=cfg0['weights']['engine_dry_weight_lbf']
    for i in range(s['max_iterations']):
        g=rebuild_geometry(p) if rebuild_geometry else derive_geometry(p)
        if 'fuselage_wetted_area_ft2' not in g:g['fuselage_wetted_area_ft2']=g0['fuselage_wetted_area_ft2']
        evaluated_p,evaluated_cfg=deepcopy(p),deepcopy(cfg)
        cl=initial_closure if i==0 and initial_closure is not None else close_weight(p,g,cfg,wing_section,tail_section,progress=progress)
        row=dict(sizing_iteration=i+1,wing_area_ft2=p['wing_area'],engine_hp=cfg['propulsion']['rated_power_hp'],
            usable_capacity_gal=cfg['weights']['usable_fuel_gal'],closure_converged=cl.converged,closure_reason=cl.reason,
            gross_weight_lbf=cl.gross_weight_lbf)
        if not cl.converged:
            history.append(row)
            if cl.reason=='fuel_capacity':
                next_capacity=max(cfg['weights']['usable_fuel_gal']*1.15,cl.required_fuel_gal*1.03)
                limit=min(s['maximum_usable_fuel_gal'],estimated_tank_capacity_gal(p,g,cfg))
                if next_capacity<=limit:
                    cfg['weights']['usable_fuel_gal']=next_capacity
                    cfg['design']['trial_usable_fuel_gal']=min(next_capacity,cl.required_fuel_gal*1.02)
                    continue
                new_area=p['wing_area']*1.15
            elif cl.reason in ['trim','airspeed','phase_timeout','reserve_power']:
                new_area=p['wing_area']*(1.12 if cl.reason=='trim' else 1.0)
                if cl.reason!='trim':
                    cfg['propulsion']['rated_power_hp']*=1.10
                    cfg['weights']['engine_dry_weight_lbf']=engine0*(cfg['propulsion']['rated_power_hp']/hp0)**s['engine_weight_power_exponent']
            else:return dict(converged=False,reason=cl.reason,history=history,closure=cl,p=p,g=g,cfg=cfg)
        else:
            mission=cl.mission;mass=cl.gross_weight_lbf*LBF/G0
            sim=MissionSimulator(p,g,cfg,cl.weights,wing_section,tail_section)
            fuel=cl.required_fuel_gal*fuel_kg_per_gal(cfg);_,cg=sim.mass_cg(fuel)
            V=cfg['design']['dash_speed_kt']*KNOT;h=s['dash_altitude_ft']*FT
            prop=sim.prop.evaluate(V,h,1.)
            try:
                dash=sim.aero.trim(V,h,mass*G0,cg,thrust_N=prop['thrust_N'],compute_trim_drag=False)
                dash_margin=prop['thrust_N']*math.cos(math.radians(dash['alpha_body_deg']))-dash['drag_N']
            except (ValueError,RuntimeError) as exc:
                row['dash_error']=str(exc);history.append(row)
                return dict(converged=False,reason='dash_trim',history=history,closure=cl,p=p,g=g,cfg=cfg)
            tank_limit=estimated_tank_capacity_gal(p,g,cfg)
            checks=dict(range=mission.range_m>=cfg['mission']['range_nmi']*NM,
                takeoff_ground_roll=mission.takeoff_ground_roll_m<=s['takeoff_ground_roll_limit_ft']*FT,
                landing_ground_roll=mission.landing_ground_roll_m<=s['landing_ground_roll_limit_ft']*FT,
                dash=dash_margin>=-s['dash_force_tolerance_N'],
                fuel_volume=cfg['weights']['usable_fuel_gal']<=tank_limit,
                reserve=mission.fuel_remaining_kg+cfg['closure']['fuel_tolerance_gal']*fuel_kg_per_gal(cfg)>=mission.reserve_required_kg,
                section_confidence=mission.confidence_min>=s['minimum_section_confidence'])
            row.update(checks);row.update(takeoff_ground_roll_ft=mission.takeoff_ground_roll_m/FT,
                landing_ground_roll_ft=mission.landing_ground_roll_m/FT,range_nmi=mission.range_m/NM,
                dash_force_margin_N=dash_margin,estimated_usable_tank_limit_gal=tank_limit)
            history.append(row)
            physical_ok=all(v for key,v in checks.items() if key!='section_confidence')
            confidence_ok=checks['section_confidence'] or not s.get('confidence_blocks_sizing',True)
            if physical_ok and confidence_ok:
                return dict(converged=True,reason=('modeled_constraints_met' if checks['section_confidence'] else
                    'modeled_constraints_met_confidence_warning'),history=history,closure=cl,
                            p=p,g=g,cfg=cfg,dash=dash,dash_propulsion=prop)
            if not checks['section_confidence'] and s.get('confidence_blocks_sizing',True):
                return dict(converged=False,reason='section_data_validation',history=history,closure=cl,p=p,g=g,cfg=cfg)
            new_area=p['wing_area']
            if not checks['takeoff_ground_roll']:
                new_area*=min(1.25,max(1.05,mission.takeoff_ground_roll_m/(s['takeoff_ground_roll_limit_ft']*FT)))
            if not checks['landing_ground_roll']:
                new_area*=min(1.25,max(1.05,mission.landing_ground_roll_m/(s['landing_ground_roll_limit_ft']*FT)))
            if not checks['fuel_volume']:new_area*=1.12
            if not checks['dash']:
                Treq=dash['drag_N']/math.cos(math.radians(dash['alpha_body_deg']))
                air=atmosphere(h);vi=.5*(math.sqrt(V*V+2*Treq/(air['rho']*sim.prop.area))-V)
                required_hp=Treq*(V+vi)/cfg['propulsion']['disk_power_efficiency']/HP/(air['rho']/atmosphere(0.)['rho'])
                cfg['propulsion']['rated_power_hp']=max(cfg['propulsion']['rated_power_hp']*1.03,required_hp*1.03)
                # Explicit conceptual engine dry-weight scaling, not a real engine map.
                cfg['weights']['engine_dry_weight_lbf']=engine0*(cfg['propulsion']['rated_power_hp']/hp0)**s['engine_weight_power_exponent']
            cfg['design']['trial_MTOW_lbf']=cl.gross_weight_lbf
            cfg['design']['trial_usable_fuel_gal']=cl.required_fuel_gal
        if new_area>s['maximum_wing_area_ft2'] or cfg['propulsion']['rated_power_hp']>s['maximum_engine_hp']:
            return dict(converged=False,reason='sizing_bounds',history=history,closure=cl,p=evaluated_p,g=g,cfg=evaluated_cfg)
        p=resize_wing_and_tails(p0,new_area,derive_geometry)
    return dict(converged=False,reason='sizing_iteration_limit',history=history,closure=cl,p=evaluated_p,g=g,cfg=evaluated_cfg)



def plot_mission(mission,path,demo=False):
    """Optional four-panel PNG. CSV outputs remain available without matplotlib."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    if not mission.rows:return False
    rows=mission.rows
    t=np.array([r['time_s']/3600 for r in rows])
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    axes[0,0].plot([r['range_nmi'] for r in rows],[r['altitude_ft'] for r in rows])
    axes[0,0].set(xlabel='Range [nmi]',ylabel='Altitude [ft]')
    axes[0,1].plot(t,[r['speed_kt'] for r in rows]);axes[0,1].set(xlabel='Time [h]',ylabel='Airspeed [kt]')
    axes[1,0].plot(t,[r['usable_fuel_kg'] for r in rows]);axes[1,0].set(xlabel='Time [h]',ylabel='Usable fuel [kg]')
    axes[1,1].plot(t,[r['cg_station_ft'] for r in rows]);axes[1,1].set(xlabel='Time [h]',ylabel='CG station aft of datum [ft]')
    for ax in axes.flat:ax.grid(alpha=.25)
    fig.suptitle(('DEMO -- synthetic airfoil curves | ' if demo else '')+
                 ('Mission complete' if mission.success else f'Incomplete mission: {mission.reason}'))
    fig.savefig(path,dpi=160);plt.close(fig)
    return True


def run_project_workflow(mode,p,g,cfg,wing_section,tail_section,derive_geometry,rebuild_geometry,output,demo=False):
    """Driver/report writer; no input settings hidden outside Project2.py."""
    import csv,json
    from pathlib import Path
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    def write_csv(name,rows):
        if not rows:return
        fields=list(dict.fromkeys(k for row in rows for k in row))
        with (output/name).open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    def safe(obj):
        if isinstance(obj,np.bool_):return bool(obj)
        if hasattr(obj,'__dict__'):return safe(obj.__dict__)
        if isinstance(obj,np.ndarray):return safe(obj.tolist())
        if isinstance(obj,dict):return {str(k):safe(v) for k,v in obj.items()}
        if isinstance(obj,(list,tuple)):return [safe(v) for v in obj]
        if isinstance(obj,(float,np.floating)):return float(obj) if np.isfinite(obj) else None
        if isinstance(obj,(np.integer,)):return int(obj)
        return obj
    def progress(row):
        print(f"  closure {row['iteration']:2d}: Wtrial={row['trial_gross_weight_lbf']:.1f} lbf, "
              f"fuel={row['dispatch_fuel_gal']:.2f} gal, {row['status']}; "
              f"computer time={row.get('iteration_wall_time_s',0.):.2f} s",flush=True)
    print(f"\nRunning {mode}; takeoff/landing limits "
          f"{cfg['sizing']['takeoff_ground_roll_limit_ft']:g}/"
          f"{cfg['sizing']['landing_ground_roll_limit_ft']:g} ft, GROUND ROLL ONLY.",flush=True)
    if demo:print('DEMO MODE: synthetic section data; no aircraft feasibility claim.',flush=True)
    sizing=None;closure=None
    if mode=='mission':
        weights=raymer_weights(p,g,cfg,cfg['design']['trial_MTOW_lbf'])
        mission=MissionSimulator(p,g,cfg,weights,wing_section,tail_section).simulate(
            cfg['design']['trial_usable_fuel_gal']*fuel_kg_per_gal(cfg))
    elif mode=='closure':
        closure=close_weight(p,g,cfg,wing_section,tail_section,progress=progress)
        mission=closure.mission;weights=closure.weights
    else:
        sizing=size_aircraft(p,g,cfg,wing_section,tail_section,derive_geometry,rebuild_geometry,progress)
        closure=sizing['closure'];mission=closure.mission;weights=closure.weights
        p,g,cfg=sizing['p'],sizing['g'],sizing['cfg']
        write_csv('sizing_history.csv',sizing['history'])
        write_csv('sized_geometry_parameters.csv',[dict(parameter=n,value=v) for n,v in p.items()])
    if closure:write_csv('closure_history.csv',closure.iterations)
    if mission:
        write_csv('mission_history.csv',mission.rows)
        plot_mission(mission,output/'mission_profile.png',demo=demo)
        write_csv('phase_timing.csv',mission.phase_timings)
        write_csv('confidence_by_context.csv',[dict(context=key,**value)
            for key,value in mission.confidence_audit.items()])
        phase_confidence={}
        for sample in mission.rows:
            value=sample.get('section_confidence_min')
            if value is None:continue
            old=phase_confidence.get(sample['phase'])
            if old is None or value<old['section_confidence_min']:
                phase_confidence[sample['phase']]={key:sample[key] for key in (
                    'phase','time_s','speed_kt','altitude_ft','flap_deg','section_confidence_min',
                    'coefficient_reference_active','coefficient_evaluation_speed_mps',
                    'aerodynamic_force_fraction_of_weight') if key in sample}
        write_csv('confidence_by_phase.csv',list(phase_confidence.values()))
    if weights:
        write_csv('weight_statement.csv',[dict(component=c.name,weight_lbf=c.weight_lbf,
            x_cad_ft=c.cg_cad_ft[0],method=c.basis) for c in weights.components])
    report=dict(mode=mode,demo_only=demo,distance_interpretation='ground_roll_only',
        reserve_assumption_min=cfg['mission']['reserve_time_min'],
        geometry=p,derived_geometry=g,configuration=cfg,mission=mission,closure=closure,sizing=sizing)
    (output/'mission_closure_report.json').write_text(json.dumps(safe(report),indent=2,allow_nan=False)+'\n')
    lines=[f'MAE 451 Project 2 -- {mode}',f'Demo-only synthetic section data: {demo}',
        f"Takeoff/landing assumption: GROUND ROLL ONLY; limits "
        f"{cfg['sizing']['takeoff_ground_roll_limit_ft']:g}/"
        f"{cfg['sizing']['landing_ground_roll_limit_ft']:g} ft.",
        f'Reserve fuel assumption: {cfg["mission"]["reserve_time_min"]:.0f} min; not credited toward route.',
        'Sizing is constraint repair, not an optimum or the required S/AR/airfoil trade study.']
    if mission:
        lines += [f'Mission completed: {mission.success}; {mission.reason}: {mission.message}',
            f'Route distance: {mission.range_m/NM:.2f} nmi',f'Simulated mission duration: {mission.time_s/3600:.3f} h',
            f'Takeoff ground roll: {mission.takeoff_ground_roll_m/FT:.1f} ft',
            f'Landing ground roll: {mission.landing_ground_roll_m/FT:.1f} ft',
            f'Usable fuel burned: {mission.fuel_burn_kg/fuel_kg_per_gal(cfg):.2f} gal',
            f'Reserve allowance: {mission.reserve_required_kg/fuel_kg_per_gal(cfg):.2f} gal',
            f'Usable fuel remaining: {mission.fuel_remaining_kg/fuel_kg_per_gal(cfg):.2f} gal',
            f'Minimum section-model confidence: {mission.confidence_min:.3f}',
            f'Last mission computer runtime: {mission.wall_time_s:.2f} s',
            f'Trim/control calls: {mission.control_calls}; direct wing/tail solves: {mission.wing_solve_calls}/{mission.tail_solve_calls}',
            f'Aerodynamic model: {mission.aero_model}',
            f'Wing-table queries: {mission.wing_table_queries}; new LLT build solves: {mission.wing_table_build_solves}']
    if mission and mission.confidence_audit:
        lines.append('Confidence by context (raw conservative screening retained):')
        for category,entry in mission.confidence_audit.items():
            lines.append(f"  {category}: {entry['minimum']:.3f}; phase={entry['phase']}; "
                         f"speed={entry.get('speed_kt',entry.get('reference_speed_kt',float('nan'))):.1f} kt")
    if closure:lines += [f'Weight closure converged: {closure.converged}; {closure.reason}',
        f'Gross weight: {closure.gross_weight_lbf:.2f} lbf',
        f'Dispatch usable fuel: {closure.required_fuel_gal:.3f} gal',
        f'Mass residual: {closure.mass_residual_lbf:.3f} lbf; fuel residual: {closure.fuel_residual_gal:.4f} gal']
    if sizing:lines += [f'Modeled sizing constraints met: {sizing["converged"]}; {sizing["reason"]}',
        f'Wing area: {p["wing_area"]:.2f} ft^2; engine power: {cfg["propulsion"]["rated_power_hp"]:.1f} hp']
    if sizing and sizing['reason']=='section_data_validation':
        lines.append(f"Sizing paused: minimum section confidence {mission.confidence_min:.3f} "
            f"is below the configured screening threshold {cfg['sizing']['minimum_section_confidence']:.3f}. "
            "This threshold is an analysis assumption, not a project requirement or percent accuracy.")
    lines += ['Pending validation: stall/flap behavior, structural loads, CG/stability envelope,',
        'runway friction, tank layout and selected real engine/propeller installation.',
        'Runway checks use mission dispatch/touchdown weights; obstacle-clearance distance is not the ground-roll limit.']
    (output/'mission_summary.txt').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines),flush=True)
    return report
