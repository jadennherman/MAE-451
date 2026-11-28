"""One-run conceptual design and submission figures. Inputs stay in Project2.py.

Uses the existing nonlinear aero, 2DOF mission and Raymer models. Confidence is
reported, not used as a physical feasibility constraint in this workflow.
"""
from copy import deepcopy
from pathlib import Path
import csv,itertools,json,math,re
import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from project2_models import FT,LBF,G0,KNOT,atmosphere,raymer_weights,naca4_coordinates
from project2_mission import (MissionSimulator,close_weight,size_aircraft,
    resize_wing_and_tails,estimated_tank_capacity_gal,fuel_kg_per_gal)


def clean(value):
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,dict):return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    if hasattr(value,'__dict__'):return clean(value.__dict__)
    if isinstance(value,float) and not math.isfinite(value):return None
    return value


def write_csv(path,rows):
    if not rows:return
    rows=clean(rows)
    with Path(path).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader();writer.writerows(rows)


def airfoil_name(p):
    return f"NACA {round(p['wing_camber']*100):1d}4{round(p['wing_tc']*100):02d}" if p['wing_camber'] else f"NACA 00{round(p['wing_tc']*100):02d}"


def assess(p,g,cfg,closure,section,tail):
    row=dict(wing_area_ft2=p['wing_area'],aspect_ratio=p['wing_AR'],airfoil=airfoil_name(p),
        engine_hp=cfg['propulsion']['rated_power_hp'],closure=closure.converged,
        status=closure.reason,feasible=False,gross_weight_lbf=closure.gross_weight_lbf)
    if not closure.converged or closure.mission is None:return row
    m=closure.mission;s=cfg['sizing'];sim=MissionSimulator(p,g,cfg,closure.weights,section,tail)
    W=closure.gross_weight_lbf*LBF;fuel=closure.required_fuel_gal*fuel_kg_per_gal(cfg)
    _,cg=sim.mass_cg(fuel);V=cfg['design']['dash_speed_kt']*KNOT;h=s['dash_altitude_ft']*FT
    try:
        pr=sim.prop.evaluate(V,h,1.)
        aero=sim.aero.trim(V,h,W,cg,thrust_N=pr['thrust_N'],compute_trim_drag=False)
        margin=pr['thrust_N']*math.cos(math.radians(aero['alpha_body_deg']))-aero['drag_N']
    except (ValueError,RuntimeError) as exc:row.update(status='dash_trim',error=str(exc));return row
    checks=dict(design_bounds=p['wing_area']<=s['maximum_wing_area_ft2'] and cfg['propulsion']['rated_power_hp']<=s['maximum_engine_hp'],range=m.range_m>=cfg['mission']['range_nmi']*1852,
        takeoff=m.takeoff_ground_roll_m<=s['takeoff_ground_roll_limit_ft']*FT,
        landing=m.landing_ground_roll_m<=s['landing_ground_roll_limit_ft']*FT,
        dash=margin>=-s['dash_force_tolerance_N'],
        tank_volume=cfg['weights']['usable_fuel_gal']<=estimated_tank_capacity_gal(p,g,cfg),
        reserve=m.fuel_remaining_kg+cfg['closure']['fuel_tolerance_gal']*fuel_kg_per_gal(cfg)>=m.reserve_required_kg)
    row.update(checks);row.update(feasible=all(checks.values()),status='evaluated',
        takeoff_ft=m.takeoff_ground_roll_m/FT,landing_ft=m.landing_ground_roll_m/FT,
        range_nmi=m.range_m/1852,dash_margin_N=margin,fuel_gal=closure.required_fuel_gal,
        burn_gal=m.fuel_burn_kg/fuel_kg_per_gal(cfg),confidence=m.confidence_min)
    return row


def design_studies(p0,g0,cfg0,section_for,tail,derive,rebuild):
    cfg=deepcopy(cfg0);cfg['sizing']['confidence_blocks_sizing']=False
    cfg['mission']['print_phase_progress']=False
    results=[];cache={}
    def key_for(p,c):
        return (tuple((k,round(float(v),10)) for k,v in sorted(p.items())),
                round(c['propulsion']['rated_power_hp'],10),round(c['weights']['usable_fuel_gal'],10))
    def progress(row):
        print(f"    closure {row['iteration']}: {row['trial_gross_weight_lbf']:.0f} lb, "
              f"{row['dispatch_fuel_gal']:.2f} gal, {row['status']}",flush=True)
    def geometry(p):
        g=rebuild(p) if rebuild else derive(p)
        g.setdefault('fuselage_wetted_area_ft2',g0['fuselage_wetted_area_ft2']);return g
    def candidate(p,c,study,label):
        key=key_for(p,c)
        if key not in cache:
            print(f"  {study}: {label}",flush=True)
            g=geometry(p);section=section_for(p)
            cl=close_weight(p,g,c,section,tail,progress)
            cache[key]=dict(p=deepcopy(p),g=g,cfg=deepcopy(c),cl=cl,section=section,
                metrics=assess(p,g,c,cl,section,tail))
        value=cache[key];results.append(dict(study=study,label=label,**value['metrics']));return value
    baseline=candidate(deepcopy(p0),cfg,'baseline','Original concept')
    best=baseline
    sizing_history=[]
    if not best['metrics']['feasible']:
        print('  Finding a candidate that meets the modeled physical constraints...',flush=True)
        sized=size_aircraft(p0,g0,cfg,section_for(p0),tail,derive,rebuild,progress,initial_closure=baseline['cl'])
        sizing_history=sized['history'];p=sized['p'];c=sized['cfg'];g=sized['g'];cl=sized['closure']
        best=dict(p=p,g=g,cfg=c,cl=cl,section=section_for(p),metrics=assess(p,g,c,cl,section_for(p),tail))
        results.append(dict(study='sizing',label='Constraint-repair result',**best['metrics']))
        cache[key_for(p,c)]=best
    if cfg['report']['run_trades']:
        for study in ('wing_area','aspect_ratio','airfoil'):
            reference=best;candidates=[reference]
            if reference['cl'].converged:
                reference['cfg']['design']['trial_MTOW_lbf']=reference['cl'].gross_weight_lbf
                reference['cfg']['design']['trial_usable_fuel_gal']=reference['cl'].required_fuel_gal
            values=(cfg['report']['area_factors'] if study=='wing_area' else
                    cfg['report']['aspect_ratios'] if study=='aspect_ratio' else cfg['report']['airfoils'])
            for value in values:
                p=deepcopy(reference['p']);c=deepcopy(reference['cfg'])
                if study=='wing_area':p=resize_wing_and_tails(p,min(p['wing_area']*value,c['sizing']['maximum_wing_area_ft2']),derive);label=f"S={p['wing_area']:.1f} ft2"
                elif study=='aspect_ratio':
                    p['wing_AR']=float(value);p=resize_wing_and_tails(p,p['wing_area'],derive);label=f'AR={value:g}'
                else:
                    p['wing_camber']=int(value[0])/100;p['wing_tc']=int(value[2:])/100;label=f'NACA {value}'
                try:candidates.append(candidate(p,c,study,label))
                except (ValueError,RuntimeError) as exc:
                    results.append(dict(study=study,label=label,feasible=False,status='model_error',error=str(exc)))
            feasible=[v for v in candidates if v['metrics']['feasible']]
            if feasible:best=min(feasible,key=lambda v:v['cl'].gross_weight_lbf)
    geometry(best['p'])  # Leave live ESP geometry at the selected candidate.
    return baseline,best,results,sizing_history


def loading_cases(p,g,cfg,weights):
    rows=[]
    for seats in itertools.product((0,1),repeat=4):
        payload=sum(np.asarray(cfg['design']['occupant_weights_lbf'])*seats)+cfg['weights']['baggage_lbf']
        legal_fuel=np.clip((weights.trial_gross_weight_lbf-weights.empty_weight_lbf-payload)/cfg['weights']['fuel_density_lbf_per_gal'],0,cfg['weights']['usable_fuel_gal'])
        for fuel in sorted(set([0.,float(legal_fuel),cfg['design']['trial_usable_fuel_gal'],cfg['weights']['usable_fuel_gal']])):
            case=weights.loading(np.asarray(cfg['design']['occupant_weights_lbf'])*seats,fuel,p,g,cfg)
            rows.append(dict(seats=''.join(map(str,seats)),pilot_present=bool(seats[0]),fuel_gal=fuel,
                weight_lbf=case['weight_lbf'],x_cg_ft=case['cg_cad_ft'][0],y_cg_ft=case['cg_cad_ft'][1],z_cg_ft=case['cg_cad_ft'][2],
                percent_MAC=case['cg_percent_MAC'],within_design_gross=case['weight_lbf']<=weights.trial_gross_weight_lbf+1))
    return rows


def gear_metrics(p,g,cfg,loads):
    # Use dispatch-legal pilot-present combinations for operational gear metrics;
    # all enumerated combinations remain in the CG table and figure.
    legal=[r for r in loads if r['pilot_present'] and r['within_design_gross']]
    if not legal:legal=loads
    r=cfg['report'];xm=g['gear_main_cad_ft'][0];xn=g['gear_nose_cad_ft'][0];track=p['gear_track'];rows=[]
    xt=r['tail_contact_station_fraction']*p['fuse_length']
    tail_angle=math.degrees(math.atan2(r['tail_contact_height_ft'],xt-xm))
    for case in legal:
        x=case['x_cg_ft'];h=case['z_cg_ft']
        # Perpendicular distance to nose-wheel/main-wheel contact edge in plan.
        d=((track/2)*(x-xn)-(xm-xn)*abs(case.get('y_cg_ft',0.)))/math.hypot(xm-xn,track/2)
        overturn=math.degrees(math.atan2(h,d))
        rows.append(dict(seats=case['seats'],fuel_gal=case['fuel_gal'],x_cg_ft=x,
            nose_load_fraction=(xm-x)/(xm-xn),forward_margin_deg=math.degrees(math.atan2(xm-x,h)),
            overturn_deg=overturn,lateral_tip_angle_deg=90-overturn,touchdown_clearance_deg=tail_angle,
            prop_ground_clearance_ft=g['prop_ground_clearance_ft']))
    return rows


def wing_structure(p,g,cfg,W_N):
    """Two-spar closed aluminum box, bending/shear/buckling beam screening.
    Elliptic lift, ultimate load; no inertial relief, detailed torsion or joints.
    """
    r=cfg['report'];b=g['wing_span_m'];y=np.linspace(0,b/2,121)
    nult=1.5*cfg['weights']['flight_limit_load_factor'];L=nult*W_N
    load=2*L/(np.pi*(b/2))*np.sqrt(np.maximum(0,1-(y/(b/2))**2))
    shear=np.array([trapezoid(load[i:],y[i:]) for i in range(len(y))])
    moment=np.array([trapezoid(load[i:]*(y[i:]-y[i]),y[i:]) for i in range(len(y))])
    cr=g['wing_root_chord_ft']*FT;c=cr*(1-(1-p['wing_taper'])*y/(b/2))
    h=r['box_depth_fraction_of_airfoil']*p['wing_tc']*c
    width=(r['spar_locations_xc'][1]-r['spar_locations_xc'][0])*c
    E=r['elastic_modulus_Pa'];nu=r['poisson_ratio'];cw=r['cap_width_m'];rho=r['density_kg_m3']
    plate=math.pi**2*E/(12*(1-nu**2))
    # Four caps; each spar has upper/lower cap. Outstand cap width = cw/2.
    cap=np.maximum.reduce([np.full_like(y,r['minimum_cap_thickness_m']),
        moment/(2*h*cw*r['normal_allowable_Pa']),
        (moment*cw/(8*h*.43*plate))**(1/3)])
    web=np.maximum.reduce([np.full_like(y,r['minimum_web_thickness_m']),
        shear/(2*h*r['shear_allowable_Pa']),
        (shear*h/(2*5.34*plate))**(1/3)])
    skin=r['skin_thickness_m'];area=cw*cap
    I=area*h*h+2*web*h**3/12+2*(width*skin**3/12+width*skin*(h/2)**2)
    sigma=moment*h/(2*I);tau=shear/(2*h*web)
    slope=cumulative_trapezoid(moment/(E*I),y,initial=0.)
    deflection=cumulative_trapezoid(slope,y,initial=0.)
    mass_per_m=rho*(4*area+2*h*web+2*width*skin)
    primary=2*trapezoid(mass_per_m,y)
    total=primary*(1+r['secondary_structure_mass_fraction'])+r['rib_and_attachment_mass_kg']
    return dict(y_m=y,load_N_m=load,shear_N=shear,moment_Nm=moment,cap_thickness_m=cap,
        web_thickness_m=web,depth_m=h,box_width_m=width,normal_stress_Pa=sigma,shear_stress_Pa=tau,
        tip_deflection_ultimate_m=deflection[-1],mass_kg=total,primary_box_mass_kg=primary,
        normal_margin=r['normal_allowable_Pa']/max(sigma)-1,
        shear_margin=r['shear_allowable_Pa']/max(tau)-1,
        ultimate_load_factor=nult,cap_buckling_margin=float(np.min(.43*plate*(cap/(cw/2))**2/np.maximum(sigma,1.))-1),
        web_buckling_margin=float(np.min(5.34*plate*(web/h)**2/np.maximum(tau,1.))-1))


def run_report(p0,g0,cfg0,section_for,tail,derive,rebuild,output,csm_path=None,demo=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    print('\nREPORT RUN: sizing, area/AR/airfoil trades, mission and submission figures.',flush=True)
    print('Confidence is advisory; invalid physics and unmet requirements remain explicit.',flush=True)
    baseline,best,trades,sizing_history=design_studies(p0,g0,cfg0,section_for,tail,derive,rebuild)
    p,g,cfg,cl,section=(best[k] for k in ('p','g','cfg','cl','section'))
    write_csv(output/'trade_studies.csv',trades);write_csv(output/'sizing_history.csv',sizing_history)
    if cl.mission is None or cl.weights is None:raise RuntimeError(f'No reportable closed mission: {cl.reason}')
    mission=cl.mission;W=cl.gross_weight_lbf*LBF
    cfg['design']['trial_MTOW_lbf']=cl.gross_weight_lbf
    cfg['design']['trial_usable_fuel_gal']=cl.required_fuel_gal
    sim=MissionSimulator(p,g,cfg,cl.weights,section,tail)
    fuel=cl.required_fuel_gal*fuel_kg_per_gal(cfg);_,cg=sim.mass_cg(fuel)
    plots=[];pdf=PdfPages(output/'analysis_figures.pdf')
    def save(fig,name):
        fig.tight_layout();
        if demo:fig.text(.99,.01,'SYNTHETIC SOFTWARE CHECK — NOT AIRCRAFT RESULTS',ha='right',color='firebrick',fontsize=8)
        fig.savefig(output/(name+'.png'),dpi=160);pdf.savefig(fig);plt.close(fig);plots.append(name)
    def csvfile(name,rows):write_csv(output/(name+'.csv'),rows)
    csvfile('mission_history',mission.rows);csvfile('closure_history',cl.iterations)
    loading=cl.weights.loading(cfg['design']['occupant_weights_lbf'],cl.required_fuel_gal,p,g,cfg)
    csvfile('weight_statement',[dict(component=c.name,weight_lbf=c.weight_lbf,x_cg_ft=c.cg_cad_ft[0],basis=c.basis,row_type='component') for c in loading['components']]+
        [dict(component='EMPTY SUBTOTAL',weight_lbf=cl.weights.empty_weight_lbf,x_cg_ft=cl.weights.empty_cg_cad_ft[0],row_type='subtotal'),
         dict(component='DISPATCH TOTAL',weight_lbf=loading['weight_lbf'],x_cg_ft=cg[0],row_type='total')])
    csvfile('confidence_by_context',[dict(context=k,**v) for k,v in mission.confidence_audit.items()])
    csvfile('selected_geometry_parameters',[dict(parameter=k,value=v) for k,v in p.items()])
    if csm_path is not None and Path(csm_path).is_file():
        text=Path(csm_path).read_text()
        for key,value in p.items():
            pattern=r'(?im)^(\s*DESPMTR\s+'+re.escape(key)+r'\s+)[^\r\n#]+'
            text=re.sub(pattern,lambda match:match.group(1)+f'{float(value):.10g} ',text)
        (output/'selected_design.csm').write_text(text)
    # External concept image and internal arrangement are parameterized drawings.
    fig=plt.figure(figsize=(11,7));ax=fig.add_subplot(111,projection='3d')
    x=np.linspace(0,p['fuse_length'],45);theta=np.linspace(0,2*np.pi,28)
    radius=np.maximum(0.,np.sin(np.pi*x/p['fuse_length']))**.7
    X,T=np.meshgrid(x,theta);R=np.tile(radius,(len(theta),1))
    ax.plot_surface(X,p['cabin_width']/2*R*np.cos(T),3.6+1.7*R*np.sin(T),color='silver',alpha=.9)
    def surface(vertices,color):ax.add_collection3d(Poly3DCollection([vertices],facecolors=color,alpha=.85,edgecolors='k'))
    for sign in (-1,1):
        sy=sign*g['wing_span_ft']/2;z=p['wing_z']+abs(sy)*math.tan(math.radians(p['wing_dihedral']))
        surface([(p['wing_x'],0,p['wing_z']),(p['wing_x'],sy,z),
            (p['wing_x']+g['wing_tip_chord_ft'],sy,z),(p['wing_x']+g['wing_root_chord_ft'],0,p['wing_z'])],'steelblue')
        surface([(p['tail_x'],0,p['tail_z']),(p['tail_x'],sign*p['tail_span']/2,p['tail_z']),
            (p['tail_x']+p['tail_chord'],sign*p['tail_span']/2,p['tail_z']),(p['tail_x']+p['tail_chord'],0,p['tail_z'])],'steelblue')
    surface([(p['fin_x'],0,p['fin_z']),(p['fin_x']+p['fin_root_chord'],0,p['fin_z']),
        (p['fin_x']+p['fin_sweep']+p['fin_tip_chord'],0,p['fin_z']+p['fin_height']),
        (p['fin_x']+p['fin_sweep'],0,p['fin_z']+p['fin_height'])],'steelblue')
    for yy in (-p['gear_track']/2,p['gear_track']/2):
        ax.plot([p['gear_main_x']]*2,[yy]*2,[p['wheel_radius'],p['wing_z']],color='k',lw=3)
    circle=np.linspace(0,2*np.pi,80)
    for wx,wy in [(p['gear_main_x'],-p['gear_track']/2),(p['gear_main_x'],p['gear_track']/2),
                  (p['gear_main_x']-p['gear_wheelbase'],0.)]:
        ax.plot(wx+p['wheel_radius']*np.cos(circle),np.full_like(circle,wy),
                p['wheel_radius']+p['wheel_radius']*np.sin(circle),color='k',lw=2)
    ax.plot([p['gear_main_x']-p['gear_wheelbase']]*2,[0,0],[p['wheel_radius'],3.2],color='k',lw=2)
    ax.plot([.8,.8],[0,0],[p['prop_z']-p['prop_diameter']/2,p['prop_z']+p['prop_diameter']/2],color='dimgray',lw=3)
    ax.set(xlim=(0,p['fuse_length']),ylim=(-g['wing_span_ft']/2,g['wing_span_ft']/2),zlim=(0,8),
        xlabel='CAD x aft [ft]',ylabel='y [ft]',zlabel='z up [ft]',title='Selected concept: schematic external geometry')
    ax.set_box_aspect((p['fuse_length'],g['wing_span_ft'],8));ax.view_init(22,-145);save(fig,'concept_geometry')
    fig,ax=plt.subplots(figsize=(11,6));ax.plot(x,p['cabin_width']/2*radius,'k',x,-p['cabin_width']/2*radius,'k')
    scale=p['fuse_length']/23.5
    for i,weight in enumerate(cfg['design']['occupant_weights_lbf']):
        seat=(cfg['weights']['front_occupant_x_ft'] if i<2 else cfg['weights']['rear_occupant_x_ft'])*scale
        yy=(-1 if i%2==0 else 1)*.75
        ax.add_patch(plt.Rectangle((seat-.55,yy-.45),1.1,.9,fc='cornflowerblue'))
        ax.text(seat,yy,('Pilot' if i==0 else f'Pax {i}')+f'\n{weight:g} lb',ha='center',va='center',fontsize=7)
    bx=cfg['weights']['baggage_x_ft']*scale
    ax.add_patch(plt.Rectangle((bx-.5,-.6),1.,1.2,fc='tan'));ax.text(bx,0,f"Baggage {cfg['weights']['baggage_lbf']:g} lb",rotation=90,ha='center',va='center',fontsize=7)
    semi=g['wing_span_ft']/2
    for sign in (-1,1):
        inner=cfg['sizing']['tank_start_semispan']*semi;outer=cfg['sizing']['tank_end_semispan']*semi
        yy=inner if sign>0 else -outer
        ax.add_patch(plt.Rectangle((p['wing_x']+.2*g['wing_root_chord_ft'],yy),
            .4*g['wing_root_chord_ft'],outer-inner,fc='lightgreen',ec='green',hatch='//',alpha=.6))
        ax.text(p['wing_x']+.4*g['wing_root_chord_ft'],sign*(inner+outer)/2,'Fuel bay',ha='center',va='center',rotation=90,fontsize=8)
    ax.scatter([cg[0]],[0],c='r',marker='x',s=80,label='Dispatch CG');ax.legend()
    ax.set(xlabel='CAD station aft of nose [ft]',ylabel='y [ft]',ylim=(-outer-1,outer+1),title='Internal arrangement: four occupant envelopes, baggage and CG');ax.set_aspect('equal');save(fig,'internal_arrangement')
    # Mission and mass/CG reporting.
    fig,axes=plt.subplots(3,1,figsize=(10,9),sharex=True);t=np.array([v['time_s'] for v in mission.rows])/3600
    for ax,key,label in zip(axes,['altitude_ft','speed_kt','usable_fuel_kg'],['Altitude [ft]','Airspeed [kt]','Usable fuel [kg]']):
        ax.plot(t,[v[key] for v in mission.rows]);ax.set_ylabel(label);ax.grid()
    axes[-1].set_xlabel('Mission time [h]');fig.suptitle('2DOF mission: '+('complete' if mission.success else mission.reason));save(fig,'mission_profile')
    fig,axes=plt.subplots(2,1,figsize=(10,6),sharex=True)
    axes[0].plot(t,[-v.get('wing_moment_without_tail_Nm',float('nan')) for v in mission.rows])
    axes[0].set_ylabel('Required tail counter-moment [Nm]')
    axes[1].plot(t,[v.get('tail_lift_N',float('nan')) for v in mission.rows])
    axes[1].set(xlabel='Mission time [h]',ylabel='Tail lift [N]')
    for ax in axes:ax.grid()
    save(fig,'mission_trim_moment')
    fig,ax=plt.subplots(figsize=(10,5));ax.barh([c.name for c in cl.weights.components],[c.weight_lbf for c in cl.weights.components]);ax.set_xlabel('Empty component weight [lb]');save(fig,'weights')
    loads=loading_cases(p,g,cfg,cl.weights);csvfile('cg_loading_cases',loads)
    fig,ax=plt.subplots(figsize=(8,5))
    for legal,color in [(False,'silver'),(True,'navy')]:
        group=[v for v in loads if (v['pilot_present'] and v['within_design_gross'])==legal]
        ax.scatter([v['percent_MAC'] for v in group],[v['weight_lbf'] for v in group],c=color,label='Pilot present, within design gross' if legal else 'Other combinations')
    ax.set(xlabel='CG [% MAC]',ylabel='Loaded weight [lb]',title='CG loading combinations; not a certified allowable envelope');ax.legend();ax.grid();save(fig,'cg_envelope')
    print('  Report: nonlinear aerodynamics, trim and performance...',flush=True)
    # Nonlinear aero and trimmed polar/trim-moment report.
    aero_rows=[];trim_rows=[];speeds=cfg['report']['performance_speeds_kt']
    h=cfg['design']['cruise_altitude_ft']*FT
    for flap in cfg['aero']['flap_settings_deg']:
        for alpha in np.arange(cfg['aero']['trim_alpha_min_deg'],16.01,1):
            row=dict(flap_deg=flap,alpha_body_deg=alpha)
            try:row.update(sim.aero.evaluate(alpha,60.,h,cg,flap));row['status']='computed'
            except (ValueError,RuntimeError) as exc:row.update(status='invalid',error=str(exc))
            aero_rows.append(row)
        for kt in speeds:
            row=dict(flap_deg=flap,speed_kt=kt)
            try:row.update(sim.aero.trim(kt*KNOT,h,W,cg,flap_deg=flap));row['status']='trimmed'
            except (ValueError,RuntimeError) as exc:row.update(status='invalid',error=str(exc))
            trim_rows.append(row)
    csvfile('nonlinear_aerodynamics',aero_rows);csvfile('trim_and_drag',trim_rows)
    fig,axes=plt.subplots(1,3,figsize=(14,4))
    for flap in cfg['aero']['flap_settings_deg']:
        rows=[v for v in aero_rows if v['flap_deg']==flap]
        for ax,key in zip(axes,['CL','CD_profile','CD_induced']):ax.plot([v['alpha_body_deg'] for v in rows],[v.get(key,float('nan')) for v in rows],label=f'{flap:g} deg flap');ax.set(xlabel='Body alpha [deg]',ylabel=key);ax.grid()
    axes[0].legend();save(fig,'nonlinear_aerodynamics')
    fig,axes=plt.subplots(1,3,figsize=(14,4))
    for flap in cfg['aero']['flap_settings_deg']:
        rows=[v for v in trim_rows if v['flap_deg']==flap]
        for ax,key in zip(axes,['drag_N','wing_moment_without_tail_Nm','trim_drag_increment_N']):
            ax.plot([v['speed_kt'] for v in rows],[v.get(key,float('nan')) for v in rows],label=f'{flap:g} deg flap');ax.set(xlabel='Airspeed [kt]',ylabel=key);ax.grid()
    axes[0].legend();save(fig,'trim_and_drag')
    fig,axes=plt.subplots(1,3,figsize=(13,4))
    for flap in cfg['aero']['flap_settings_deg']:
        rows=[v for v in trim_rows if v['flap_deg']==flap]
        for ax,key in zip(axes,['CD','CD_profile','CD_induced']):
            ax.plot([v['speed_kt'] for v in rows],[v.get(key,float('nan')) for v in rows],label=f'{flap:g} deg')
            ax.set(xlabel='Airspeed [kt]',ylabel=key);ax.grid()
    axes[0].legend();save(fig,'drag_components_vs_speed')
    # Full-throttle excess power, sustainable level turns and ceiling.
    perf=[]
    for altitude in cfg['report']['performance_altitudes_ft']:
        for kt in speeds:
            row=dict(altitude_ft=altitude,speed_kt=kt)
            try:
                V=kt*KNOT;pr=sim.prop.evaluate(V,altitude*FT,1.)
                a=sim.aero.trim(V,altitude*FT,W,cg,thrust_N=pr['thrust_N'],compute_trim_drag=False)
                margin=pr['thrust_N']*math.cos(math.radians(a['alpha_body_deg']))-a['drag_N']
                row.update(status='trimmed',excess_force_N=margin,climb_rate_ft_min=margin*V/W/FT*60,
                    power_required_W=a['drag_N']*V,thrust_available_N=pr['thrust_N'],drag_N=a['drag_N'])
            except (ValueError,RuntimeError) as exc:row.update(status='invalid',error=str(exc))
            perf.append(row)
    maximum_speed=None
    sea=[v for v in perf if v['altitude_ft']==0]
    for a,b in zip(sea,sea[1:]):
        if a['status']==b['status']=='trimmed' and a['excess_force_N']>=0>b['excess_force_N']:
            maximum_speed=a['speed_kt']+(b['speed_kt']-a['speed_kt'])*a['excess_force_N']/(a['excess_force_N']-b['excess_force_N'])
    csvfile('performance',perf)
    altitude_best=[dict(altitude_ft=alt,max_roc=max([v['climb_rate_ft_min'] for v in perf if v['altitude_ft']==alt and v['status']=='trimmed'],default=float('nan'))) for alt in cfg['report']['performance_altitudes_ft']]
    threshold=cfg['report']['service_ceiling_roc_ft_min'];ceiling=None
    for a,b in zip(altitude_best,altitude_best[1:]):
        if a['max_roc']>=threshold>=b['max_roc']:
            ceiling=a['altitude_ft']+(b['altitude_ft']-a['altitude_ft'])*(a['max_roc']-threshold)/(a['max_roc']-b['max_roc']);break
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for alt in cfg['report']['performance_altitudes_ft'][:5]:
        rows=[v for v in perf if v['altitude_ft']==alt and v['status']=='trimmed'];axes[0].plot([v['speed_kt'] for v in rows],[v['climb_rate_ft_min'] for v in rows],label=f'{alt:g} ft')
    axes[0].set(xlabel='Airspeed [kt]',ylabel='Excess-power climb estimate [ft/min]');axes[0].legend();axes[0].grid()
    axes[1].plot([v['max_roc'] for v in altitude_best],[v['altitude_ft'] for v in altitude_best]);axes[1].axvline(threshold,color='r');axes[1].set(xlabel='Maximum sampled ROC [ft/min]',ylabel='Altitude [ft]');axes[1].grid();save(fig,'performance')
    clean_limit=sim.usable_clmax(W,cg,0.);clmax=clean_limit['CL_usable'];rho=atmosphere(0)['rho'];S=g['wing_area_m2']
    nlim=cfg['weights']['flight_limit_load_factor'];vne=cfg['design']['dash_speed_kt']*cfg['report']['maneuver_dive_speed_factor']
    vel=np.linspace(20,vne,180)*KNOT;nplus=np.minimum(.5*rho*vel**2*S*clmax/W,nlim)
    # Explicit preliminary negative CL and load-factor assumptions.
    clmin=cfg['report']['negative_CL_limit'];nminus=np.maximum(.5*rho*vel**2*S*clmin/W,-.4*nlim)
    fig,ax=plt.subplots(figsize=(8,5));ax.plot(vel/KNOT,nplus,label='Positive stall / limit');ax.plot(vel/KNOT,nminus,label='Assumed negative CL / -0.4 n_limit');ax.axvline(vne,color='k',ls='--',label='Assumed design dive speed');ax.set(xlabel='Sea-level equivalent airspeed [kt]',ylabel='Load factor',title='Preliminary maneuver V-n envelope (gust envelope not included)');ax.legend(fontsize=8);ax.grid();save(fig,'vn_envelope')
    turns=[]
    for kt in speeds:
        V=kt*KNOT;stall_n=.5*rho*V*V*S*clmax/W
        upper=min(nlim,stall_n);sustainable=float('nan')
        for n in (np.linspace(1,upper,18) if upper>=1 else []):
            try:
                pr=sim.prop.evaluate(V,0.,1.);a=sim.aero.trim(V,0.,n*W,cg,thrust_N=pr['thrust_N'],compute_trim_drag=False)
                if pr['thrust_N']*math.cos(math.radians(a['alpha_body_deg']))>=a['drag_N']:sustainable=float(n)
            except (ValueError,RuntimeError):continue
        radius=V*V/(G0*math.sqrt(sustainable**2-1)) if sustainable>1.001 else float('nan')
        turns.append(dict(speed_kt=kt,sustainable_n=sustainable,bank_deg=math.degrees(math.acos(1/sustainable)),radius_m=radius))
    csvfile('turn_performance',turns)
    fig,axes=plt.subplots(1,2,figsize=(10,4));axes[0].plot([v['speed_kt'] for v in turns],[v['bank_deg'] for v in turns]);axes[0].set(ylabel='Sustainable bank [deg]',xlabel='Airspeed [kt]');axes[1].plot([v['speed_kt'] for v in turns],[v['radius_m'] for v in turns]);axes[1].set(ylabel='Sustainable level turn radius [m]',xlabel='Airspeed [kt]');save(fig,'turn_performance')
    print('  Report: CG, landing gear, V-n and wing structure...',flush=True)
    gears=gear_metrics(p,g,cfg,loads);csvfile('landing_gear',gears)
    fig,ax=plt.subplots(figsize=(8,5));ax.scatter([v['x_cg_ft'] for v in gears],[100*v['nose_load_fraction'] for v in gears]);ax.axhspan(8,15,color='g',alpha=.15,label='Lecture guideline 8-15%');ax.set(xlabel='CG station [ft aft]',ylabel='Static nose load [%]');ax.legend();ax.grid();save(fig,'landing_gear')
    try:
        check_V=min(cfg['design']['dash_speed_kt']*KNOT,1.1*math.sqrt(2*W*nlim/(rho*S*clmax)))
        pr=sim.prop.evaluate(check_V,0.,1.)
        load_trim=sim.aero.trim(check_V,0.,nlim*W,cg,thrust_N=pr['thrust_N'],compute_trim_drag=False)
        wing_ratio=max(1.,load_trim['wing_lift_N']/(nlim*W))
        ratio_basis=f'Tail-trimmed limit-load case at {check_V/KNOT:.1f} kt; no beneficial tail unloading credited'
    except (ValueError,RuntimeError):
        wing_ratio=cfg['report']['fallback_wing_load_ratio'];ratio_basis='Assumed fallback because limit-load trim was unavailable'
    structure=wing_structure(p,g,cfg,W*wing_ratio)
    structure['wing_load_ratio']=wing_ratio;structure['wing_load_ratio_basis']=ratio_basis
    csvfile('wing_structure',[{k:structure[k][i] for k in ('y_m','load_N_m','shear_N','moment_Nm','cap_thickness_m','web_thickness_m','normal_stress_Pa','shear_stress_Pa')} for i in range(len(structure['y_m']))])
    fig,axes=plt.subplots(2,2,figsize=(11,7))
    for ax,key,label in zip(axes.flat,['moment_Nm','shear_N','cap_thickness_m','web_thickness_m'],['Ultimate bending [Nm]','Ultimate shear [N]','Cap thickness [m]','Web thickness [m]']):ax.plot(structure['y_m'],structure[key]);ax.set(xlabel='Semispan station [m]',ylabel=label);ax.grid()
    save(fig,'wing_structure')
    fig,axes=plt.subplots(1,2,figsize=(11,4));hbox=structure['depth_m'][0];wbox=structure['box_width_m'][0]
    axes[0].add_patch(plt.Rectangle((0,0),wbox,hbox,fill=False,lw=3))
    for xx in (0,wbox):
        for zz in (0,hbox):axes[0].plot([xx-.02,xx+.02],[zz,zz],lw=6,color='navy')
    axes[0].set(xlim=(-.1,wbox+.1),ylim=(-.05,hbox+.05),xlabel='Chordwise [m]',ylabel='Depth [m]',title='Two-spar box, four caps + webs + skins');axes[0].set_aspect('equal')
    span=g['wing_span_m']/2
    for location in cfg['report']['spar_locations_xc']:axes[1].plot([0,span],[location*g['wing_root_chord_ft']*FT,location*g['wing_tip_chord_ft']*FT],'b')
    for yy in np.arange(0,span,cfg['report']['rib_pitch_m']):axes[1].plot([yy,yy],[.2*g['wing_root_chord_ft']*FT,.65*g['wing_root_chord_ft']*FT],color='gray')
    axes[1].set(xlabel='Semispan [m]',ylabel='Chord station [m]',title='Preliminary spar/rib arrangement');save(fig,'wing_box_layout')
    fig,axes=plt.subplots(1,3,figsize=(13,4))
    for ax,study in zip(axes,['wing_area','aspect_ratio','airfoil']):
        rows=[v for v in trades if v['study']==study]
        ax.bar(range(len(rows)),[v.get('gross_weight_lbf',float('nan')) for v in rows],color=['steelblue' if v.get('feasible') else 'salmon' for v in rows]);ax.set_xticks(range(len(rows)),[v['label'] for v in rows],rotation=35,ha='right');ax.set(ylabel='Closed gross weight [lb]',title=study.replace('_',' '))
    fig.suptitle('Sequential one-variable trades: blue meets modeled constraints; red fails or is invalid');save(fig,'trade_studies')
    fig,ax=plt.subplots(figsize=(8,3))
    for name in cfg['report']['airfoils']:
        coords=naca4_coordinates(int(name[0])/100,int(name[2:])/100);ax.plot(coords[:,0],coords[:,1],label='NACA '+name)
    ax.set_aspect('equal');ax.legend();ax.set(title='Airfoil candidates (NeuralFoil data generated per geometry)',xlabel='x/c',ylabel='z/c');save(fig,'airfoils')
    pdf.close()
    import pprint
    selected_inputs='''# Selected plain-Python inputs. Geometry can also be opened in selected_design.csm.
# Copy assignments into Project2.py to freeze this result for further work.
'''
    for name,value in [('GEOMETRY_OVERRIDES',p),('DESIGN_INPUTS',cfg['design']),
                       ('WEIGHT_INPUTS',cfg['weights']),('PROPULSION_INPUTS',cfg['propulsion'])]:
        selected_inputs+=name+' = '+pprint.pformat(value,sort_dicts=False,width=100)+'\n\n'
    (output/'selected_inputs.py').write_text(selected_inputs)
    empirical_wing=next(c.weight_lbf for c in cl.weights.components if c.name=='wing')
    structure_summary={k:v for k,v in structure.items() if np.ndim(v)==0}
    summary=dict(demo_only=demo,objective=cfg['report']['objective'],selected=best['metrics'],
        baseline=baseline['metrics'],geometry=p,derived_geometry=g,configuration=cfg,
        closure=cl,structure=structure_summary,raymer_wing_weight_lbf=empirical_wing,
        structural_wing_weight_lbf=structure['mass_kg']*G0/LBF,service_ceiling_estimate_ft=ceiling,maximum_level_speed_estimate_kt=maximum_speed,
        turn_performance=turns,gear_metrics=gears,trades=trades)
    (output/'report_results.json').write_text(json.dumps(clean(summary),indent=2,allow_nan=False)+'\n')
    metrics=best['metrics'];lines=['# MAE 451 Project 2 — conceptual design analysis','',
        '**SYNTHETIC SOFTWARE CHECK — NOT AIRCRAFT RESULTS**' if demo else 'Model predictions for the selected conceptual design.',
        '',f"Objective: {cfg['report']['objective']}. Selection uses sequential one-variable trades, not a global optimum.",
        '',f"Selected geometry: S={p['wing_area']:.2f} ft²; AR={p['wing_AR']:.3f}; {airfoil_name(p)}; engine={cfg['propulsion']['rated_power_hp']:.1f} hp.",
        '',f"Modeled mission/runway/dash/fuel checks met: **{metrics['feasible']}**. Weight/fuel closure: **{cl.converged}**.",
        '', '| Metric | Prediction |','|---|---:|']
    for key,label in [('gross_weight_lbf','Gross weight [lb]'),('fuel_gal','Dispatch usable fuel [gal]'),('burn_gal','Mission fuel burned [gal]'),('range_nmi','Route [nmi]'),('takeoff_ft','Takeoff ground roll [ft]'),('landing_ft','Landing ground roll [ft]'),('dash_margin_N','Axial force margin at 175 kt [N]'),('confidence','Raw minimum section confidence')]:lines.append(f"| {label} | {format(metrics[key],'.2f') if isinstance(metrics.get(key),(int,float,np.number)) else 'unavailable'} |")
    lines+=['','## Requirement checks','','| Requirement | Modeled result | Pass |','|---|---:|---:|',
        f"| Four occupants including pilot | {len(cfg['design']['occupant_weights_lbf'])} | {len(cfg['design']['occupant_weights_lbf'])==4} |",
        f"| 500 nmi range | {metrics.get('range_nmi','unavailable')} nmi | {metrics.get('range',False)} |",
        f"| 175 kt dash | {metrics.get('dash_margin_N','unavailable')} N force margin | {metrics.get('dash',False)} |",
        f"| 1000 ft takeoff ground roll | {metrics.get('takeoff_ft','unavailable')} ft | {metrics.get('takeoff',False)} |",
        f"| 1000 ft landing ground roll | {metrics.get('landing_ft','unavailable')} ft | {metrics.get('landing',False)} |",
        '','## Methods and assumptions','',
        'Geometry is imported from ESP. Raymer general-aviation component weights feed coupled fuel/gross-weight closure. Every evaluated trade uses the same 2DOF mission model and nonlinear finite-wing coefficients from NeuralFoil-driven lifting-line tables. Tail trim is quasi-steady and uses the documented attached-flow approximation. The mission trim plot shows the tail counter-moment balancing wing, fuselage and thrust moments. The speed-sweep trim-drag increment uses a same-speed/same-normal-force reference with zero tail lift; it is not the total tail profile drag. Forces, fuel and CG change throughout the mission.',
        '',f"Four occupants: {cfg['design']['occupant_weights_lbf']} lb; baggage {cfg['weights']['baggage_lbf']} lb. ISA, sea-level departure/arrival, no wind. The 1,000-ft limits are **ground roll only**. Reserve: {cfg['mission']['reserve_time_min']:g} min, an added design assumption. Brake friction {cfg['mission']['braking_friction']:g}, brake delay {cfg['mission']['brake_delay_s']:g} s; flap settings {cfg['mission']['takeoff_flap_deg']:g}/{cfg['mission']['landing_flap_deg']:g} deg. No brake or drag constants were fitted to make the baseline pass.",
        '', 'The starting concept is a low-wing, four-seat, single-engine tricycle-gear configuration. Area, aspect ratio and airfoil alternatives are evaluated quantitatively in trade_studies.csv. Rejected/invalid candidates remain in that file. The selected aircraft minimizes closed gross weight among feasible candidates encountered; one-variable sequential trades do not establish the global optimum.',
        '', 'The stock PA-28-180 handbook top speed is about 132 kt, while the project asks for 175 kt. This is a Cherokee-like concept with provisional airfoil, generic propeller and preliminary component drag, not a calibrated reconstruction of that aircraft. In particular, the current high-speed prediction is optimistic relative to the stock aircraft and requires refinement. Do not present agreement of area/span/power as validation of the complete drag model.',
        '',f"Raw section confidence is {mission.confidence_min:.3f}; it is model support, not percent accuracy. It is advisory in this submission workflow, with confidence_by_context.csv preserving where the minimum occurs. Failed aerodynamic queries, mission failure and unmet range/runway/dash/fuel constraints remain failures.",
        '', 'Performance altitude curves use quasi-steady excess-power climb estimates. The final mission uses the 2DOF equations. Turn calculations require both lift/load-factor and full-throttle power support. The V-n diagram is a maneuver envelope with an assumed negative CL, negative load limit and dive-speed factor; it does not include a gust envelope. Invalid operating points are retained in CSV tables.',
        '',f"Maximum level speed, interpolated from the sampled sea-level excess-force curve: {maximum_speed if maximum_speed is not None else 'not bracketed'} kt.",
        '',f"Sampled service ceiling at {threshold:g} ft/min: {ceiling if ceiling is not None else 'not bracketed by valid altitude samples; inspect performance.csv'} ft. This is an interpolated preliminary estimate.",
        '', 'CG tables enumerate every seat combination at empty/full tank, dispatch fuel and the maximum fuel compatible with design gross weight. Combinations above design gross and without a pilot are shown but excluded from operational gear screening. No certified allowable CG limits or full neutral-point/stability envelope are claimed.',
        '', '## Structure and landing gear','',
        f"Wing structure: {cfg['report']['material']}; two spars at {cfg['report']['spar_locations_xc']} chord, four tapered caps, two webs, skins and ribs. Elliptic lift at ultimate load factor {structure['ultimate_load_factor']:.2f}, with wing/aircraft load ratio {wing_ratio:.3f} ({ratio_basis}); no beneficial wing/fuel inertia relief. Beam bending/shear and preliminary cap/web local-buckling screens determine thickness. Rib/attachment and secondary mass allowances are explicit inputs.",
        '',f"Proposed structural wing weight: {structure['mass_kg']*G0/LBF:.1f} lb; Raymer wing weight: {empirical_wing:.1f} lb. At or below empirical estimate: **{structure['mass_kg']*G0/LBF<=empirical_wing}**. Ultimate normal/shear margins: {structure['normal_margin']:.3f}/{structure['shear_margin']:.3f}; cap/web local-buckling margins: {structure['cap_buckling_margin']:.3f}/{structure['web_buckling_margin']:.3f}.",
        '',f"Ultimate elastic tip deflection: {structure['tip_deflection_ultimate_m']:.3f} m. This is a preliminary wing-box study, not a complete strength substantiation: torsion, skin-panel buckling, fatigue, joints, fuel-bay details, controls and aeroelasticity remain to be designed. The structure is not iterated back into Raymer closure; its weight comparison is reported separately.",
        '', 'Gear metrics use the actual loading combinations: forward tip-back margin, nose load fraction, overturn angle to the nose/main contact edge and lateral tip angle. Tail-strike clearance uses the explicitly assumed tail contact point in REPORT_INPUTS. Compare forward margin and touchdown clearance with the 15-degree lecture guidance, overturn angle with 55–65 degrees, and nose load with 8–15%. Unmet guidelines remain design limitations, not hidden passes. See landing_gear.csv.',
        '', '### Landing gear summary', '', '| Metric | Value |', '|---|---:|',
        f"| Minimum forward margin [deg] | {min(v['forward_margin_deg'] for v in gears):.2f} |",
        f"| Tail touchdown clearance [deg] | {gears[0]['touchdown_clearance_deg']:.2f} |",
        f"| Maximum overturn angle [deg] | {max(v['overturn_deg'] for v in gears):.2f} |",
        f"| Minimum lateral tip angle [deg] | {min(v['lateral_tip_angle_deg'] for v in gears):.2f} |",
        f"| Nose load fraction range | {min(v['nose_load_fraction'] for v in gears):.3f} to {max(v['nose_load_fraction'] for v in gears):.3f} |",
        '', '## Figures','']
    for name in plots:lines += [f'### {name.replace("_"," ").title()}',f'![{name}]({name}.png)','']
    lines+=['## Sources and submission notes','',
        'MAE 451 L03 geometry; L04 equations of motion and runway performance; L06 nonlinear finite-wing aerodynamics/drag; L12–13 propulsion; L14–15 weight closure/sizing; L16 trades; L19 stability; L20 landing gear; L21 structures. Raymer supplied general-aviation weight equations 15.46–15.59. Project 2 Instructions pp. 1–3 define the requirements and report coverage.',
        '', 'The figures PDF and tables are analysis artifacts for the written report. Review requirement failures, choose and explain the final concept in your own report, and use selected_design.csm for an ESP rendering if desired. The geometry figures here are schematic concept/arrangement drawings. The JSON is output only; edit inputs in Project2.py.',
        '', 'Useful next improvements: validate component drag/propeller performance, refine flap/stall data and flare guidance, move the gear if loading metrics require it, taper/reinforce the box efficiently, and close the empirical-versus-structural wing weight loop.']
    if not cfg['report']['run_trades']:lines.insert(4,'**Trades were disabled: enable run_trades for the required area/AR/airfoil study.**')
    (output/'REPORT.md').write_text('\n'.join(lines)+'\n')
    import html,base64
    pieces=['<!doctype html><meta charset="utf-8"><title>MAE 451 Project 2 analysis</title>',
        '<style>body{font:16px/1.5 Arial;max-width:1000px;margin:35px auto;color:#17212b}table{border-collapse:collapse;width:100%;margin:15px 0}td,th{border:1px solid #ccd3dc;padding:7px;text-align:left}img{max-width:100%}figure{margin:25px 0;break-inside:avoid}h1,h2,h3{color:#153752}p{margin:12px 0}@media print{body{margin:0}h2{break-after:avoid}}</style>']
    table_open=False
    for line in lines:
        if line.startswith('|'):
            if '---' in line:continue
            if not table_open:pieces.append('<table>');table_open=True
            pieces.append('<tr>'+''.join('<td>'+html.escape(cell.strip())+'</td>' for cell in line.strip('|').split('|'))+'</tr>');continue
        if table_open:pieces.append('</table>');table_open=False
        if not line:continue
        image_match=re.fullmatch(r'!\[(.*?)\]\((.*?)\)',line)
        if image_match:
            data=base64.b64encode((output/image_match[2]).read_bytes()).decode('ascii')
            pieces.append('<figure><img alt="'+html.escape(image_match[1],quote=True)+'" src="data:image/png;base64,'+data+'"></figure>');continue
        level=len(line)-len(line.lstrip('#'))
        text=html.escape(line[level:].strip() if level else line)
        text=re.sub(r'\*\*(.*?)\*\*',r'<strong>\1</strong>',text)
        pieces.append(f'<h{level}>{text}</h{level}>' if level else '<p>'+text+'</p>')
    if table_open:pieces.append('</table>')
    (output/'REPORT.html').write_text('\n'.join(pieces))
    print(f"\nREPORT COMPLETE: {output/'REPORT.html'}\nFigures: {output/'analysis_figures.pdf'}",flush=True)
    print(f"Selected: {p['wing_area']:.1f} ft2, AR {p['wing_AR']:.3f}, {airfoil_name(p)}, {cfg['propulsion']['rated_power_hp']:.1f} hp; modeled constraints met={metrics['feasible']}",flush=True)
    return summary
