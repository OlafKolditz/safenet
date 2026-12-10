"""
OGS THM model of the GREAT cell sample with a static fracture - Scenario II, benchmarks THM3a (full
fracture, x in (-0.094, 0.094) m) and THM3b (half fracture, x in (0, 0.04) m), GREAT Cell Modelling
Specification v3 (09.12.2026). Derived from make_THM2_scII_prj_v3.py (THM2, same schedule, water,
inlet heat source and loads); additions for the fracture:

  Fracture as an equivalent continuum: a zone of width a = 1 mm along y = 0 (MaterialIDs 1,
  mesh make_great_cell_mesh_frac.py) with
  - mechanics: LinearElasticOrthotropic, normal stiffness E_n = k_n a and shear modulus G = k_t a
    (k_n = 100 / 200 GPa/m, k_t = 50 / 100 GPa/m for GW / GN, spec v3 Table 6), tangential modulus
    E_t = E_rock, Poisson ratios 0 in the x-y and y-z planes (normal compliance = 1/k_n per width a)
  - hydraulics: static aperture w = w_ini = 1e-6 m (spec v3 Table 6, "do not refit"), cubic law
    smeared over the zone: anisotropic permeability k_xx = k_m + (w/a)(w^2/12 - k_m), k_yy = k_m.
    An aperture that follows the normal strain (EmbeddedFracturePermeability) cannot be used: the
    THERMO_HYDRO_MECHANICS process of OGS 6.5.9 does not pass the strain to the permeability. Check
    after the run: effective normal stress on the fracture stays compressive (no hydraulic opening)
  - Biot coefficient 1 in the zone; porosity, thermal and solid properties of the rock
  No propagation (static fracture, spec v3: high G_c suppresses fracturing). No pressure condition at
  the fracture ends (spec v3). Injection at the centre node (0, 0), inside the fracture zone.

Original header (THM2):
OGS THM model (THERMO_HYDRO_MECHANICS, 2D plane strain) of the GREAT cell sample - Scenario II.
Version for the GREAT Cell Modelling Specification v3 (09.12.2026), Scenario II, Sections 5, 7.2, 8.2.

Changes for spec v3 (Sect. 1.3) with respect to the v2 comparison model (comparison/UFZ/simulation):
  - injection ramp 2000-2020 s (v2: 2000-2120 s); dt = 1 s for 2000-2020 s, 5 s for 2020-5600 s
  - mass rate Q_m = rho_in * Q2D with rho_in = 999.1 kg/m3 (IF97, 15 degC, 1 atm) = 8.326e-6 kg/s per m
  - inlet: energy-consistent thermal source term Q_T = Q_m c_w (T_in - T_w), c_w = 4189 J/(kg K)
    (Python nodal source term at the centre node, st_inlet_v3.py) instead of a fixed 15 degC
  - water from IAPWS-IF97 at p_ref = 9 MPa absolute (v2: 8.6 MPa): rho(T, p) = rho9(T) (1 + beta_p(T) p),
    c(T), mu(T) fitted at 9 MPa, 15...300 degC; beta_p from IF97 (v2: c_f = 0); lambda_f = 0.6
  - variable water properties also for the HM control (IF97 at all T, Table 6)

Derived from the v2 comparison model:
Derived from ../../THM_model_v2/make_THM_prj_v2.py; differences to model v2:
  - no rubber sheath (spec v2, Sect. 1.2/7.2): the mesh ring 0.097 < r <= 0.1 m (MaterialIDs 1) gets the
    rock properties (E, nu, Biot), i.e. rock up to R = 0.1 m; the mesh itself is unchanged
  - default case T0 = 300 degC only (spec v2); HM control (T0 = 15 degC) with --T0 15
  - full-field output at the snapshot times of spec Table 16: 2000, 2060, 3800, 5600 s

Original header (model v2):
Updated to the SAFENET-2 THM benchmark specification (Update-GREAT-THM.docx, Pan et al., 09.11.2026):
benchmark THM2 (intact disk, centre-point injection).

Changes with respect to version 1 (../THM_model/make_THM_prj.py):
  Table 2  matrix permeability k = 2.58e-19 m2 (Greywacke), 1e-19 m2 (Gneiss)   [v1: 1.409e-14]
           (E, nu, rho_s, porosity, Biot unchanged)
  Table 4  fluid compressibility c_f = 0                                         [v1: 4.4e-10 1/Pa]
           rho_f = 1000 kg/m3, mu = 1e-3 Pa s (constant for T0 <= 100 degC; variable for T0 = 300 degC)
  Table 6  solid lambda_s = 2.5 / 3.0 W/(m K), c_s = 850 / 800 J/(kg K),
           alpha_s = 8e-6 / 7e-6 1/K (Greywacke / Gneiss)                        [v1: bulk 2.8, 2700*790]
  Table 7  water lambda_f = 0.6, c_f = 4180 J/(kg K), beta_f = 0 (variable at 300 degC), T_in = 15 degC
  Table 8  load ramp 0-1800 s, hold 1800-2000 s, Q linear 0 -> Q0 over 2000-2120 s, Q0 until 5600 s;
           Q0 = 0.1 ml/min = 1.667e-9 m3/s, Q2D = Q0/B with B = 0.2 m           [v1: 1 l/min per m, 4000-4050 s]
           dt = 10 s (0-2000 s), 1 s (2000-2120 s), 5 s (2120-5600 s)
  Table 9  uniform T0 = 90 or 300 degC (T_ref = T0), adiabatic perimeter, p0 = 0 (gauge), p = 0 on the
           perimeter, 15 degC at the inlet only during inflow                    [v1: heating ramp 293->363 K at
                                                                                  the boundary, p0 = 1 MPa]
  Each THM run is paired with an isothermal HM control (T0 = T_in = 15 degC, same mesh/time steps/flow).

Case IDs: THM2-{GW|GN}-{load}-T{90|300}; HM control: HM2-{GW|GN}-{load}-T15

Usage: python make_THM3_scII_prj_v3.py --bench 3a|3b --rocks GW [GN] [--load A] [--T0 300 [15 ...]]  -> <case_id>.prj for both rocks
"""
import argparse

LOADS = {  # Table 3: PEE i & ia, i = 1..8 [MPa]
    "A": [10.0, 6.64, 4.46, 1.17, 1.0, 3.82, 7.80, 9.95],
    "E": [9.95, 10.0, 6.64, 4.46, 1.17, 1.0, 3.82, 7.80],
    "B": [7.80, 9.95, 10.0, 6.64, 4.46, 1.17, 1.0, 3.82],
    "F": [3.82, 7.80, 9.95, 10.0, 6.64, 4.46, 1.17, 1.0],
    "C": [1.0, 3.82, 7.80, 9.95, 10.0, 6.64, 4.46, 1.17],
}
# Table 2 + Table 6
ROCKS = {
    "GW": dict(name="greywacke", E=26.85e9, nu=0.27, rho=2650.0, phi=0.005, alpha=0.8, k=2.58e-19,
               lam_s=2.50, c_s=850.0, alpha_T=8.0e-6, kn=100e9, kt=50e9),
    "GN": dict(name="gneiss", E=83.9e9, nu=0.21, rho=2750.0, phi=0.001, alpha=0.6, k=1.0e-19,
               lam_s=3.00, c_s=800.0, alpha_T=7.0e-6, kn=200e9, kt=100e9),
}
A_FRAC = 1.0e-3               # width of the fracture zone [m]
W_INI = 1.0e-6                # initial fracture aperture [m] (spec v3 Table 6)
BIOT_FRAC = 1.0

# Table 4 / Table 7
WATER = dict(rho=1000.0, mu=1.0e-3, c=4180.0, lam=0.6)
T_IN_C = 15.0
B = 0.2                       # specimen thickness [m]
Q0 = 0.10e-6 / 60.0           # 0.1 ml/min [m3/s]
Q2D = Q0 / B                  # [m3/s per m]
T_RAMP_LOAD, T_INJ0, T_INJ1, T_END = 1800.0, 2000.0, 2020.0, 5600.0
RHO_IN = 999.1                # IF97, 15 degC, 0.101325 MPa [kg/m3]
C_IN = 4189.0                 # IF97, 15 degC, 0.101325 MPa [J/(kg K)]
P_REF = 9.0e6                 # absolute reference pressure [Pa], p_abs = p + P_REF

# IAPWS-IF97 water at p_abs = 9 MPa, 15...300 degC, fitted in x = T[degC]/100 (fit_if97.py)
RHO_POLY = [-0.7371328659, 6.1662026044, -22.5806877484, 45.3052105497, -72.738287051, 2.7933671589,
            1004.2518180744]                                                  # max err 0.02 %
CP_POLY = [12.9674241256, -143.4599212439, 661.3126116258, -1631.620816273, 2334.1971126122,
           -1948.1927950322, 991.3234396006, -263.4883541834, 4183.1856370917]  # max err 0.03 %
LNMU_POLY = [0.0070024274, -0.0841573623, 0.4142817398, -1.1447542048, 2.1148148029, -3.1112076121,
             -6.362297104]                                                    # ln(mu [Pa s]), max err 0.2 %
LNBP_POLY = [0.0150674946, -0.1304944109, 0.4820172092, -0.9622795991, 1.310697332, -0.7637881955,
             -21.4180729808]                                                  # ln(beta_p [1/Pa]), max err 0.3 %
X = "((temperature-273.15)/100)"


def poly(c, x=X):
    n = len(c) - 1
    return " + ".join(f"({v:.10g})*{x}^{n - i}" if n - i > 0 else f"({v:.10g})" for i, v in enumerate(c))


def dpoly(c, x=X):
    """d/dT of poly(c) (includes the 1/100 of x = (T - 273.15)/100)"""
    n = len(c) - 1
    return " + ".join(f"({(n - i) * v / 100:.10g})*{x}^{n - i - 1}" if n - i > 1 else f"({v / 100:.10g})"
                      for i, v in enumerate(c[:-1]))


def prop_const(name, v):
    return f"""                        <property>
                            <name>{name}</name>
                            <type>Constant</type>
                            <value>{v:g}</value>
                        </property>"""


def prop_func(name, expr, dexpr, dpexpr="0"):
    return f"""                        <property>
                            <name>{name}</name>
                            <type>Function</type>
                            <value>
                                <expression>{expr}</expression>
                            </value>
                            <dvalue>
                                <variable_name>temperature</variable_name>
                                <expression>{dexpr}</expression>
                            </dvalue>
                            <dvalue>
                                <variable_name>liquid_phase_pressure</variable_name>
                                <expression>{dpexpr}</expression>
                            </dvalue>
                        </property>"""


def liquid(variable):
    w = WATER
    if not variable:
        return "\n".join([prop_const("density", w["rho"]), prop_const("viscosity", w["mu"]),
                          prop_const("specific_heat_capacity", w["c"]),
                          prop_const("thermal_conductivity", w["lam"]),
                          prop_const("thermal_expansivity", 0.0)])
    # rho(T, p) = rho9(T) * (1 + beta_p(T) * p), p gauge [Pa]
    r9, dr9 = f"({poly(RHO_POLY)})", f"({dpoly(RHO_POLY)})"
    bp, dbp = f"exp({poly(LNBP_POLY)})", f"exp({poly(LNBP_POLY)})*({dpoly(LNBP_POLY)})"
    p = "liquid_phase_pressure"
    rho = f"{r9}*(1 + {bp}*{p})"
    drho_dT = f"{dr9}*(1 + {bp}*{p}) + {r9}*{dbp}*{p}"
    drho_dp = f"{r9}*{bp}"
    mu = f"exp({poly(LNMU_POLY)})"
    dmu = f"{mu}*({dpoly(LNMU_POLY)})"
    return "\n".join([
        prop_func("density", rho, drho_dT, drho_dp),
        prop_func("viscosity", mu, dmu),
        prop_func("specific_heat_capacity", poly(CP_POLY), dpoly(CP_POLY)),
        prop_const("thermal_conductivity", w["lam"]),
        # volumetric thermal expansion beta_f = -1/rho9 drho9/dT at 9 MPa (derivative w.r.t. T neglected)
        prop_func("thermal_expansivity", f"-{dr9}/{r9}", "0"),
    ])


def permeability_xml(r, frac):
    if not frac:
        return f"""                <property>
                    <name>permeability</name>
                    <type>Constant</type>
                    <value>{r['k']:g}</value>
                </property>"""
    # static fracture: k = k_m I + (w/a)(w^2/12 - k_m)(I - n n), n = (0, 1), w = w_ini
    # (same tensor as EmbeddedFracturePermeability at w = w_ini; that property needs the strain, which the
    # THERMO_HYDRO_MECHANICS process of OGS 6.5.9 does not provide: "std::get: wrong index for variant")
    k_t = r["k"] + (W_INI / A_FRAC) * (W_INI**2 / 12.0 - r["k"])
    return f"""                <property>
                    <!-- static fracture, w = w_ini = {W_INI:g} m, cubic law over the zone width {A_FRAC:g} m:
                         k_xx = {k_t:.4g} m2 (along the fracture), k_yy = k_matrix -->
                    <name>permeability</name>
                    <type>Constant</type>
                    <value>{k_t:.6g} 0 0 {r['k']:g}</value>
                </property>"""


def medium(mid, r, biot, variable, frac=False):
    return f"""        <medium id="{mid}">
            <phases>
                <phase>
                    <type>AqueousLiquid</type>
                    <properties>
{liquid(variable)}
                    </properties>
                </phase>
                <phase>
                    <type>Solid</type>
                    <properties>
{prop_const("density", r['rho'])}
{prop_const("thermal_conductivity", r['lam_s'])}
{prop_const("specific_heat_capacity", r['c_s'])}
{prop_const("thermal_expansivity", r['alpha_T'])}
                    </properties>
                </phase>
            </phases>
            <properties>
{permeability_xml(r, frac)}
                <property>
                    <name>porosity</name>
                    <type>Constant</type>
                    <value>{r['phi']:g}</value>
                </property>
                <property>
                    <name>biot_coefficient</name>
                    <type>Constant</type>
                    <value>{biot:g}</value>
                </property>
                <property>
                    <name>thermal_conductivity</name>
                    <type>EffectiveThermalConductivityPorosityMixing</type>
                </property>
            </properties>
        </medium>"""


def case_id(rock, load, T0c, bench="3a"):
    return f"{'HM' if T0c == T_IN_C else 'THM'}{bench}-{rock}-{load}-T{T0c:g}"


def prj(rock, load, T0c, bench="3a"):
    r = ROCKS[rock]
    cid = case_id(rock, load, T0c, bench)
    variable = True  # spec v3: IF97 water at all temperatures, also for the HM control
    T0, T_in = T0c + 273.15, T_IN_C + 273.15
    pee = LOADS[load]
    dss = [(pee[i] + pee[(i + 1) % 8]) / 2 for i in range(8)]
    meshes = ["domain"] + [f"PEE_{i}" for i in range(1, 9)] + [f"DSS_{i}" for i in range(1, 9)] + \
             ["outer_boundary", "fix_bottom", "fix_left", "center", "probe_circle", "fracture_line"]
    mesh_xml = "\n".join(f"        <mesh>{m}.vtu</mesh>" for m in meshes)
    par, bc = [], []
    for kind, vals in (("PEE", pee), ("DSS", dss)):
        for i, v in enumerate(vals, 1):
            par.append(f"""        <parameter>
            <name>sigma_{kind}_{i}</name>
            <type>CurveScaled</type>
            <curve>load_ramp</curve>
            <parameter>sigma_{kind}_{i}_target</parameter>
        </parameter>
        <parameter>
            <name>sigma_{kind}_{i}_target</name>
            <type>Constant</type>
            <value>{v * 1e6:.6g}</value>
        </parameter>""")
            bc.append(f"""                <boundary_condition>
                    <mesh>{kind}_{i}</mesh>
                    <type>NormalTraction</type>
                    <parameter>sigma_{kind}_{i}</parameter>
                </boundary_condition>""")
    table = "\n".join(f"      PEE {i} & {i}a : {p:5.2f} MPa    DSS {i} & {i}a : {d:6.3f} MPa"
                      for i, (p, d) in enumerate(zip(pee, dss), 1))
    qm = Q2D * RHO_IN
    return f"""<?xml version="1.0" encoding="ISO-8859-1"?>
<!--
  GREAT cell THM benchmark, Scenario II of the GREAT Cell Modelling Specification v3 (09.12.2026)
  Case {cid}: {r['name']}, Load {load}, T0 = {T0c:g} degC, 2D plane strain (THERMO_HYDRO_MECHANICS)
  {'Isothermal HM control (T0 = T_in = 15 degC)' if T0c == T_IN_C else 'THM run, paired HM control: ' + case_id(rock, load, T_IN_C)}

  Mesh   : make_great_cell_mesh.py (quadratic triangles; T, p order 1, u order 2)
           make_great_cell_mesh_frac.py: MaterialIDs 0 rock (r <= 0.1 m, no sheath),
           MaterialIDs 1 fracture zone of width {A_FRAC:g} m along y = 0 (THM{bench})
  Fracture zone: orthotropic, E_n = k_n a = {r['kn'] * A_FRAC:g} Pa, G = k_t a = {r['kt'] * A_FRAC:g} Pa;
           static aperture w_ini = {W_INI:g} m, cubic law, k_xx along the fracture; Biot {BIOT_FRAC:g}
  Schedule (Table 8):
     0 - 1800 s : linear ramp of Load {load} (Table 3, DSS = mean of the neighbouring PEE)
{table}
  1800 - 2000 s : hold, Q = 0
  2000 - 2020 s : Q linear 0 -> Q0
  2020 - 5600 s : Q = Q0
     inlet (centre node): thermal source term Q_T = Q_m c_w (T_in - T_w), T_in = 15 degC,
     c_w = {C_IN:g} J/(kg K) (Eq. 4 of spec v3; st_inlet_v3.py)
     Q0 = 0.1 ml/min = {Q0:.4g} m3/s; Q2D = Q0/B = {Q2D:.4g} m3/s per m (B = {B} m)
     -> mass rate Q_m = 999.1 kg/m3 * Q2D = {qm:.4g} kg/s per m (equation_balance_type = mass)
  BC/IC (Table 9): T0 = {T0:.2f} K uniform (T_ref = T0), adiabatic perimeter;
     p0 = 0 (gauge, p_abs = p + 9 MPa), p = 0 on the perimeter; u = 0, zero initial stress
  Rock (Table 2/6): E = {r['E']/1e9:g} GPa, nu = {r['nu']}, Biot = {r['alpha']}, porosity = {r['phi']},
     rho_s = {r['rho']:g} kg/m3, k = {r['k']:g} m2, lambda_s = {r['lam_s']:g} W/(m K),
     c_s = {r['c_s']:g} J/(kg K), alpha_s = {r['alpha_T']:g} 1/K
  Water (Table 4/7): IAPWS-IF97 fits at 9 MPa: rho(T,p) = rho9(T)(1 + beta_p(T) p), mu(T), c(T), beta_f = -1/rho drho/dT,
     lambda_f = 0.6 W/(m K)
-->
<OpenGeoSysProject>
    <python_script>st_inlet_v3.py</python_script>
    <meshes>
{mesh_xml}
    </meshes>
    <processes>
        <process>
            <name>THM</name>
            <type>THERMO_HYDRO_MECHANICS</type>
            <integration_order>4</integration_order>
            <constitutive_relation id="0">
                <type>LinearElasticIsotropic</type>
                <youngs_modulus>E_rock</youngs_modulus>
                <poissons_ratio>nu_rock</poissons_ratio>
            </constitutive_relation>
            <constitutive_relation id="1">
                <!-- fracture zone: E_n = k_n a, G = k_t a, E_t = E_rock -->
                <type>LinearElasticOrthotropic</type>
                <youngs_moduli>E_frac</youngs_moduli>
                <shear_moduli>G_frac</shear_moduli>
                <poissons_ratios>nu_frac</poissons_ratios>
            </constitutive_relation>
            <process_variables>
                <temperature>temperature</temperature>
                <pressure>pressure</pressure>
                <displacement>displacement</displacement>
            </process_variables>
            <equation_balance_type>mass</equation_balance_type>
            <specific_body_force>0 0</specific_body_force>
            <secondary_variables>
                <secondary_variable internal_name="sigma" output_name="sigma"/>
                <secondary_variable internal_name="epsilon" output_name="epsilon"/>
                <secondary_variable internal_name="velocity" output_name="darcy_velocity"/>
            </secondary_variables>
        </process>
    </processes>
    <media>
{medium(0, r, r['alpha'], variable)}
{medium(1, r, BIOT_FRAC, variable, frac=True)}
    </media>
    <time_loop>
        <processes>
            <process ref="THM">
                <nonlinear_solver>basic_newton</nonlinear_solver>
                <convergence_criterion>
                    <type>PerComponentDeltaX</type>
                    <norm_type>NORM2</norm_type>
                    <abstols>1e-3 1e1 1e-8 1e-8</abstols>
                </convergence_criterion>
                <time_discretization>
                    <type>BackwardEuler</type>
                </time_discretization>
                <time_stepping>
                    <type>FixedTimeStepping</type>
                    <t_initial>0</t_initial>
                    <t_end>{T_END:g}</t_end>
                    <timesteps>
                        <!-- load ramp and hold 0 ... 2000 s -->
                        <pair>
                            <repeat>200</repeat>
                            <delta_t>10</delta_t>
                        </pair>
                        <!-- injection ramp 2000 ... 2020 s -->
                        <pair>
                            <repeat>20</repeat>
                            <delta_t>1</delta_t>
                        </pair>
                        <!-- constant injection 2020 ... 5600 s -->
                        <pair>
                            <repeat>716</repeat>
                            <delta_t>5</delta_t>
                        </pair>
                    </timesteps>
                </time_stepping>
            </process>
        </processes>
        <outputs>
            <output>
                <type>VTK</type>
                <prefix>{cid}_{{:meshname}}</prefix>
                <meshes>
                    <mesh>domain</mesh>
                </meshes>
                <timesteps>
                    <pair>
                        <repeat>1</repeat>
                        <each_steps>100000</each_steps>
                    </pair>
                </timesteps>
                <fixed_output_times>2000 2060 3800 5600</fixed_output_times>
                <variables>
                    <variable>temperature</variable>
                    <variable>pressure</variable>
                    <variable>displacement</variable>
                    <variable>sigma</variable>
                    <variable>epsilon</variable>
                    <variable>darcy_velocity</variable>
                </variables>
                <suffix>_ts_{{:timestep}}_t_{{:time}}</suffix>
            </output>
            <output>
                <type>VTK</type>
                <prefix>{cid}_{{:meshname}}</prefix>
                <meshes>
                    <mesh>center</mesh>
                    <mesh>probe_circle</mesh>
                    <mesh>fracture_line</mesh>
                </meshes>
                <timesteps>
                    <pair>
                        <repeat>1</repeat>
                        <each_steps>1</each_steps>
                    </pair>
                </timesteps>
                <variables>
                    <variable>temperature</variable>
                    <variable>pressure</variable>
                    <variable>displacement</variable>
                    <variable>sigma</variable>
                    <variable>epsilon</variable>
                </variables>
                <suffix>_ts_{{:timestep}}_t_{{:time}}</suffix>
            </output>
        </outputs>
    </time_loop>
    <parameters>
        <parameter>
            <name>E_rock</name>
            <type>Constant</type>
            <value>{r['E']:g}</value>
        </parameter>
        <parameter>
            <name>nu_rock</name>
            <type>Constant</type>
            <value>{r['nu']}</value>
        </parameter>
        <parameter>
            <!-- E_1 (x, along the fracture), E_2 (y, normal) = k_n a, E_3 (z) -->
            <name>E_frac</name>
            <type>Constant</type>
            <values>{r['E']:g} {r['kn'] * A_FRAC:g} {r['E']:g}</values>
        </parameter>
        <parameter>
            <!-- G_12 = k_t a, G_23 = k_t a, G_13 = E/(2(1+nu)) -->
            <name>G_frac</name>
            <type>Constant</type>
            <values>{r['kt'] * A_FRAC:g} {r['kt'] * A_FRAC:g} {r['E'] / (2 * (1 + r['nu'])):g}</values>
        </parameter>
        <parameter>
            <!-- nu_12, nu_23, nu_13 -->
            <name>nu_frac</name>
            <type>Constant</type>
            <values>0 0 {r['nu']}</values>
        </parameter>
        <parameter>
            <name>T0</name>
            <type>Constant</type>
            <value>{T0:.2f}</value>
        </parameter>
        <parameter>
            <name>u0</name>
            <type>Constant</type>
            <values>0 0</values>
        </parameter>
        <parameter>
            <name>zero</name>
            <type>Constant</type>
            <value>0</value>
        </parameter>
        <parameter>
            <name>T_inj</name>
            <type>Constant</type>
            <value>{T_in:.2f}</value>
        </parameter>
        <parameter>
            <name>Q_inj</name>
            <type>Function</type>
            <!-- spec v3 Sect. 7.2: Q_m = 999.1 * Q2D = {qm:.4g} kg/s per m; linear ramp 2000-2020 s -->
            <expression>(t &lt;= {T_INJ0:g}) ? 0 : ((t &lt; {T_INJ1:g}) ? {qm:.6g}*(t-{T_INJ0:g})/{T_INJ1 - T_INJ0:g} : {qm:.6g})</expression>
        </parameter>
{chr(10).join(par)}
    </parameters>
    <curves>
        <curve>
            <name>load_ramp</name>
            <coords>0 {T_RAMP_LOAD:g} {T_END:g}</coords>
            <values>0 1 1</values>
        </curve>
    </curves>
    <process_variables>
        <process_variable>
            <name>temperature</name>
            <components>1</components>
            <order>1</order>
            <initial_condition>T0</initial_condition>
            <!-- adiabatic outer perimeter (no BC); inlet: Q_T = Q_m(t) c_w (T_in - T_w) (spec v3, Eq. 4) -->
            <source_terms>
                <source_term>
                    <mesh>center</mesh>
                    <type>Python</type>
                    <source_term_object>inlet_heat</source_term_object>
                </source_term>
            </source_terms>
        </process_variable>
        <process_variable>
            <name>pressure</name>
            <components>1</components>
            <order>1</order>
            <initial_condition>zero</initial_condition>
            <boundary_conditions>
                <boundary_condition>
                    <mesh>outer_boundary</mesh>
                    <type>Dirichlet</type>
                    <parameter>zero</parameter>
                </boundary_condition>
            </boundary_conditions>
            <source_terms>
                <source_term>
                    <mesh>center</mesh>
                    <type>Nodal</type>
                    <parameter>Q_inj</parameter>
                </source_term>
            </source_terms>
        </process_variable>
        <process_variable>
            <name>displacement</name>
            <components>2</components>
            <order>2</order>
            <initial_condition>u0</initial_condition>
            <boundary_conditions>
                <boundary_condition>
                    <mesh>fix_bottom</mesh>
                    <type>Dirichlet</type>
                    <component>0</component>
                    <parameter>zero</parameter>
                </boundary_condition>
                <boundary_condition>
                    <mesh>fix_bottom</mesh>
                    <type>Dirichlet</type>
                    <component>1</component>
                    <parameter>zero</parameter>
                </boundary_condition>
                <boundary_condition>
                    <mesh>fix_left</mesh>
                    <type>Dirichlet</type>
                    <component>1</component>
                    <parameter>zero</parameter>
                </boundary_condition>
{chr(10).join(bc)}
            </boundary_conditions>
        </process_variable>
    </process_variables>
    <nonlinear_solvers>
        <nonlinear_solver>
            <name>basic_newton</name>
            <type>Newton</type>
            <max_iter>20</max_iter>
            <linear_solver>general_linear_solver</linear_solver>
        </nonlinear_solver>
    </nonlinear_solvers>
    <linear_solvers>
        <linear_solver>
            <name>general_linear_solver</name>
            <eigen>
                <solver_type>SparseLU</solver_type>
                <scaling>true</scaling>
            </eigen>
        </linear_solver>
    </linear_solvers>
</OpenGeoSysProject>
"""


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--load", default="A", choices=list(LOADS))
    ap.add_argument("--bench", default="3a", choices=["3a", "3b"])
    ap.add_argument("--rocks", nargs="+", default=["GW"], choices=list(ROCKS))
    ap.add_argument("--T0", type=float, nargs="+", default=[300.0], help="initial temperature(s) [degC]")
    a = ap.parse_args()
    for rock in a.rocks:
        for T0c in a.T0:
            fn = f"{case_id(rock, a.load, T0c, a.bench)}.prj"
            open(fn, "w").write(prj(rock, a.load, T0c, a.bench))
            print("wrote", fn)
