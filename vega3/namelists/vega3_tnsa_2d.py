# =============================================================================
#  Smilei 2D - VEGA-3 (CLPU) interaction with a 7 µm Al target (TNSA)
#  Parameters from the draft "Hidden in the pulse..." and from
#  Ehret et al., Photonics 11, 459 (2024).
#
#  Run with vega3/executables/namelist.sh (from the Smilei repository folder):
#     vega3/executables/namelist.sh vega3_tnsa_2d -o "MODE='test'"                      no pre-plasma
#     vega3/executables/namelist.sh vega3_tnsa_2d -o "MODE='test'; PREPLASMA='fine-grid'" -s preplasma
#     vega3/executables/namelist.sh vega3_tnsa_2d -o "MODE='smoke'"                     only checks that it runs
#
#  Options (default in brackets):
#     MODE ('test')         'smoke' | 'test' | 'production' (resolution, box, particles)
#     A0 (from energy)      laser a0; by default computed from 28 % of the energy in the focus (~7.8)
#     POL ('p')             'p' or 's'
#     PREPLASMA (None)      MULTI-fs case in vega3/results/results-multifs (e.g. 'fine-grid'):
#                           reads handoff_profile.csv and t_handoff.txt from that folder
#     PEDESTAL (True)       with PREPLASMA: add the ps pedestal from data/contrast/profile_panel.csv
#     PEDESTAL_SCALE (1)    multiply the pedestal (contrast series)
#     ORDER (4)             interpolation order (2 = Smilei default, shows numerical heating)
#     BINOMIAL_PASSES (0), FRIEDMAN (0)   current / field filters (tested; not recommended)
#     T_AFTER (mode)        fs simulated after the peak
#     DIAG_SOURCE (True)    screens for the net charge leaving each face (EMP source)
#     DIAG_MATTER (True)    cycle-averaged fields, hot/cold currents, fast probe, tracked electrons
#
#  Everything marked [TO CONFIRM] is an assumption to be checked with the group.
# =============================================================================
import math, os
import numpy as np

g = globals().get
# vega3/ folder: namelist.sh passes it as VEGA3_DIR; fallback = results/results-smilei/<run>/../../..
VEGA3_DIR = g("VEGA3_DIR", os.path.abspath(os.path.join(os.getcwd(), "..", "..", "..")))

def _open(path):
    # The path may contain accents (e.g. "Técnica"); Smilei's Python may run with an
    # ASCII locale, so the file name is passed to the OS as UTF-8 bytes.
    return open(path.encode("utf-8", "surrogateescape"))

# -----------------------------------------------------------------------------
# 0. Constants and conversion to Smilei units
#    Length: c/ω   Time: 1/ω   Density: n_c   Energy: m_e c²
# -----------------------------------------------------------------------------
c_SI, e_SI, me_SI, eps0 = 299792458., 1.602176634e-19, 9.1093837e-31, 8.8541878128e-12
lambda0_um = 0.8
omega_SI   = 2*math.pi*c_SI/(lambda0_um*1e-6)
um   = 2*math.pi/lambda0_um        # 1 µm in units of c/ω
fs   = omega_SI*1e-15              # 1 fs in units of 1/ω
MeV  = 1/0.51099895                # 1 MeV in units of m_e c²
nc_cm3 = eps0*me_SI*omega_SI**2/e_SI**2*1e-6   # critical density [cm^-3] (~1.74e21)

# -----------------------------------------------------------------------------
# 1. Physical parameters of the experiment
# -----------------------------------------------------------------------------
E_total_J     = 24.2    # energy on target (draft)
frac_in_focus = 0.28    # energy fraction in the focal spot: 6.9/25 J in Ehret 2024 [TO CONFIRM for this campaign]
tau_fwhm_fs   = 30.     # FWHM duration in INTENSITY [TO CONFIRM duration on target]
spot_fwhm_um  = 12.     # focal spot FWHM in intensity
angle_deg     = 12.5    # target tilt (Ehret 2024: 12.5° vertical) [TO CONFIRM]
POL           = g("POL", "p")   # "p" or "s" [TO CONFIRM]
# If the target is tilted in the VERTICAL plane and the laser is polarized
# horizontally, the incidence is actually "s"-like. Worth running both.

thickness_um  = 7.0     # primary Al target
Z_Al          = 11.     # assumed initial Al ionization (pre-ionized)
H_layer_um    = 0.05    # contaminant layer (protons) on the rear face
L_preplasma_um = 0.0    # exponential pre-plasma scale length; 0 = sharp edge (use PREPLASMA instead)
Te_eV         = 100.    # initial electron temperature

# Pre-plasma computed with MULTI-fs (optional)
PREPLASMA      = g("PREPLASMA", None)
PEDESTAL       = bool(g("PEDESTAL", True))
PEDESTAL_SCALE = float(g("PEDESTAL_SCALE", 1.0))
HYDRO_PROFILE = None
if PREPLASMA:
    _case = PREPLASMA if os.path.isabs(PREPLASMA) else os.path.join(VEGA3_DIR, "results", "results-multifs", PREPLASMA)
    HYDRO_PROFILE = os.path.join(_case, "handoff_profile.csv")
    T_HANDOFF = float(_open(os.path.join(_case, "t_handoff.txt")).read())      # ps, relative to the peak
    PEDESTAL_FILE = os.path.join(VEGA3_DIR, "data", "contrast", "profile_panel.csv")

# Peak intensity and a0 (Gaussian beam in space and time, linear polarization)
w0_um   = spot_fwhm_um/math.sqrt(2*math.log(2))            # 1/e² radius in intensity
P_peak  = frac_in_focus*E_total_J/(tau_fwhm_fs*1e-15*math.sqrt(math.pi/(4*math.log(2))))
I_peak  = 2*P_peak/(math.pi*(w0_um*1e-4)**2)               # W/cm²
E_field = math.sqrt(2*I_peak*1e4/(c_SI*eps0))              # V/m
a0_calc = e_SI*E_field/(me_SI*omega_SI*c_SI)
a0      = float(g("A0", a0_calc))

# -----------------------------------------------------------------------------
# 2. Numerical parameters for each mode
# -----------------------------------------------------------------------------
MODE = g("MODE", "test")
modes = {
 #               cells/λ   Ly   front   rear    n_e    ppc  ppc  ppc   t after   patches
 #                         µm   vacuum  vacuum  /n_c   e-   Al   H+    peak fs
 "smoke":      dict(res=16,  Ly=24, vf=6,  vr=6,  ne=20,  pe=4,  pi=1, ph=4,  t=20,   np_=[8, 8]),
 "test":       dict(res=24,  Ly=40, vf=8,  vr=15, ne=40,  pe=9,  pi=4, ph=9,  t=250,  np_=[16, 16]),
 "production": dict(res=100, Ly=64, vf=15, vr=35, ne=100, pe=16, pi=9, ph=16, t=800,  np_=[64, 64]),
}
P = dict(modes[MODE])
# Numerical heating (finite-grid instability in dense plasma). Tests in smoke mode,
# 150 fs after the peak (energy balance error Ubal/Utot):
#   order 2: +29 % | order 4: within ±5 % | binomial (2 passes): -12 to -16 % (also damps
#   physical fields) | Friedman 0.1: diverges.  -> Default: order 4, no filters.
ORDER           = int(g("ORDER", 4))
BINOMIAL_PASSES = int(g("BINOMIAL_PASSES", 0))
FRIEDMAN        = float(g("FRIEDMAN", 0.0))
if "T_AFTER" in globals():
    P["t"] = float(T_AFTER)
if HYDRO_PROFILE:
    # Enlarge the front vacuum if the MULTI-fs pre-plasma does not fit (tilted target included)
    _xleft = float(np.loadtxt(_open(HYDRO_PROFILE), delimiter=",", skiprows=1, max_rows=1)[1])   # µm, < 0
    _vf_min = abs(_xleft) + 0.5*P["Ly"]*math.tan(math.radians(angle_deg)) + 2.0
    if _vf_min > P["vf"]:
        print("Front vacuum enlarged from %.1f to %.1f um to fit the pre-plasma" % (P["vf"], _vf_min))
        P["vf"] = _vf_min
# With position_initialization="regular", particles per cell must be a perfect square
# in 2D (1, 4, 9, 16, 25...).
# Note: solid Al with Z=11 would have n_e ~ 380 n_c. A reduced density (40-100 n_c) is
# used so that the skin depth is reasonably resolved. This changes the absorption:
# a usual compromise in 2D that has to be reported.

dx = lambda0_um/P["res"]*um            # cell size in c/ω
dt = 0.95*dx/math.sqrt(2.)             # 0.95 × CFL (2D, dx = dy)

def ncells(L, n_patches):              # number of cells, multiple of the number of patches
    n = int(math.ceil(L/dx))
    return int(math.ceil(n/n_patches))*n_patches

theta  = math.radians(angle_deg)
Lx_um  = P["vf"] + thickness_um/math.cos(theta) + P["vr"]
Nx, Ny = ncells(Lx_um*um, P["np_"][0]), ncells(P["Ly"]*um, P["np_"][1])
Lx, Ly = Nx*dx, Ny*dx

# Geometry: laser at normal incidence (x axis), target ROTATED by theta.
# (Injecting a 30 fs pulse at an angle from the boundary tilts the pulse front
#  artificially; rotating the target avoids it.)
xf, yc   = P["vf"]*um, Ly/2            # focal point = front surface of the target
nx_, ny_ = math.cos(theta), math.sin(theta)   # target normal
d    = thickness_um*um
dH   = max(H_layer_um*um, 2*dx)        # H layer of at least 2 cells
Lpre = L_preplasma_um*um

n_e_foil = float(P["ne"])
n_Al     = n_e_foil/Z_Al
n_H      = 0.5*n_e_foil                # density of the proton layer [assumption]

def xi(x, y):                          # coordinate along the target normal
    return (x - xf)*nx_ + (y - yc)*ny_

def target_shape(x, y):
    s = xi(x, y)
    inside = np.where((s >= 0) & (s <= d), 1.0, 0.0)
    if Lpre > 0:
        ramp = np.where((s < 0) & (s > -6*Lpre), np.exp(s/Lpre), 0.0)
        return inside + ramp
    return inside

def layer_shape(x, y):
    s = xi(x, y)
    return np.where((s > d) & (s <= d + dH), 1.0, 0.0)

def dens_Al(x, y):       return n_Al*target_shape(x, y)
def dens_H(x, y):        return n_H*layer_shape(x, y)
def dens_electron(x, y): return Z_Al*n_Al*target_shape(x, y) + n_H*layer_shape(x, y)

temp_e = [Te_eV/0.51099895e6]*3        # default temperatures and velocity
temp_i = [0.]*3
vel    = [0., 0., 0.]
charge_Al = Z_Al

if HYDRO_PROFILE:
    # Columns: x_um, x_left_um, x_right_um, n_e_cm3, Z, Te_eV, Ti_eV, rho, v_cms, n_Al_cm3
    H = np.loadtxt(_open(HYDRO_PROFILE), delimiter=",", skiprows=1)
    hx, hxl, hxr = H[:, 0], H[0, 1], H[-1, 2]          # cell centres and outer edges [µm]
    h_lne = np.log(H[:, 3]/nc_cm3)                     # log(n_e/n_c)
    hZ, hTe, hTi, hv = H[:, 4], H[:, 5], H[:, 6], H[:, 8]
    n_cap = float(P["ne"])                             # maximum density of the mode (solid capped)

    def _s(x, y): return xi(x, y)/um                   # distance from the initial surface [µm]
    def _inside(su): return (su >= hxl) & (su <= hxr)
    def _interp(su, v): return np.interp(su, hx, v)    # constant beyond the last cell centre

    def ne_hydro(x, y):
        su = _s(x, y)
        return np.where(_inside(su), np.minimum(np.exp(_interp(su, h_lne)), n_cap), 0.0)
    # Smilei gives integer charges to macro-particles: Z is rounded so that
    # n_e = Z*n_Al holds exactly (neutrality) for any number of particles.
    def charge_Al(x, y): return np.maximum(np.floor(_interp(_s(x, y), hZ) + 0.5), 1.0)
    d = hxr*um                                         # rear face from the hydro code

    def layer_shape(x, y):
        s_ = xi(x, y)
        return np.where((s_ > d) & (s_ <= d + dH), 1.0, 0.0)
    def dens_Al(x, y):       return ne_hydro(x, y)/charge_Al(x, y)
    def dens_H(x, y):        return n_H*layer_shape(x, y)
    def dens_electron(x, y): return ne_hydro(x, y) + n_H*layer_shape(x, y)
    def _T(v): return lambda x, y: np.maximum(_interp(_s(x, y), v), 1.0)/0.51099895e6
    temp_e, temp_i = [_T(hTe)]*3, [_T(hTi)]*3
    _vn = lambda x, y: _interp(_s(x, y), hv)/(c_SI*100)  # v [cm/s] -> units of c
    vel = [lambda x, y: _vn(x, y)*nx_, lambda x, y: _vn(x, y)*ny_, 0.]

# Pulse timing: the fwhm of tgaussian refers to the FIELD -> × sqrt(2)
fwhm_field = tau_fwhm_fs*math.sqrt(2.)*fs
t_center   = 2.0*fwhm_field
t_peak     = t_center + xf             # the peak reaches the target (c = 1)
envelope   = None                      # without hydro profile: tgaussian (defined after Main)

if HYDRO_PROFILE:
    # The simulation starts at the hand-off: the plasma is in the state computed by
    # MULTI-fs and the laser continues from there (pedestal + main pulse).
    t_h = T_HANDOFF*1000*fs                     # hand-off time (negative) [1/ω]
    t_peak = -t_h                               # the peak reaches the target at t = -t_h
    tau_I = tau_fwhm_fs*fs                      # intensity FWHM of the main pulse
    if PEDESTAL:
        B = np.loadtxt(_open(PEDESTAL_FILE), delimiter=",", skiprows=1)
        tb, lCb = B[:, 0]*1000*fs, B[:, 1] - 20.0   # [1/ω], log10 of the contrast
        far = np.abs(tb) >= 150*fs                  # the 70 fs pulse of the paper is replaced
        tb, lCb = tb[far], lCb[far]
    def envelope(t):
        tau = t_h + t + xf                      # time at the target of the light emitted at t
        C = math.exp(-4*math.log(2)*(tau/tau_I)**2)
        if PEDESTAL:
            C += PEDESTAL_SCALE*10**np.interp(tau, tb, lCb)
        ramp = math.sin(0.5*math.pi*min(t/(20*fs), 1.0))**2   # smooth 20 fs switch-on
        return math.sqrt(C)*ramp

T_sim = t_peak + P["t"]*fs

# -----------------------------------------------------------------------------
# 3. Smilei blocks
# -----------------------------------------------------------------------------
Main(
    geometry = "2Dcartesian",
    interpolation_order = ORDER,
    cell_length = [dx, dx],
    grid_length = [Lx, Ly],
    number_of_patches = P["np_"],
    timestep = dt,
    simulation_time = T_sim,
    EM_boundary_conditions = [["silver-muller"], ["silver-muller"]],
    solve_poisson = False,
    reference_angular_frequency_SI = omega_SI,
    print_every = 200,
)

LaserGaussian2D(
    box_side = "xmin",
    a0 = a0,
    omega = 1.,
    focus = [xf, yc],
    waist = w0_um*um,                  # radius where the FIELD drops to 1/e (= 1/e² in intensity)
    incidence_angle = 0.,
    polarization_phi = 0. if POL == "p" else math.pi/2,   # 0 = E in the incidence plane (p)
    ellipticity = 0.,
    time_envelope = envelope if HYDRO_PROFILE else
                    tgaussian(start=0., duration=2*t_center, fwhm=fwhm_field, center=t_center),
)

bc_part = [["remove"], ["remove"]]

Species(
    name = "electron",
    position_initialization = "regular",
    momentum_initialization = "maxwell-juettner",
    particles_per_cell = P["pe"],
    mass = 1.0, charge = -1.0,
    number_density = dens_electron,
    temperature = temp_e,
    mean_velocity = vel,
    boundary_conditions = bc_part,
)
Species(
    name = "aluminium",
    position_initialization = "regular",
    momentum_initialization = "maxwell-juettner" if HYDRO_PROFILE else "cold",
    particles_per_cell = P["pi"],
    mass = 26.9815*1822.888 - Z_Al,    # ion mass in m_e
    charge = charge_Al,
    number_density = dens_Al,
    temperature = temp_i,
    mean_velocity = vel,
    boundary_conditions = bc_part,
)
Species(
    name = "proton",
    position_initialization = "regular",
    momentum_initialization = "cold",
    particles_per_cell = P["ph"],
    mass = 1836.15267, charge = 1.0,
    number_density = dens_H,
    boundary_conditions = bc_part,
)

if BINOMIAL_PASSES > 0:
    CurrentFilter(model="binomial", passes=[BINOMIAL_PASSES])
if FRIEDMAN > 0:
    FieldFilter(model="Friedman", theta=FRIEDMAN)

LoadBalancing(initial_balance=True, every=150, cell_load=1., frozen_particle_load=0.1)
Vectorization(mode="adaptive")
if MODE == "production":
    Checkpoints(dump_minutes=240., exit_after_dump=False, keep_n_dumps=2)

# -----------------------------------------------------------------------------
# 4. Diagnostics
# -----------------------------------------------------------------------------
every_fs = lambda t_fs: max(1, int(t_fs*fs/dt))
f_diag = every_fs(20.)                 # output every ~20 fs
sub = 1 if MODE != "production" else 4 # subsampling of 2D fields in production

DiagScalar(every=20)

fields = ["Ex", "Ey", "Bz"] if POL == "p" else ["Ex", "Ey", "Ez", "Bx", "By"]
DiagFields(
    every = f_diag,
    fields = fields + ["Rho_electron", "Rho_proton", "Rho_aluminium"],
    subgrid = np.s_[::sub, ::sub],
)

# Sheath field along the target normal (from the front face to the rear)
L_probe = d + P["vr"]*um*0.9
DiagProbe(
    name = "normal",
    every = every_fs(5.),
    origin  = [xf - 2*um*nx_, yc - 2*um*ny_],
    corners = [[xf + L_probe*nx_, yc + L_probe*ny_]],
    number  = [int((L_probe + 2*um)/dx)],
    fields  = ["Ex", "Ey", "Rho_electron", "Rho_proton"],
)

# Energy spectra (in m_e c²)
DiagParticleBinning(name="spectrum_e", deposited_quantity="weight", every=f_diag,
    species=["electron"], axes=[["ekin", 0.01, 200., 300, "logscale"]])
DiagParticleBinning(name="spectrum_p", deposited_quantity="weight", every=f_diag,
    species=["proton"], axes=[["ekin", 0., 60*MeV, 300]])
DiagParticleBinning(name="spectrum_Al", deposited_quantity="weight", every=f_diag,
    species=["aluminium"], axes=[["ekin", 0., 200*MeV, 200]])

# Energy-angle distribution of electrons (angle from the x axis)
def angle(p):
    return np.arctan2(p.py, p.px)
DiagParticleBinning(name="e_angle_energy", deposited_quantity="weight", every=f_diag,
    species=["electron"],
    axes=[[angle, -math.pi, math.pi, 180], ["ekin", 0.1, 200., 100, "logscale"]])

# Screens: particles escaping (accumulated). Proxy for the charge leaving the target.
p_rear  = [xf + (d + 3*um)*nx_, yc + (d + 3*um)*ny_]
p_front = [xf - 3*um*nx_, yc - 3*um*ny_]
DiagScreen(name="escape_e_rear", shape="plane", point=p_rear, vector=[nx_, ny_],
    direction="forward", deposited_quantity="weight", species=["electron"],
    axes=[["ekin", 0.01, 200., 200, "logscale"]], every=f_diag)
DiagScreen(name="escape_p_rear", shape="plane", point=p_rear, vector=[nx_, ny_],
    direction="forward", deposited_quantity="weight", species=["proton"],
    axes=[["ekin", 0., 60*MeV, 300]], every=f_diag)
DiagScreen(name="escape_e_front", shape="plane", point=p_front, vector=[nx_, ny_],
    direction="backward", deposited_quantity="weight", species=["electron"],
    axes=[["ekin", 0.01, 200., 200, "logscale"]], every=f_diag)
# Totals without axes (accumulated number of electrons crossing each screen)
DiagScreen(name="total_e_rear", shape="plane", point=p_rear, vector=[nx_, ny_],
    direction="forward", deposited_quantity="weight", species=["electron"],
    axes=[], every=f_diag)
DiagScreen(name="total_e_front", shape="plane", point=p_front, vector=[nx_, ny_],
    direction="backward", deposited_quantity="weight", species=["electron"],
    axes=[], every=f_diag)

# --- EMP source: net charge leaving each face -----------------------------------
# Screens 3 µm from each surface that count separately the electrons going out and
# coming back, plus the direction of energetic electrons (> 0.5 MeV) leaving each face.
if g("DIAG_SOURCE", True):
    def _angle_to_normal(p):
        # Angle of the momentum from the target normal (0 = out of the rear face,
        # ±180° = towards the laser), in degrees.
        pn = p.px*nx_ + p.py*ny_
        pt = -p.px*ny_ + p.py*nx_
        return np.degrees(np.arctan2(pt, pn))
    _energetic = ["ekin", 0.5*MeV, 1e5, 1]             # a single bin: filter E > 0.5 MeV
    for _face, _point, _out, _back in [("rear", p_rear, "forward", "backward"),
                                       ("front", p_front, "backward", "forward")]:
        for _sense, _dir in [("out", _out), ("back", _back)]:
            DiagScreen(name="source_%s_%s" % (_face, _sense), shape="plane",
                       point=_point, vector=[nx_, ny_], direction=_dir,
                       deposited_quantity="weight", species=["electron"], axes=[], every=f_diag)
            DiagScreen(name="source_%s_%s_energy" % (_face, _sense), shape="plane",
                       point=_point, vector=[nx_, ny_], direction=_dir,
                       deposited_quantity="weight_ekin", species=["electron"], axes=[], every=f_diag)
        DiagScreen(name="source_%s_angle" % _face, shape="plane",
                   point=_point, vector=[nx_, ny_], direction=_out,
                   deposited_quantity="weight", species=["electron"],
                   axes=[[_angle_to_normal, -180., 180., 72], _energetic], every=f_diag)

# --- Inside the target: fields and charge motion ---------------------------------
if g("DIAG_MATTER", True):
    T_laser = 2*math.pi                            # one laser period in units of 1/ω
    n_avg = max(1, int(round(T_laser/dt)))         # steps per period

    # 1. Fields and currents averaged over one laser period: separates the
    #    quasi-static fields (sheath, return current) from the laser oscillation
    DiagFields(name="averaged", every=f_diag, time_average=n_avg,
               fields=["Ex", "Ey", "Bz", "Jx", "Jy", "Rho_electron", "Rho_aluminium", "Rho_proton"],
               subgrid=np.s_[::sub, ::sub])

    # 2-3. Currents of HOT and COLD electrons separately, and electron energy density
    threshold = 0.1*MeV                            # 100 keV separates "hot" from "cold"
    bin_step = 0.25*um                             # map resolution
    axes_xy = [["x", 0., Lx, int(Lx/bin_step)], ["y", 0., Ly, int(Ly/bin_step)]]
    for label, filt in [("hot", ["ekin", threshold, 1e5, 1]), ("cold", ["ekin", 0., threshold, 1])]:
        for comp in ["vx", "vy"]:
            DiagParticleBinning(name="j%s_%s" % (comp[1], label),
                                deposited_quantity="weight_charge_" + comp,
                                every=f_diag, time_average=n_avg, species=["electron"],
                                axes=axes_xy + [filt])
        DiagParticleBinning(name="n_%s" % label, deposited_quantity="weight",
                            every=f_diag, time_average=n_avg, species=["electron"],
                            axes=axes_xy + [filt])
    DiagParticleBinning(name="electron_energy", deposited_quantity="weight_ekin",
                        every=f_diag, time_average=n_avg, species=["electron"], axes=axes_xy)

    # 4. Fast probe along the normal around the peak (every 0.25 fs): laser field in
    #    the skin layer and sheath formation
    start = int((t_peak - 40*fs)/dt)
    stop  = int((t_peak + 150*fs)/dt)
    DiagProbe(name="normal_fast", every=[max(0, start), stop, every_fs(0.25)],
              origin=[xf - 2*um*nx_, yc - 2*um*ny_],
              corners=[[xf + (d + 5*um)*nx_, yc + (d + 5*um)*ny_]],
              number=[int((d + 7*um)/dx)],
              fields=["Ex", "Ey", "Ez", "Bz", "By", "Jx", "Jy", "Rho_electron"])

    # 5. Trajectories of a sample of electrons that start inside the target
    n_track = 4000
    area = d*2*w0_um*um                            # part of the target under the focus
    fraction = min(1., n_track/max(area/dx**2*P["pe"], 1.))
    def track_filter(p):
        if Main.iteration == 0:
            s   = (p.x - xf)*nx_ + (p.y - yc)*ny_          # along the normal
            eta = -(p.x - xf)*ny_ + (p.y - yc)*nx_         # along the surface
            inside = (s >= 0) & (s <= d) & (np.abs(eta) < w0_um*um)
            return inside & (np.random.rand(len(p.x)) < fraction)
        return p.id > 0                                    # keep following the chosen ones
    DiagTrackParticles(species="electron", every=every_fs(2.), filter=track_filter,
                       attributes=["x", "y", "px", "py", "pz", "w", "Ex", "Ey", "Bz"])

# Summary at start-up (goes to smilei.log; ASCII only to avoid encoding errors)
print("=" * 70)
print(" MODE=%s  POL=%s  a0=%.2f  (I_peak~%.2e W/cm2 with %d%% of the energy in the focus)"
      % (MODE, POL, a0, I_peak, round(100*frac_in_focus)))
print(" ORDER=%d  BINOMIAL_PASSES=%d  FRIEDMAN=%g  PREPLASMA=%s  PEDESTAL=%s x%g"
      % (ORDER, BINOMIAL_PASSES, FRIEDMAN, PREPLASMA, PEDESTAL and bool(HYDRO_PROFILE), PEDESTAL_SCALE))
print(" dx=%.1f nm  grid=%dx%d  box=%.1fx%.1f um"
      % (lambda0_um/P["res"]*1e3, Nx, Ny, Nx*dx/um, Ny*dx/um))
print(" target n_e=%g n_c (solid with Z=11 ~ 380 n_c)  T_sim=%.0f fs (peak at %.0f fs)  steps~%d"
      % (n_e_foil, T_sim/fs, t_peak/fs, int(T_sim/dt)))
print("=" * 70)