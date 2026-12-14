# =============================================================================
#  Smilei 2D: sensitivity of the VEGA-3 EMP source to the input values that do
#  NOT come from the draft (they come from other sources or are assumptions).
#
#  Baseline = converged configuration of Emil's report (VEGA3_paper_SMILEI_5,
#  Table 5): λ0/48, 36 ppc, CFL 0.95, 28×24 λ0 box, 20 n_c, mobile Al13+, 51 eV,
#  Vay pusher, 7 µm target at 12°, 14 λ0 wide, a0 = 14.7, p polarization, 30 fs.
#
#  Each run changes ONE option with respect to the baseline. Examples:
#     vega3/executables/namelist.sh vega3_sensitivity -s base
#     vega3/executables/namelist.sh vega3_sensitivity -o "A0=7.8" -s a0_7.8
#     vega3/executables/namelist.sh vega3_sensitivity -o "MODE='smoke'" -s smoke   (checks that it runs)
#
#  Options (baseline value in brackets). Source: [D] draft, [A] assumption/other source
#     A0 (14.7)  POL ('p')  WIDTH_UM (11.2)  LY_UM (19.2)  T_AFTER (70 fs after the peak)
#     Z (13)  H_LAYER_NM (0)  TE_EV (51)  NE (20)  ORDER (2)  SEED (Smilei's)
#     PREPLASMA (None): MULTI-fs case in vega3/results/results-multifs (e.g. 'fine-grid')
#     PEDESTAL (True): with PREPLASMA, add the ps pedestal from data/contrast/profile_panel.csv
#     MODE ('base'): 'base' or 'smoke' (coarse, only checks that it runs)
#     RESTART (None): folder of an interrupted run, to continue it
#     CHECKPOINT_MIN (30): minutes between checkpoints
# =============================================================================
import math, os
import numpy as np

g = globals().get
# vega3/ folder: namelist.sh passes it as VEGA3_DIR; fallback = results/<folder>/<run>/../../..
VEGA3_DIR = g("VEGA3_DIR", os.path.abspath(os.path.join(os.getcwd(), "..", "..", "..")))

def _open(path):
    # The path may contain accents (e.g. "Técnica"); Smilei's Python may run with an
    # ASCII locale, so the file name is passed to the OS as UTF-8 bytes.
    return open(path.encode("utf-8", "surrogateescape"))

# -----------------------------------------------------------------------------
# 0. Smilei units (length c/ω, time 1/ω, density n_c, energy m_e c²)
# -----------------------------------------------------------------------------
c_SI, e_SI, me_SI, eps0 = 299792458., 1.602176634e-19, 9.1093837e-31, 8.8541878128e-12
lambda0_um = 0.8
omega_SI   = 2*math.pi*c_SI/(lambda0_um*1e-6)
um   = 2*math.pi/lambda0_um        # 1 µm in c/ω
fs   = omega_SI*1e-15              # 1 fs in 1/ω
nc_cm3 = eps0*me_SI*omega_SI**2/e_SI**2*1e-6

# -----------------------------------------------------------------------------
# 1. Physics
# -----------------------------------------------------------------------------
tau_fwhm_fs  = 30.                          # [D] FWHM duration in intensity
spot_fwhm_um = 12.                          # [D] focal spot FWHM in intensity
angle_deg    = 12.                          # [D] incidence (Fig. 1 of the draft)
thickness_um = 7.0                          # [D]
A0         = float(g("A0", 14.7))           # [A] 14.7 = all the energy in the focus; 7.8 = 28 % (Ehret 2024)
POL        = g("POL", "p")                  # [A] polarization
WIDTH_UM   = float(g("WIDTH_UM", 14*0.8))   # [A] target width (14 λ0 = 11.2 µm)
Z_AL       = float(g("Z", 13.))             # [A] fixed Al ionization
H_LAYER_NM = float(g("H_LAYER_NM", 0.))     # [A] contaminant layer (protons) on the rear face
TE_EV      = float(g("TE_EV", 51.))         # [A] initial electron temperature (1e-4 m_e c²)
NE         = float(g("NE", 20.))            # [A] reduced electron density (real solid ~ 400 n_c)
PREPLASMA  = g("PREPLASMA", None)           # [A] MULTI-fs pre-plasma
PEDESTAL   = bool(g("PEDESTAL", True))      # [A] ps pedestal after the hand-off
HYDRO_PROFILE = None
if PREPLASMA:
    _case = PREPLASMA if os.path.isabs(PREPLASMA) else os.path.join(VEGA3_DIR, "results", "results-multifs", PREPLASMA)
    HYDRO_PROFILE = os.path.join(_case, "handoff_profile.csv")
    T_HANDOFF = float(_open(os.path.join(_case, "t_handoff.txt")).read())      # ps, relative to the peak
    PEDESTAL_FILE = os.path.join(VEGA3_DIR, "data", "contrast", "profile_panel.csv")

# -----------------------------------------------------------------------------
# 2. Numerics
# -----------------------------------------------------------------------------
MODE = g("MODE", "base")
modes = {   # cells/λ0, ppc, patches per axis
    "base":  dict(res=48, ppc=36, patches=16),
    "smoke": dict(res=12, ppc=4,  patches=4),      # only checks that it runs
}
P = modes[MODE]
ORDER   = int(g("ORDER", 2))                # interpolation: 2 = Emil (Smilei default); 4 = no grid heating
T_AFTER = float(g("T_AFTER", 70.))          # fs simulated after the peak (Emil: ~133 fs in total, peak at ~64 fs)
LY_UM   = float(g("LY_UM", 24*0.8))         # box height (Emil: 24 λ0)
vf_um   = 8.0                               # vacuum in front of the front face (Emil: x0 = 8 µm)
vr_um   = 7.2                               # vacuum behind (Emil: box of 28 λ0 = 22.4 µm)

dx = lambda0_um/P["res"]*um
dt = 0.95*dx/math.sqrt(2.)                  # CFL 0.95
theta = math.radians(angle_deg)
nx_, ny_ = math.cos(theta), math.sin(theta) # target normal
d  = thickness_um*um
W  = WIDTH_UM*um
dH = max(H_LAYER_NM*1e-3*um, 2*dx) if H_LAYER_NM > 0 else 0.
LY_UM = max(LY_UM, WIDTH_UM*math.cos(theta) + thickness_um*math.sin(theta) + 6.0)   # target fits with 3 µm per side

if HYDRO_PROFILE:   # the pre-plasma needs more vacuum in front
    _xleft = float(np.loadtxt(_open(HYDRO_PROFILE), delimiter=",", skiprows=1, max_rows=1)[1])
    vf_um = max(vf_um, abs(_xleft) + 0.5*WIDTH_UM*math.sin(theta) + 2.0)

def ncells(L):
    n = int(math.ceil(L/dx)); return int(math.ceil(n/P["patches"]))*P["patches"]
Lx_um = vf_um + thickness_um/math.cos(theta) + vr_um
Nx, Ny = ncells(Lx_um*um), ncells(LY_UM*um)
Lx, Ly = Nx*dx, Ny*dx
xf, yc = vf_um*um, Ly/2                     # centre of the front face = focus

def xi(x, y):  return (x - xf)*nx_ + (y - yc)*ny_      # along the normal
def eta(x, y): return -(x - xf)*ny_ + (y - yc)*nx_     # along the face

def target_shape(x, y):
    s, t = xi(x, y), eta(x, y)
    return np.where((s >= 0) & (s <= d) & (np.abs(t) <= W/2), 1.0, 0.0)
def layer_shape(x, y):
    s, t = xi(x, y), eta(x, y)
    return np.where((s > d) & (s <= d + dH) & (np.abs(t) <= W/2), 1.0, 0.0) if dH > 0 else 0.*x

n_H = NE   # electron density of the proton layer (n_e = n_H)
def dens_Al(x, y):       return NE/Z_AL*target_shape(x, y)
def dens_H(x, y):        return n_H*layer_shape(x, y)
def dens_electron(x, y): return NE*target_shape(x, y) + n_H*layer_shape(x, y)
charge_Al = Z_AL
temp_e = [TE_EV/0.51099895e6]*3
temp_i = [0.]*3
vel = [0., 0., 0.]

if HYDRO_PROFILE:
    # Columns: x_um, x_left_um, x_right_um, n_e_cm3, Z, Te_eV, Ti_eV, rho, v_cms, n_Al_cm3
    H = np.loadtxt(_open(HYDRO_PROFILE), delimiter=",", skiprows=1)
    hx, hxl, hxr = H[:, 0], H[0, 1], H[-1, 2]
    h_lne = np.log(H[:, 3]/nc_cm3)
    hZ, hTe, hTi, hv = H[:, 4], H[:, 5], H[:, 6], H[:, 8]
    def _s(x, y): return xi(x, y)/um
    def _side(x, y): return np.abs(eta(x, y)) <= W/2
    def _interp(su, v): return np.interp(su, hx, v)
    def ne_hydro(x, y):
        su = _s(x, y)
        ok = (su >= hxl) & (su <= hxr) & _side(x, y)
        return np.where(ok, np.minimum(np.exp(_interp(su, h_lne)), NE), 0.0)
    def charge_Al(x, y): return np.maximum(np.floor(_interp(_s(x, y), hZ) + 0.5), 1.0)
    d = hxr*um
    def layer_shape(x, y):
        s, t = xi(x, y), eta(x, y)
        return np.where((s > d) & (s <= d + dH) & (np.abs(t) <= W/2), 1.0, 0.0) if dH > 0 else 0.*x
    def dens_Al(x, y):       return ne_hydro(x, y)/charge_Al(x, y)
    def dens_electron(x, y): return ne_hydro(x, y) + n_H*layer_shape(x, y)
    def _T(v): return lambda x, y: np.maximum(_interp(_s(x, y), v), 1.0)/0.51099895e6
    temp_e, temp_i = [_T(hTe)]*3, [_T(hTi)]*3
    _vn = lambda x, y: _interp(_s(x, y), hv)/(c_SI*100)
    vel = [lambda x, y: _vn(x, y)*nx_, lambda x, y: _vn(x, y)*ny_, 0.]

# -----------------------------------------------------------------------------
# 3. Laser: normal incidence on the rotated target (avoids tilting the pulse front)
#    tgaussian acts on the FIELD: FWHM_E = √2 · FWHM_I
# -----------------------------------------------------------------------------
w0_um = spot_fwhm_um/math.sqrt(2*math.log(2))     # waist (1/e² in intensity)
fwhm_field = tau_fwhm_fs*math.sqrt(2.)*fs
t_center = 1.5*fwhm_field                         # the field starts at 0.2 % of its maximum
t_peak = t_center + xf                            # the peak reaches the front face
envelope = None
if HYDRO_PROFILE:
    t_h = T_HANDOFF*1000*fs
    t_peak = -t_h
    tau_I = tau_fwhm_fs*fs
    if PEDESTAL:
        B = np.loadtxt(_open(PEDESTAL_FILE), delimiter=",", skiprows=1)
        tb, lCb = B[:, 0]*1000*fs, B[:, 1] - 20.0
        far = np.abs(tb) >= 150*fs
        tb, lCb = tb[far], lCb[far]
    def envelope(t):
        tau = t_h + t + xf
        C = math.exp(-4*math.log(2)*(tau/tau_I)**2)
        if PEDESTAL:
            C += 10**np.interp(tau, tb, lCb)
        return math.sqrt(C)*math.sin(0.5*math.pi*min(t/(20*fs), 1.0))**2
T_sim = t_peak + T_AFTER*fs
SEED = g("SEED", None)                      # random seed (initial thermal velocities)
extra_main = {} if SEED is None else {"random_seed": int(SEED)}

Main(
    geometry = "2Dcartesian",
    interpolation_order = ORDER,
    cell_length = [dx, dx],
    grid_length = [Lx, Ly],
    number_of_patches = [P["patches"], P["patches"]],
    timestep = dt,
    simulation_time = T_sim,
    EM_boundary_conditions = [["silver-muller"], ["silver-muller"]],
    solve_poisson = False,
    reference_angular_frequency_SI = omega_SI,
    print_every = 200,
    **extra_main
)

LaserGaussian2D(
    box_side = "xmin",
    a0 = A0,
    omega = 1.,
    focus = [xf, yc],
    waist = w0_um*um,
    incidence_angle = 0.,
    polarization_phi = 0. if POL == "p" else math.pi/2,
    ellipticity = 0.,
    time_envelope = envelope if HYDRO_PROFILE else
                    tgaussian(start=0., duration=2*t_center, fwhm=fwhm_field, center=t_center),
)

# -----------------------------------------------------------------------------
# 4. Species. "regular" with the same ppc puts electrons and ions at the same
#    positions: ρ(t=0) = 0 exactly (equivalent to position_initialization="electrons").
# -----------------------------------------------------------------------------
bc = [["remove"], ["remove"]]
Species(name="electron", position_initialization="regular",
        momentum_initialization="maxwell-juettner", particles_per_cell=P["ppc"],
        mass=1.0, charge=-1.0, number_density=dens_electron,
        temperature=temp_e, mean_velocity=vel, pusher="vay", boundary_conditions=bc)
Species(name="aluminium", position_initialization="regular",
        momentum_initialization="maxwell-juettner" if HYDRO_PROFILE else "cold",
        particles_per_cell=P["ppc"], mass=26.9815*1822.888 - Z_AL, charge=charge_Al,
        number_density=dens_Al, temperature=temp_i, mean_velocity=vel,
        pusher="vay", boundary_conditions=bc)
if H_LAYER_NM > 0:
    Species(name="proton", position_initialization="regular", momentum_initialization="cold",
            particles_per_cell=P["ppc"], mass=1836.15267, charge=1.0,
            number_density=dens_H, pusher="vay", boundary_conditions=bc)

LoadBalancing(initial_balance=True, every=150, cell_load=1., frozen_particle_load=0.1)
Vectorization(mode="adaptive")

# Checkpoints: if the run is interrupted, it can be continued from the last one
RESTART = g("RESTART", None)
Checkpoints(dump_minutes=float(g("CHECKPOINT_MIN", 30.)), dump_step=int(g("CHECKPOINT_STEP", 0)),
            exit_after_dump=bool(g("EXIT_AFTER_DUMP", False)),   # True only to test the continuation
            keep_n_dumps=1, restart_dir=RESTART)

# -----------------------------------------------------------------------------
# 5. Diagnostics (used by the metrics script)
# -----------------------------------------------------------------------------
every_fs = lambda t_fs: max(1, int(round(t_fs*fs/dt)))
DiagScalar(every=every_fs(1.))

# Total charge density every 10 fs: net charge of the target
DiagFields(name="charge", every=every_fs(10.), fields=["Rho"])

# Field along the normal, through the centre of the target (rear sheath)
L_n = d + 0.9*vr_um*um
DiagProbe(name="normal", every=every_fs(1.),
          origin=[xf - 2*um*nx_, yc - 2*um*ny_], corners=[[xf + L_n*nx_, yc + L_n*ny_]],
          number=[int((L_n + 2*um)/dx)], fields=["Ex", "Ey"])

# Point probe at 45°: (x0 - 5λ0, y0 + 5λ0) as in Emil's report
DiagProbe(name="probe45", every=1, origin=[xf - 4*um, yc + 4*um],
          fields=["Ex", "Ey", "Ez", "Bx", "By", "Bz"])

# Electron spectrum (for the temperature of the tail)
DiagParticleBinning(name="spectrum_e", deposited_quantity="weight", every=every_fs(10.),
                    species=["electron"], axes=[["ekin", 0.01, 200., 200, "logscale"]])

# Electrons crossing planes 3 µm from each face (accumulated, with sign)
p_rear  = [xf + (d + 3*um)*nx_, yc + (d + 3*um)*ny_]
p_front = [xf - 3*um*nx_, yc - 3*um*ny_]
DiagScreen(name="e_rear", shape="plane", point=p_rear, vector=[nx_, ny_], direction="canceling",
           deposited_quantity="weight", species=["electron"], axes=[], every=every_fs(1.))
DiagScreen(name="e_front", shape="plane", point=p_front, vector=[-nx_, -ny_], direction="canceling",
           deposited_quantity="weight", species=["electron"], axes=[], every=every_fs(1.))

print("=" * 70)
print(" MODE=%s ORDER=%d A0=%.2f POL=%s WIDTH=%.1f um Z=%g NE=%g TE=%g eV H_LAYER=%g nm"
      % (MODE, ORDER, A0, POL, WIDTH_UM, Z_AL, NE, TE_EV, H_LAYER_NM))
print(" preplasma=%s  dx=%.1f nm  grid=%dx%d  box=%.1fx%.1f um  T_sim=%.0f fs (peak at %.0f fs)"
      % (PREPLASMA, lambda0_um/P["res"]*1e3, Nx, Ny, Lx/um, Ly/um, T_sim/fs, t_peak/fs))
print("=" * 70)