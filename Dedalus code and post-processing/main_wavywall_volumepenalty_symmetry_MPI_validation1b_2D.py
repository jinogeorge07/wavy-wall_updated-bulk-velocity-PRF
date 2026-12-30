'''
Author: Jino George. Group of Dr. Chang Liu
Date : Jan 28 2026
'''
import numpy as np
import dedalus.public as d3
import logging
import matplotlib.pyplot as plt
from mpi4py import MPI
from scipy.special import erf
from scipy.optimize import minimize_scalar
import matplotlib.colors as mcolors
from scipy.interpolate import CubicSpline
import time
logger = logging.getLogger(__name__)

#### Parameters ###
#epsilon = 1*0.12 # 0.125
epsilon = 0.25 # 0.125
#Lx, Ly, Lz = (0.6*np.pi, 2.0, 0.18*np.pi)
#Lx, Ly, Lz = (0.6*np.pi, 2.0 + 2*epsilon, 0.18*np.pi)# Validation Case Kim Joo Choo paper Lx ~ 3.0
Lx, Ly, Lz = (2.4, 2.0 + 1.1*2*epsilon, 0.05*np.pi)# Validation Case Kim Joo Choo paper Lx ~ 3.0
#Lx, Ly, Lz = (3.0, 2.0 + 2*epsilon, 0.05*np.pi)# Validation Case Kim Joo Choo paper Lx ~ 3.0

# For validation against Choo's paper, R = 20,40,60 and 80 will be simulated in DNS. 
Re = 500
#mask_option = "opt_erf_new" 
mask_option = "opt_erf_peclet" 

#distance_fn = "optimum"
distance_fn = "flexible"

#Retau = 180 # = u_tau*H/nu
dtype = np.float64
stop_sim_time = 10
#timestepper = d3.RK22
timestepper = d3.RK443 # RK443
#timestepper = d3.SBDF4 # RK443
max_timestep = 0.01  # 0.01 to .01/2 to 0.005/2
##max_timestep = 0.0075  # Re 1500
#max_timestep = 0.75*0.001  # For Re 2500

# Create bases and domain
##nx, ny = 416, 608 ## For Re = 235, 500 
nx, ny = 608, 672 ## Re = 500
#nx, ny = 448, 672 ## Re = 1500
##nx, ny = 640, 768 ## Re 1000
##nx, ny = 780, 1024 ## Re 2000
##nx, ny = 864, 1152 ## Re 1500

##nx, ny = 1024, 1536 ## Re 1500
##nx, ny = 1120, 1920 ## Re 3000
##nx, ny = 1120, 2064 ## Re 2500, 3000


### --------------------------- Interface Properties ----------------------------------- 
c = 1.0
alpha = 1.00
mask_const = Re**alpha/c   # mask const is the damping time scale^-1 . this has to be less than the damping length scale gamma
### -----------------------------xxxxxxxxxxxxxxxxxxxx-----------------------------------
### -----------------------------xxxxxxxxxxxxxxxxxxxx-----------------------------------
## Restart or not
restart=0
#checkpoint_path='/mnt/c/Users/jinog/Documents/dedalus/channelflow/snapshots_channel/snapshots_channel_s1/snapshots_channel_s1.h5'
checkpoint_path='/mnt/e/dedalus/Wavy Wall/flexible signed distance function/opt_erf_peclet/dedalus_local_Re100_nek5000_hill_1a/snapshots_channel/snapshots_channel_s1'

#E:\dedalus\Wavy Wall\flexible signed distance function\opt_erf_peclet\dedalus_local_Re100_nek5000_hill_1a
load_time= 99

coords = d3.CartesianCoordinates('x', 'y')
dist = d3.Distributor(coords, dtype=np.float64)
#max_nodes = nz*nx*ny  # Max number of nodes

# Creating basis for x, y, z dimensions
xbasis = d3.RealFourier(coords['x'], size=nx, bounds=(0, Lx), dealias=3/2)
ybasis = d3.Chebyshev(coords['y'], size=ny, bounds=(-Ly/2, Ly/2), dealias=3/2)

print(f"xbasis size = {xbasis.size}, ybasis size = {ybasis.size}")
print("Re = ", Re)

# Fields
p   = dist.Field(name='p',   bases=(xbasis, ybasis))
u   = dist.VectorField(coords, name='u', bases=(xbasis, ybasis))
tau_u1 = dist.VectorField(coords, name='tau_u1', bases=(xbasis))
tau_u2 = dist.VectorField(coords, name='tau_u2', bases=(xbasis))
tau_p = dist.Field(name='tau_p')

mask   = dist.Field(name='mask', bases=(xbasis, ybasis))
inv_k  = dist.Field(name='inv_k', bases=(xbasis, ybasis)) 

dPdx = dist.Field(name='dPdx')     # constant field
dPdx.change_scales(1)   # allocate grid

dPdx['g'] = -2/Re
print(dPdx['g'].shape)

#local grids
# Shapes are (nx_local, ny)
x, y = dist.local_grids(xbasis, ybasis)

# convert x, y and z into 1 dimension vectors 
x_flat = x.flatten()
y_flat = y.flatten()

#local_x = local_x.flatten()
#local_y = local_y.flatten()
#local_z = local_z.flatten()

# Access the left edge of the global domain from the bases
global_left_x = xbasis.bounds[0]
global_left_y = ybasis.bounds[0]

# Compute the global coordinates by adding the local grid values to the global left edge
global_x = x + global_left_x
global_y = y + global_left_y

#print("global_y ", global_y)
nx_global = xbasis.shape[0] # Global number of points or indices in the x-direction, not local
ny_global = ybasis.shape[0] # Global number of points or indices in the y-direction, not local

dy_val = (Ly)/ny_global
#mask_threshold = 6*0.5*dy_val  # Adjust as needed, change from 0.5dy to 6*0.5 * dy for the last case

if distance_fn == "const":
    mask_threshold = 6*0.5*dy_val  # Adjust as needed, change from 0.5dy to 6*0.5 * dy for the last case
    
elif distance_fn == "flexible":
    # After you define y_local = np.squeeze(y[0, :, 0])  # shape (ny_local,)
    
    dx = Lx/nx
    y_line = y[0, :]                    # shape (ny_local,)
    ny_loc = y_line.shape[0]

    if ny_loc >= 2:       
        dy_row = np.empty_like(y_line)
        dy_row[1:-1] = 0.5 * (y_line[2:] - y_line[:-2])
        dy_row[0]    = (y_line[1]   - y_line[0])
        dy_row[-1]   = (y_line[-1]  - y_line[-2])
        local_max_dy = float(np.max(np.abs(dy_row)))
    else:
        # ny_local is 0 or 1 on this rank → no meaningful dy; contribute 0 to the global max
        local_max_dy = 0.0
    
    comm = MPI.COMM_WORLD
    #mask_threshold = 2.0 * local_max_dy    # use rank-0's local value to match old behavior
    #mask_threshold = MPI.COMM_WORLD.bcast(mask_threshold, root=0)
    global_max_dy = MPI.COMM_WORLD.allreduce(local_max_dy, op=MPI.MAX)
    mask_threshold = 2.0 * global_max_dy
    
    print("mask_threshold_flexible =", mask_threshold)
    
elif distance_fn == "optimum":
         # Compute damping length and optimal smoothing
    eta       = c*(1.0/Re)
    #gamma      = np.sqrt((1.0 / Re) * (1.0 / mask_const_ref))
    gamma      = np.sqrt((eta/ Re))
    # consider gamma = 0.01 for Re = 100 as a standard number ---> delta_star = 3.11346786*0.01
    delta_star = 3.11346786 * gamma    
    mask_threshold = 2.0 * delta_star      # scalar; auto-broadcasts over d_perp
    print("mask_threshold_optimum =", mask_threshold)
    #mask_threshold = 2.0 * (3.11346786*0.01)
    
##mask_threshold = 1/10*(8*0.5*dy)  # This comes out to 0.0078. The minimum grid spacing esp closer to the wall is 0.000272. so this covers 
## approximately 10 or 11 cells as part of the interface. this is much better than before where 100 cells were covered. the challenge lies
## in the fact that this will make stabilizing the code more difficult. 

# Constructing the global y range using the bounds and local values
global_y = np.linspace(global_left_y, global_left_y + Ly, ny_global)
print("nx_global = ", nx_global)
print("ny_global = ", ny_global)

print(global_left_x)
print(global_left_y)

ex, ey = coords.unit_vector_fields(dist)
lift_basis = ybasis.derivative_basis(1) # Chebyshev U basis
lift = lambda A: d3.Lift(A, lift_basis, -1) # Shortcut for multiplying by U_{N-1}(y)
grad_u = d3.grad(u) - ey*lift(tau_u1)
x_average = lambda A: d3.Average(A,'x')

### Computing  ∂u/∂x , ∂u/∂y , ∂v/∂x , ∂v/∂y ------------------------------------###
### -----------------------------------------------------------------------------###
dx = lambda A: d3.Differentiate(A, coords['x'])
dy = lambda A: d3.Differentiate(A, coords['y'])

dudx = dx(u@ex); dudy = dy(u@ex)
dvdx = dx(u@ey); dvdy = dy(u@ey)
omega = dvdx - dudy
avg_mass_flow_rate = d3.integ(u@ex)

### ---------------------- Geometry / distance fn -----------------------##
### -----------------------------------------------------------------------------### 

# compute y sin in streamwise direction
y0 = 1.0  #changed from 0.6 to 1.0 to 0.8 for validation

A1 = epsilon  # Amplitude for first wave
A2 = epsilon  # Amplitude for second wave (negative to flip direction) 

y_sin1 = -y0 - A1 * np.sin(2 * np.pi / Lx * x)  # First wave
y_sin2 =  y0 + A2 * np.sin(2 * np.pi / Lx * x)  # Second wave

# BUlk velocity, Area of fluid and flowrate computation 
Ubulk = 1.0
Area_fluid = 2*y0*Lx # wavy wall

Hbar = (Area_fluid/ Lx)
Q = float(Ubulk * Area_fluid)

# Define a function to compute the closest perpendicular distance to either wavy wall

def signed_distance_to_wavy_walls_sampled(x_pt, y_pt, y_base1, A1, y_base2, A2, Lx, nsample):
    s_vals = np.linspace(0, Lx, nsample)

    # Evaluate wall y-values
    y1_vals = y_base1 + A1 * np.sin(2 * np.pi * s_vals / Lx)  # bottom wall
    y2_vals = y_base2 + A2 * np.sin(2 * np.pi * s_vals / Lx)  # top wall

    # Distance squared to each wall
    dist2_1 = (x_pt - s_vals)**2 + (y_pt - y1_vals)**2
    dist2_2 = (x_pt - s_vals)**2 + (y_pt - y2_vals)**2

    min_dist1 = np.min(dist2_1)
    min_dist2 = np.min(dist2_2)

    d1 = np.sqrt(min_dist1)
    d2 = np.sqrt(min_dist2)

    # Get closest point on wall to determine sign
    s1_closest = s_vals[np.argmin(dist2_1)]
    s2_closest = s_vals[np.argmin(dist2_2)]

    y1_closest = y_base1 + A1 * np.sin(2 * np.pi * s1_closest / Lx)
    y2_closest = y_base2 + A2 * np.sin(2 * np.pi * s2_closest / Lx)


    if d1 < d2:
        sign = 1 if y_pt > y1_closest else -1  # you are above the bottom wall â†’ fluid
        return sign * d1
    else:
        sign = 1 if y_pt < y2_closest else -1  # you are below the top wall â†’ fluid
        return sign * d2    

## d_perp serial code 

print("x.shape:", x.shape)
print("y.shape:", y.shape)

## d_perp parallelized code 
y_local = np.squeeze(y[0, :])       # shape (ny_local,)

d_perp = np.zeros((len(y_local), nx))  # shape = (ny_local, nx)

for j in range(len(y_local)):
    for i in range(nx):
        x_pt = x[i]  # Only need x/y from mid-z plane
        y_pt = y_local[j]
        d_perp[j, i] = signed_distance_to_wavy_walls_sampled(x_pt, y_pt, -y0, -A1, y0, A2, Lx, nsample=6000)


print("Computed d_perp values successfully.")

#print(d_perp)

# Compute binary mask for symmetric wavy walls

# Define binary region identifiers (not normalized values)
solid_region = d_perp < -mask_threshold
fluid_region = d_perp > mask_threshold
interface_region = ~np.logical_or(solid_region, fluid_region)

# Optional visualization (triple mask values: 1 for solid, 0.5 for interface, 0 for fluid)
binary_mask = np.zeros_like(d_perp)
binary_mask[solid_region] = 1
binary_mask[interface_region] = 0.5
binary_mask[fluid_region] = 0

print("Binary mask computed successfully.")

comm = MPI.COMM_WORLD
rank = comm.rank

# --- Gather mask data on rank 0 ---
gathered_mask = comm.gather(binary_mask, root=0)

# These are in shape (nx_local, ny_local), so we transpose them
gathered_x = comm.gather(np.transpose(x[:, :]), root=0)  # shape (ny_local, nx)
gathered_y = comm.gather(np.transpose(y[:, :]), root=0)  # shape (ny_local, nx)

if rank == 0:
    full_mask = np.concatenate(gathered_mask, axis=0)
    full_y = np.concatenate(gathered_y, axis=0)
    full_x = gathered_x[0]
    full_x, full_y = np.meshgrid(full_x.flatten(), full_y.flatten())

    print("full_mask shape:", full_mask.shape)
    print("full_x shape:", full_x.shape)
    print("full_y shape:", full_y.shape)

    import matplotlib.pyplot as plt
    plt.figure(figsize=(8, 6))
    plt.pcolormesh(full_x, full_y, full_mask, shading='auto', cmap='gray_r')
    #plt.colorbar(label="Mask Value")
    
    cbar = plt.colorbar(label="Mask Value")
    cbar.set_label("Mask Value", fontsize=22)  
    cbar.ax.tick_params(labelsize=20)  # Increase tick label font size
    plt.xlabel("x",fontsize=24)
    plt.ylabel("y",fontsize=24)
    plt.xticks(fontsize=24)
    plt.yticks([-1, -0.5, 0, 0.5, 1], fontsize=24)
    #plt.title("Binary Mask for Symmetric Wavy Walls (MPI)")
    plt.tight_layout()
    plt.grid(False)
    plt.savefig("binary_mask_preview.png", dpi=150)
    print("Saved plot to binary_mask_preview.png")  

    try:
        print("Paused: Press Enter to continue...")
    except EOFError:
        pass  # Avoid crash if running without stdin (e.g. mpiexec with no terminal)


# Normalized Mask Computation
def normalized_mask1(d_perp, mask_threshold):
    """Compute mask with smooth transition using signed distance:
       - d_perp < -mask_threshold â†’ mask_const (solid)
       - |d_perp| < mask_threshold â†’ smooth transition
       - d_perp > mask_threshold â†’ 0 (fluid)
    """
    
    return 0.5 * (1 - erf(np.sqrt(np.pi) * d_perp / mask_threshold)) * mask_const


def normalized_mask1_shifted(d_perp, mask_threshold,mask_const):
    """
    H0→H1: shifted erf mask with zero displacement length (O(ε²) error).

      mask(d) = 0.5 [1 - erf(√π·(d + ℓ)/δ)]·mask_const
    with
      ℓ = δ/√π

    Inputs:
      d_perp         array of signed distances
      mask_threshold δ (half‑width of erf ramp)
      mask_const    penalty strength
    """
    #c = 0.9 
 
    steepness = 1.0
    # 1) compute displacement length ℓ = δ/√π
    shift = mask_threshold / np.sqrt(np.pi)
    # 2) shift the distance
    d_s = d_perp + shift
    # 3) standard erf mask
    return 0.5 * (1 - erf(steepness * np.sqrt(np.pi) * d_s / mask_threshold)) * mask_const

# No piecewise mask
def normalized_mask_optimized(d_perp,Re,mask_const,c):
    """
    H1 “optimal” erf mask with zero displacement length (O(ε^2) error):

      mask(d_perp) = ½ [1 − erf(√π · d_perp / δ*)] · mask_const

    where δ* = 3.11346786·ε, ε = √(1/Re).
    """
    
    # Compute damping length and optimal smoothing
    #c = 1.0
    #mask_const = Re/c
    eta       = c*(1.0/Re)
    #gamma      = np.sqrt((1.0 / Re) * (1.0 / mask_const_ref))
    gamma      = np.sqrt((eta/ Re))
    delta_star = 3.11346786 * gamma
    
    #testing fixed delta_star
    #delta_star = 3.80171928 * gamma; # adjusted value by Burns

    return 0.5 * (1 - erf(np.sqrt(np.pi) * d_perp / delta_star)) * mask_const

def normalized_mask_optimized2(d_perp, Re, mask_const, c):
    # --- grid floor (same as you have) ---
    j = np.arange(ny_global)
    y_cheb  = np.cos(np.pi * j / (ny_global - 1))
    Y2      = (Ly/2) * y_cheb
    dy_wall = abs(Y2[1] - Y2[0])
    dx_wall = Lx / nx
    h_wall  = min(dx_wall, dy_wall)
    k_cells = 6.0
    delta_floor = k_cells * h_wall

    # --- physics thickness (Burns) ---
    delta_opt = 3.11346786 * np.sqrt(c) / Re   # (eta = c/Re)

    print("h_wall = ",delta_floor)
    print("delta_opt = ", delta_opt)
    # --- NEW: low-Re shrink that fades out with Re ---
    # s(Re) ~ s_min at low Re; s(Re) -> 1 as Re increases
    s_min = 0.6      # shrink to 60% at low Re (tune 0.5–0.8)
    Re_t  = 40.0     # transition Reynolds number (tune)
    p     = 2.0      # sharpness (1–3)
    s = s_min + (1.0 - s_min) / (1.0 + (Re_t / Re)**p)

    if Re > 80:
        s = 1 + (1.0 - s_min) / (1.0 + (Re_t / Re)**p)
        
    # final half-width with your existing grid clamp
    delta_star = max(s * delta_opt, delta_floor)
    print("delta_star = ", delta_star)
    print("s = ",s)
    #input("enter here.. ")

    return 0.5 * (1 - erf(np.sqrt(np.pi) * d_perp / delta_star)) * mask_const


def normalized_mask_optimized3(d_perp, Re, mask_const, c):  
    """
    Returns: 0.5 * (1 - erf(sqrt(pi)*d_perp / delta_star)) * mask_const
    where delta_star = max( Burns, Pe-cap, grid-floor ).
    """

    # --- grid floor (your current estimate) ---
    j = np.arange(ny_global)
    y_cheb  = np.cos(np.pi * j / (ny_global - 1))
    Y2      = (Ly/2) * y_cheb
    dy_wall = abs(Y2[1] - Y2[0])
    dx_wall = Lx / nx
    h_wall  = min(dx_wall, dy_wall)
    k_cells = 60.0
    delta_floor = k_cells * h_wall

    print("h_wall = ", h_wall)
    print("dy_wall = ",dy_wall)
    print("dx_wall = ",dx_wall)
    # --- Burns / "optimal" (Brinkman layer) ---
    # eta = c/Re  ->  delta_opt = 3.113... * sqrt(c)/Re
    #delta_opt = 3.11346786 * (np.sqrt(c) / Re)
    delta_opt = 3.11346786 * np.sqrt(c/Re**(1+alpha))  # according to Hester et al.

    l_shift = delta_opt/np.sqrt(np.pi)
    # --- low-Re shrink (your original) ---
    s_min = 0.6
    Re_t  = 80.0
    p     = 2.0
    s_lo  = s_min + (1.0 - s_min) / (1.0 + (Re_t / Re)**p)

    # (optional) small high-Re nudge: preserve exact behavior <=80
    s = s_lo
    if Re > 45:
        #s = 1 + (1.0 - s_min) / (1.0 + (Re_t / Re)**p)
        s = 1

    delta_burns = s * delta_opt

    # --- choose the thickest (single uniform scalar) ---
    delta_star  = max(delta_burns, delta_floor)

    # --- debug prints (as you had) ---
    #print("delta_floor (k_cells*h_wall) =", delta_floor)
    
    print("delta_floor = ", delta_floor)
    print("delta_opt (Burns, no s)      =", delta_opt)
    print("delta_burns (s*delta_opt)    =", delta_burns)
    print("delta_star (max of three)    =", delta_star)
    print("s used                       =", s)
    
    # Optional: report achieved Pe_delta with the chosen delta_star
    # U_t_est = kappa/Hav; nu = 1/Re  -> Pe_delta = U_t*delta_star/nu = U_t*delta_star*Re
    #input("enter here.. ")

    return 0.5 * (1 - erf(np.sqrt(np.pi) * d_perp / delta_star)) * mask_const


def tanh_mask(d_perp, mask_threshold,steepness,c):
    """
    Smooth mask using tanh transition:
    - d_perp < -mask_threshold â†’ solid (mask = mask_const)
    - |d_perp| <= mask_threshold â†’ transition zone
    - d_perp > +mask_threshold â†’ fluid (mask = 0)
    
    'steepness' controls how sharp the interface is.
    """ 
    mask_const = Re/c
    return np.piecewise(
        d_perp,
        [d_perp <= -mask_threshold,
         np.abs(d_perp) <= mask_threshold,
         d_perp > mask_threshold],
        [lambda d: mask_const,
         lambda d: 0.5 * (1 - np.tanh(steepness * d / mask_threshold)) * mask_const,
         lambda d: 0]
    )


def normalized_mask_optimized_tanh(d_perp,Re,mask_const,c):
    """
    H1 “optimal” tanh mask with zero displacement length (O(ε²) error):

      mask(d_perp) = ½ [1 − tanh( d_perp / δ* )] · mask_const

    where τ = 1/mask_const,
          ε = √(1/Re · τ),
          δ* = 2.64822828·ε  (optimal for tanh profile).
    """
    # 1) compute damping & smoothing lengths
    #c = 0.9 
    #mask_const = Re/c
    eta = 1.0 / (Re / c)
    gamma = np.sqrt(eta / Re)
    delta_star = 2.64822828 * gamma

    steepness = 1.0
    return 0.5 * (1 - np.tanh(steepness * d_perp / delta_star)) * mask_const


# Apply the function to compute the normalized mask
'''
mask_option = 4
# Step 1: Compute 2D mask (ny_local, nx)
if mask_option == 1:
# erf mask
    final_mask_2d = normalized_mask1(d_perp, mask_threshold, mask_const)
elif mask_option == 2:
# Optimized mask with second degree order of error
    final_mask_2d = normalized_mask_optimized(d_perp, mask_const)
elif mask_option == 3:
    final_mask_2d = normalized_mask1_shifted(d_perp, mask_threshold, mask_const)    
elif mask_option == 4:
    final_mask_2d = normalized_mask_optimized_tanh(d_perp, mask_const, Re)        
else:
    raise ValueError(f"Unknown mask_option={mask_option}")

'''

if mask_option == "erf":
    final_mask_2d = normalized_mask1(d_perp, mask_threshold)

elif mask_option == "opt_erf":
    final_mask_2d = normalized_mask_optimized(d_perp,Re, mask_const,c)
elif mask_option == "opt_erf_new":
    final_mask_2d = normalized_mask_optimized2(d_perp,Re, mask_const,c)
elif mask_option == "opt_erf_peclet":
    final_mask_2d = normalized_mask_optimized3(d_perp,Re, mask_const,c)    
elif mask_option == "shifted":
    final_mask_2d = normalized_mask1_shifted(d_perp, mask_threshold,mask_const)

elif mask_option == "opt_tanh":
    final_mask_2d = normalized_mask_optimized_tanh(d_perp,Re,mask_const,c)

else:
    raise ValueError(f"Unknown mask_option='{mask_option}'")

print(final_mask_2d.shape)
# tanh mask
#final_mask_2d = tanh_mask(d_perp, mask_threshold, mask_const, steepness=1)

comm = MPI.COMM_WORLD
rank = comm.rank

gathered_mask_norm = comm.gather(final_mask_2d, root=0)
gathered_x = comm.gather(np.transpose(x[:, :]), root=0)  # shape (ny_local, nx)
gathered_y = comm.gather(np.transpose(y[:, :]), root=0)  # shape (ny_local, nx)

if rank == 0:
    print("This is rank 0 â€” safe to do plotting or file I/O here.")
    print("gathered_mask_norm length:", len(gathered_mask_norm))
    print("gathered_x[0] shape:", gathered_x[0].shape)
    print("gathered_y[0] shape:", gathered_y[0].shape)

if rank == 0:
    full_mask = np.concatenate(gathered_mask_norm, axis=0)  # shape: (ny_total, nx)
    full_y = np.concatenate(gathered_y, axis=0)              # shape: (ny_total, nx)
    full_x = gathered_x[0]                                   # all ranks have same x

    # Create meshgrid for plotting
    full_x, full_y = np.meshgrid(full_x.flatten(), full_y.flatten())

    print("full_mask shape:", full_mask.shape)
    print("full_x shape:", full_x.shape)
    print("full_y shape:", full_y.shape)
    print("full mask max:", np.max(full_mask))
    print("full mask min:", np.min(full_mask))

    from matplotlib.colors import ListedColormap

    #cmap = ListedColormap(['#ADD8E6', 'black']) 
    cmap = ListedColormap(['#ADD8E6', '#FF0000', 'black'])  # light blue, black, red

    plt.figure(figsize=(8, 6))
#    plt.pcolormesh(full_x, full_y, full_mask, shading='auto', cmap='coolwarm')
    pcm = plt.pcolormesh(full_x, full_y, full_mask, shading='auto', cmap='gray_r')

    #plt.pcolormesh(full_x, full_y, full_mask, shading='auto', cmap=cmap)
    vmin = np.nanmin(full_mask)
    vmax = np.nanmax(full_mask)

    pcm.set_clim(vmin, vmax/vmax)
    #cbar = plt.colorbar(label="Mask Value")
    cbar = plt.colorbar(pcm)
    cbar.set_label("Mask Value", fontsize=24)  
    cbar.ax.tick_params(labelsize=24)  # Increase tick label font size
    ticks = np.linspace(vmin, vmax/vmax, 6)
    cbar.set_ticks(ticks)

    
    ax = plt.gca()
    plt.xlabel("x",fontsize=30)
    plt.ylabel("y",fontsize=30)
    plt.ylim(-Ly/2, Ly/2)
    plt.xticks([0, 0.8, 1.6, 2.4],fontsize=22)
    yticks = np.linspace(-Ly/2,Ly/2, 5)
    #plt.yticks([-1.132, -0.566, -0.00, 0.566, 1.132],fontsize=22)
    plt.yticks(yticks, fontsize=22)
    
    ax.tick_params(axis='x', pad=8)
    ax.tick_params(axis='y', pad=8)
    plt.gca().set_aspect('equal', adjustable='box')
    #plt.title("Normalized Mask for Solid/Fluid Interface (MPI)")
    plt.tight_layout()
    plt.grid(False)
    plt.savefig("normalized_mask_preview.png", dpi=150)
    print("âœ… Saved plot to normalized_mask_preview.png")

    time.sleep(2)  # Optional: short pause
# ---------- Step 4: Assign to Dedalus Field ----------
# Expand to 3D and transpose to match Dedalus (nx, ny, nz)

final_mask = final_mask_2d.T

mask['g'] = final_mask  # Assign computed mask to Dedalus field

##visualizing mask field
assert mask['g'].shape == final_mask.shape, f"[Rank {rank}] Shape mismatch!"

if np.isnan(mask['g']).any():
    raise ValueError(f"[Rank {rank}] NaNs detected in mask field!")

if not np.isfinite(mask['g']).all():
    raise ValueError(f"[Rank {rank}] Inf or invalid values in mask field!")

#local_min = np.min(mask['g'])
#local_max = np.max(mask['g'])

# Guard against empty local arrays
if mask['g'].size > 0:
    local_min = np.min(mask['g'])
    local_max = np.max(mask['g'])
else:
    local_min =  np.inf   # so it doesn’t affect the MPI MIN
    local_max = -np.inf   # so it doesn’t affect the MPI MAX

global_min = comm.allreduce(local_min, op=MPI.MIN)
global_max = comm.allreduce(local_max, op=MPI.MAX)

if rank == 0:
    print(f"✅ Mask field successfully assigned across ranks.")
    print(f"Global mask value range: min={global_min}, max={global_max}")
    #input("stop here ..")

## end of visualizing mask field

# Problem
#problem = d3.IVP([p, u, tau_p, tau_u1, tau_u2], namespace=locals())
problem = d3.IVP([p, u, dPdx, tau_p, tau_u1, tau_u2], namespace=locals())

problem.add_equation("trace(grad_u) + tau_p = 0")
#problem.add_equation("dt(u) - 1/Re*div(grad_u) + grad(p) + lift(tau_u2) =-dPdx*ex -dot(u,grad(u))") # move dpdx to lhs
problem.add_equation("dt(u) - 1/Re*div(grad_u) + grad(p) + lift(tau_u2) + dPdx*ex = -dot(u,grad(u)) - mask*u")

problem.add_equation("u(y=-Ly/2) = 0")
problem.add_equation("u(y=+Ly/2) = 0")
problem.add_equation("integ(p) = 0")
problem.add_equation("integ(u@ex) = Q")   # keep your flow-rate constraint

print("Number of equations:", len(problem.equations))
print("Number of variables:", len(problem.variables))

##Initial Value for u
#np.random.seed(0)
#amplitude = 1e-6 # change from 1e-3
#u['g'][0] = (1-y**2) + np.random.randn(*u['g'][0].shape) * amplitude*np.sin(np.pi*(y+1)*0.5) # Laminar solution (plane Poiseuille)+  random perturbation

# Build Solver
#dt = 1e-4 # 0.002 , 0.005, 0.01
dt = 5e-4 # 0.002 , 0.005, 0.01
##dt = 0.5e-4 # 0.002 , 0.005, 0.01
stop_sim_time = 800 #10000
fh_mode = 'overwrite'
solver = problem.build_solver(timestepper)
solver.stop_sim_time = stop_sim_time

# Restart / ICs
if restart:
    wrote, initial_dt = solver.load_state(checkpoint_path, allow_missing=True)
    file_handler_mode = 'append'
else:
    amplitude = 1e-6
    u['g'][0] = (1-y**2) + np.random.randn(*u['g'][0].shape) * amplitude*np.sin(np.pi*(y+Ly/2)/Ly) # Laminar solution (plane Poiseuille)+  random perturbation

    #u['g'][0] = 1 - (y/(Ly/2))**2 + np.random.randn(*u['g'][0].shape) * amplitude * np.sin(np.pi*(y+Ly/2)/Ly)
    u['g'][1] = 0.0
    dPdx['g'] = -2/Re
    file_handler_mode = 'overwrite'

# Checkpoints (full state)
checkpoints = solver.evaluator.add_file_handler('checkpoints', iter=2000, max_writes=999)
for fld in solver.state:
    checkpoints.add_task(fld, name=fld.name, layout='g')
    
snapshots = solver.evaluator.add_file_handler('snapshots_channel', sim_dt=2, max_writes=400)  # sim_dt = 1e-3 ,1/2 to 1


snapshots.add_task(u, name='velocity')
snapshots.add_task(dPdx,  name='dPdx')
snapshots.add_task(dudx, name='dUdx')
snapshots.add_task(dudy, name='dUdy')
snapshots.add_task(dvdx, name='dVdx')
snapshots.add_task(dvdy, name='dVdy')
snapshots.add_task(mask, name='mask')
snapshots.add_task(avg_mass_flow_rate, name='avg_mass_flow_rate')

snapshots_stress = solver.evaluator.add_file_handler('snapshots_channel_stress', sim_dt=2, max_writes=400)
snapshots_stress.add_task(x_average(u),name = 'ubar')
#snapshots_stress.add_task(inv_k, name='stiffness')
snapshots_stress.add_task(x_average(((u-x_average(u))@ex)**2),name = 'u_prime_u_prime')
snapshots_stress.add_task(x_average(((u-x_average(u))@ey)**2),name = 'v_prime_v_prime')

snapshots_stress.add_task(x_average(((u-x_average(u))@ex)*(u-x_average(u))@ey),name = 'u_prime_v_prime')

# Vorticity Output Files
snapshots_stress.add_task(omega,name='omega')

# CFL
CFL = d3.CFL(solver, initial_dt=dt, cadence=10, safety=0.5, threshold=0.04,
             max_change=1.2, min_change=0.5, max_dt=max_timestep)
CFL.add_velocity(u) 
# changed threshold from 0.02 to 0.04 and safety from 0.3 to 0.5, max_change = 1.5 to 1.2 to 1.05
# cadence : 5 to 10

# Flow properties
flow = d3.GlobalFlowProperty(solver, cadence=20) # changed cadence from 10 to 50
flow.add_property(((u - x_average(u))@(u - x_average(u)))/2, name='TKE')
flow.add_property(x_average((u@u)/2), name='KE')
flow.add_property(d3.integ(u@u/2), name='KE_int')
flow.add_property(
    d3.integ(((u - x_average(u))@(u - x_average(u)))/2),
    name='TKE_int')

flow.add_property(d3.integ(u@ex), name='Q_now')  # volumetric flow rate. this should be constant
# Main loop
startup_iter = 10
try:
    logger.info('Starting main loop')
    while solver.proceed:
        timestep = CFL.compute_timestep()
        solver.step(timestep)           
        if (solver.iteration-1) % 50 == 0:
           max_TKE = flow.max('TKE')
           KE      = flow.max('KE')
           KE_int  = flow.max('KE_int')
           TKE_int = flow.max('TKE_int')
           Q_now   = flow.max('Q_now')
           #logger.info('Iteration=%i, Time=%e, dt=%e, max(TKE)=%f, KE = %f' %(solver.iteration, solver.sim_time, timestep, max_TKE, KE))
           logger.info('Iteration=%i, Time=%e, dt=%e, max(TKE)=%f, KE = %f, KE_int=%f, TKE_int=%f, Q_now = %f',
                        solver.iteration, solver.sim_time, timestep, max_TKE, KE, KE_int, TKE_int, Q_now)

#except:
#    logger.error('Exception raised, triggering end of main loop.')
#    raise

except Exception as e:
    import traceback
    logger.error(f'Exception raised: {e}')
    logger.error(traceback.format_exc())
    raise
finally:
    solver.log_stats()
