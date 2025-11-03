
import numpy as np
import matplotlib.pyplot as plt

np.random.seed(42)  # For reproducibility

LABEL_FONT_SIZE = 9     # Axis label
TICK_FONT_SIZE = 8      # Tick labels
LEGEND_FONT_SIZE = 8    # Legend
TITLE_FONT_SIZE = 10    # Optional subplot title

plt.rcParams.update({
    "text.usetex": True,             
    "font.family": "serif",          
    "font.size": TICK_FONT_SIZE,
    "axes.labelsize": LABEL_FONT_SIZE,
    "axes.titlesize": TITLE_FONT_SIZE,
    "xtick.labelsize": TICK_FONT_SIZE,
    "ytick.labelsize": TICK_FONT_SIZE,
    "legend.fontsize": LEGEND_FONT_SIZE
})

# System parameters
m1, m2 = 1.0, 1.0     # Masses of the oscillators
omega1, omega2 = 1.0, 1.0  # Natural frequencies
gamma = 1          # Damping coefficient of first oscillator
kappa = 0.05         # Coupling strength
sigma1, sigma2 = 1, 1  # Noise strengths

std1 = np.sqrt(sigma1**2+sigma2**2)/(np.sqrt(2*gamma)*m1*omega1)
std2 = sigma2*np.sqrt(gamma/(2*kappa**2))

# Simulation parameters
dt = 0.0005            # Time step
T = 5000            # Total time
N = int(T / dt)      # Number of time steps

# Initialize state variables
X0 = np.zeros((4, N))  

# Initial conditions
X0[:, 0] = [0.0, 0.0, 0.0, 0.0]  

def run_simulation(T, dt, N, m1, m2, omega1, omega2, gamma, kappa, sigma1, sigma2,X):

    # Generate independent Wiener processes (stochastic noise)
    dW1 = np.sqrt(dt) * np.random.randn(N)
    dW2 = np.sqrt(dt) * np.random.randn(N)

    # Euler-Maruyama integration
    for i in range(N - 1):
        x1, v1, x2, v2 = X[:, i]
        
        dx1 = v1*dt
        dv1 = (-gamma/m1 * v1 - omega1**2 * x1 - kappa/m1 * (x1 - x2))*dt + sigma1/m1 * dW1[i]
        dx2 = v2*dt
        dv2 = (-omega2**2 * x2 - kappa/m2 * (x2 - x1))*dt + sigma2/m2 * dW2[i]
        
        X[:, i+1] = X[:, i] + np.array([dx1, dv1, dx2, dv2])
    
    return X

X1 = run_simulation(T, dt, N, m1, m2, omega1, omega2, gamma, kappa, sigma1, sigma2, X0.copy())

X2 = run_simulation(T, dt, N, m1, m2, omega1, omega2, gamma, kappa, sigma1, sigma2, X0.copy())

# Plot results
t = np.linspace(0, T, N)
t_f_indx = int(np.floor(N/100))
fig1, axs1 = plt.subplots(1, 2, figsize=(6.8, 4.5))

# Left: Displacement x1 and x2 over the entire time
axs1[0].plot(t, X1[0, :], label=r"$q_1$", color="dodgerblue",zorder=80)
axs1[0].plot(t, X1[2, :], label=r"$q_2$", color="indianred",zorder=0)
axs1[0].hlines(std1,xmin=t[0],xmax=t[-1], color="blue", linestyle="dashed", label=r"$\sigma_{q_1}$",zorder=100)
axs1[0].hlines(std2,xmin=t[0],xmax=t[-1], color="red", linestyle="dashed", label=r"$\sigma_{q_2}$",zorder=20)
axs1[0].set_xlabel(r"Time $t$ [s]")
axs1[0].set_ylabel(r"Displacement $q$ [m]")
axs1[0].legend(loc="upper right")

# Right: Displacement x1 and x2 over the last 100 time steps
axs1[1].plot(t[-t_f_indx:], X1[0, -t_f_indx:], label=r"$q_1$", color="dodgerblue",zorder=80)
axs1[1].plot(t[-t_f_indx:], X1[2, -t_f_indx:], label=r"$q_2$", color="indianred",zorder=0)
axs1[1].hlines(std1,xmin=t[-t_f_indx],xmax=t[-1], color="blue", linestyle="dashed", label=r"$\sigma_{q_1}$",zorder=100)
axs1[1].hlines(std2,xmin=t[-t_f_indx],xmax=t[-1], color="red", linestyle="dashed", label=r"$\sigma_{q_2}$",zorder=20)
axs1[1].set_xlabel(r"Time $t$ [s]")
#axs1[1].legend(loc="upper right")

plt.tight_layout()
plt.savefig("/Users/Emanuele/Library/Mobile Documents/com~apple~CloudDocs/UCL/CQ/Oscillator/displacement.pdf", dpi=300)
plt.show()


