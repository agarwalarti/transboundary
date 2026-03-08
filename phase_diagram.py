import numpy as np
import matplotlib.pyplot as plt

# Parameters (example values)
a = 1.0; gamma = 0.5; d = 0.1; alpha = 0.3
delta = 0.05; rho = 0.03; T = 50
S_A0 = 10; S_B0 = 5

# Compute constants
E_hat_A = (1/(2*gamma)) * (a - d*(1-alpha)/(delta+rho))
K_A = ((1-alpha)*d) / (2*gamma*(rho+delta))

# Time grid
t = np.linspace(0, T, 500)

# Optimal emissions path
E_A_star = E_hat_A + K_A * np.exp(-(rho+delta)*(T-t))

# Analytical solution for S_A from dS/dt = (1-alpha)*E_A - delta*S
# General solution: S(t) = C*exp(-delta*t) + S_SS + (1-alpha)*K_A/(rho+2*delta) * exp(-(rho+delta)*(T-t))
S_A_SS = (1-alpha)*E_hat_A/delta
particular_coeff = (1-alpha)*K_A / (rho + 2*delta)
C = S_A0 - S_A_SS - particular_coeff * np.exp(-(rho+delta)*T)
S_A_star = C * np.exp(-delta*t) + S_A_SS + particular_coeff * np.exp(-(rho+delta)*(T-t))

# Equilibrium locus (dS_A/dt = 0  =>  E_A = delta/(1-alpha) * S_A)
S_A_grid = np.linspace(0, 20, 100)
E_A_locus = (delta/(1-alpha)) * S_A_grid

# Plot
plt.figure(figsize=(8, 6))
plt.plot(S_A_grid, E_A_locus, 'k--', label=r'$\dot{S}_A = 0$')
plt.plot(S_A_star, E_A_star, 'b-', linewidth=2, label='Optimal path')
plt.plot(S_A_star[0], E_A_star[0], 'go', markersize=10, label='Initial')
plt.plot(S_A_star[-1], E_A_star[-1], 'ro', markersize=10, label='Terminal')

# Steady state
plt.plot(S_A_SS, E_hat_A, 'k*', markersize=15, label='Steady state')

plt.xlabel(r'$S_A$ (Pollution Stock)')
plt.ylabel(r'$E_A$ (Emissions)')
plt.title('Phase Diagram: Region A')
plt.legend()
plt.grid(True)
plt.savefig('/home/user/transboundary/phase_diagram.png', dpi=150, bbox_inches='tight')
plt.show()
print("Done. Plot saved to phase_diagram.png")
