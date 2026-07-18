# 2D-reservoir_simulation_using_matlab
MATLAB implementation for the Advanced Reservoir Modeling and Simulation assignment, modeling a 2D oil reservoir with a low-permeability shale layer.

## Problem Specs
- **Reservoir**: 50×50×45 ft, $\phi=0.2$, $k=20$ mD (shale $k=0.001$ mD)
- **Fluids**: $\mu_w=1$ cp, $\mu_o=0.9$ cp, $c_r=10 \times 10^{-6}$ psi$^{-1}$
- **Well Conditions**: Inj ($q=250$ STB/d), Prod ($P_{wf}=3000$ psi)
- **Fluid Data**: Custom $P_c$ and $k_{rel}$ tables

## Implementation
- **Formulation**: 2D finite-difference mass-balance equations.
- **Goal**: Simulate until water cut = 95%.
- **Sensitivity Analysis**: Tests on grid size and time-step stability.
