# Spreading speed of an impulsive reaction–diffusion system modelling vector-borne epidemics in a seasonal environment

MATLAB code reproducing the numerical simulations of the paper

> M. Sabbatino, A. Pugliese and C. Soresina. *Spreading speed of an impulsive reaction–diffusion system modelling vector-borne epidemics in a seasonal environment*. 2026.

The code simulates a reaction–diffusion host–vector model (SIS–SI) in which transmission occurs only during an active season of length $T$, while the winter is reduced to an instantaneous impulse at which only a fraction of the infected hosts and vectors survives. It computes the theoretical spreading speed of the infection and compares it with the propagation speed observed in the simulations. An SIR–SI extension, which includes acquired host immunity, is also simulated.

## Model

During each active season $t \in [0,T]$ of year $n$, the fractions of infected hosts $I_n(t,x)$ and infected vectors $Y_n(t,x)$ satisfy

$$
\begin{aligned}
\partial_t I_n &= D_1\, \partial_{xx} I_n + \beta_1 (1 - I_n)\, Y_n - \gamma_1 I_n, \\
\partial_t Y_n &= D_2\, \partial_{xx} Y_n + \beta_2 (1 - Y_n)\, I_n - \gamma_2 Y_n,
\end{aligned}
$$

and, at the beginning of each year, the winter survival impulse

$$
I_n(0,x) = p_1\, I_{n-1}(T,x), \qquad Y_n(0,x) = p_2\, Y_{n-1}(T,x), \qquad n \ge 1 .
$$

First, the code computes the periodic steady state $E_F=(I_F, Y_F)$ of the seasonal non-spatial model.
Then, it computes the theoretical spreading speed $c^*$ given by Lui's theory and compares it with the propagation speed measured in the simulations.
Finally, the simulations are extended to an SIR–SI model to illustrate the impact of host recovery and immunity.

## Requirements

- MATLAB R2022a or later.
- No additional toolboxes are required.

## Usage

1. Open `Code_Model_All.m` in MATLAB.
2. Choose the scenario by setting `Scenario_mod`:
   - `Scenario_mod = 1` (scenario A): sigmoidal initial conditions, with the infection initially confined to the left part of the domain,

     $$
     I_0(x)=\frac{\bar I_0}{1+\exp\left(\frac{x-L/6}{0.5}\right)}, \qquad
     Y_0(x)=\frac{\bar Y_0}{1+\exp\left(\frac{x-L/6}{0.5}\right)}, \qquad x \in [0, L].
     $$

     These are the simulations shown in the main text.
   - `Scenario_mod = 2` (scenario B): Gaussian initial conditions centred in the middle of the domain,

     $$
     I_0(x)=\bar I_0 \exp\left(-\frac{(x-L/2)^2}{2\sigma^2}\right), \qquad
     Y_0(x)=\bar Y_0 \exp\left(-\frac{(x-L/2)^2}{2\sigma^2}\right), \qquad x \in [0, L],
     $$

     with $\sigma = 8$ km. These are the simulations shown in the Supplementary Material.
3. Run the script.

Here $L$ is the length of the domain, while $\bar I_0$ and $\bar Y_0$ are the maximum initial fractions of infected hosts and vectors, respectively.
All figures and results are saved in the folder `Scenario_A_final` or `Scenario_B_final`, which is created automatically.

## Parameters

Time is measured in months and space in km.

| Symbol | Variable | Description | Value | Unit |
|---|---|---|---|---|
| $\beta_1$ | `beta1` | Transmission rate, vectors to hosts | 1.4 | month $^{-1}$ |
| $\gamma_1$ | `gamma1` | Removal rate of infected hosts | 1.2 | month $^{-1}$ |
| $p_1$ | `p1` | Winter survival probability of infected hosts | 0.2 | – |
| $D_1$ | `D1` | Host diffusion coefficient | 10 | km $^2$ month $^{-1}$ |
| $\beta_2$ | `beta2` | Transmission rate, hosts to vectors | 1.8 | month $^{-1}$ |
| $\gamma_2$ | `gamma2` | Vector mortality (= recruitment) rate | 0.6 | month $^{-1}$ |
| $p_2$ | `p2` | Winter survival probability of infected vectors | 0.3 | – |
| $D_2$ | `D2` | Vector diffusion coefficient | 0.1 | km $^2$ month $^{-1}$ |
| $T$ | `T_max` | Length of the active season | 4 | months |
| $\bar I_0$ | `I0` | Maximum initial fraction of infected hosts | 0.03 | – |
| $\bar Y_0$ | `Y0` | Maximum initial fraction of infected vectors | 0.05 | – |
| $N$ | `N_bar` | Number of simulated seasons | 50 | – |
| $L$ | `L` | Domain length (scenario A / B) | 1000 / 1700 | km |
| $u_{\mathrm{th}}$ | `threshold_I`, `threshold_Y` | Threshold defining the front position | 0.01 | – |
| $\mu_1$ | `mu1` | SIR–SI only: host birth and natural mortality rate | 0.3 | month $^{-1}$ |
| $q$ | `q` | SIR–SI only: winter survival probability of hosts | 0.3 | – |

With these values (scenario A), the script should give approximately:
- $\mathcal{R}_0 = \sqrt{\beta_1\beta_2/(\gamma_1\gamma_2)} \approx 1.87$;
- $\rho(F'(0,0)) \approx 4.54 > 1$;
- seasonal fixed point $E_F \approx (0.0638,\ 0.1327)$;
- theoretical speed $\bar c^* \approx 2.62$ km per month of active season, i.e. $c^* \approx 10.49$ km per season.

## Output

| File | Content |
|---|---|
| `Tab_Result.txt` | Parameter values, spectral radius $\rho(F'(0,0))$, fixed point $E_F$, theoretical and numerical speeds, errors |
| `Continuous_Model_Dynamics.png` | Non-spatial SIS–SI model without seasonality |
| `Continuous_Model_Dynamics_SIR.png` | Non-spatial SIR–SI model without seasonality |
| `Seasonal_Fixed_Point_Iteration.png` | Seasonal non-spatial SIS–SI model: convergence to the periodic solution $E_F$ |
| `Seasonal_Fixed_Point_Iteration_SIR.png` | Seasonal non-spatial SIR–SI model: convergence to the periodic solution |
| `Initial_Conditions.png` | Initial conditions $I_0(x)$ and $Y_0(x)$ |
| `Seasonal_Spatial_Evolution_T_comp_SIS.png` | Spatial profiles at the beginning of selected seasons, seasonal vs. autonomous model |
| `Seasonal_Spatial_Evolution_T_comp_SIR.png` | Spatial profiles at the beginning of selected seasons, SIR–SI vs. SIS–SI |
| `Seasonal_Time_Spatial_Evolution_Host.png`, `Seasonal_Time_Spatial_Evolution__Vector.png` | Spatio-temporal evolution of $I$ and $Y$ (SIS–SI) |
| `Seasonal_Time_Spatial_Evolution_Host_SIR.png`, `Seasonal_Time_Spatial_Evolution__Vector_SIR.png` | Spatio-temporal evolution of $I$ and $Y$ (SIR–SI) |
| `Speed_Season_comp.png` | Numerical propagation speed per season compared with the theoretical value $\bar c^*$ |

## Numerical method

- **Spatial model:** finite differences, with central differences in space and forward Euler in time, on the interval $[0, L]$ with homogeneous Neumann (zero-flux) boundary conditions. The time step is half of the stability limit $\Delta t \le \Delta x^2 / (2 \max\{D_1, D_2\})$.
- **Non-spatial model:** `ode45`, iterating the seasonal map until two consecutive values at the beginning of the season differ by less than the tolerance `tol`.
- **Front position:** rightmost point where the solution exceeds the threshold $u_{\mathrm{th}}$, computed at the end of each active season by linear interpolation. The numerical speed is $c_{\mathrm{num}}(n) = (x_n - x_{n-1})/T$.
- **Theoretical speed:** the function $\mu \mapsto \ln\rho(B_\mu)/(\mu T)$ is minimised with `fminbnd` over $\mu \in [10^{-3}, 2]$.

## Citation

If you use this code, please cite the paper above:

```bibtex
@misc{sabbatino_spreading_2026,
  author = {Sabbatino, Michela and Pugliese, Andrea and Soresina, Cinzia},
  title  = {Spreading speed of an impulsive reaction--diffusion system modelling vector-borne epidemics in a seasonal environment},
  year   = {2026},
}
```

## License

This code is released under the MIT License (see `LICENSE`).

## Contact

Michela Sabbatino – michela.sabbatino@unitn.it
