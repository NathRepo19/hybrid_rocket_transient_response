# Hybrid Rocket Transient Response

A one-dimensional numerical model of a hybrid rocket fuel slab's transient thermal and regression response during **preheating, ignition, combustion, and a step reduction in incident heat flux**.

## Overview

The simulation captures changes in regression rate and surface temperature over a five-second run:

1. An igniter heats the fuel slab until the surface reaches the ignition temperature.
2. The fuel ignites, and burning continues under constant incident heat flux.
3. At three seconds, the incident heat flux drops by 50% to represent a throttle-down event.

Changes in heat input are applied as step changes.

## Code overview

| File | Purpose |
| --- | --- |
| [solver.cpp](solver.cpp) | Implements the numerical solver and writes temperature profiles and regression history to two CSV files. |
| [plot_script.py](plot_script.py) | Plots temperature profiles, regression rate versus time, and surface temperature versus time. |
| [temperature_vs_time.py](temperature_vs_time.py) | Plots temperature histories at selected positions in the fuel. |
| [vid_maker.py](vid_maker.py) | Creates an animation from the numerical solution. |

## Mathematical model

The simulation setup is shown below. The coordinate origin is at the fuel surface, and depth increases into the fuel.
<img src="schematic.png" style="background-color: white; padding: 10px; border-radius: 5px;" alt="Description">


### Governing equation

```math
\frac{\partial T}{\partial t}
= \alpha \frac{\partial^2 T}{\partial x^2}
+ \dot{r}(t)\frac{\partial T}{\partial x}
```

| Symbol | Definition |
| --- | --- |
| $T$ | Temperature |
| $t$ | Time |
| $\alpha$ | Thermal diffusivity |
| $x$ | Depth into the fuel, with $x = 0$ at the surface |
| $\dot{r}(t)$ | Instantaneous regression rate |

The boundary conditions are:

```math
\begin{aligned}
T &\to T_a &&\text{as } x \to \infty, \\
\dot{Q}_w(t) &= -\alpha\left.\frac{\partial T}{\partial x}\right|_{x=0}
+ \rho\dot{r}(t)L_v.
\end{aligned}
```

| Symbol | Definition |
| --- | --- |
| $T_a$ | Far-side temperature, usually the ambient temperature |
| $\rho$ | Fuel density |
| $L_v$ | Gasification enthalpy: heat required to gasify a unit mass of solid fuel |
| $\dot{Q}_w(t)$ | Incident heat flux at the fuel surface, supplied by the igniter or combustion flame |

### Normalized formulation

The normalized governing equation is:

```math
\frac{\partial \bar{T}}{\partial \bar{t}}
= \frac{\partial^2 \bar{T}}{\partial \bar{x}^2}
+ R(\bar{t})\frac{\partial \bar{T}}{\partial \bar{x}}
```

The reference quantities and normalized variables are defined as follows:

```math
\begin{aligned}
\Delta T &= T_{s,\mathrm{ref}} - T_a, &
\bar{T}(\bar{x},\bar{t}) &= \frac{T(x,t)-T_a}{\Delta T}, \\
t_{\mathrm{ref}} &= \frac{\alpha}{\dot{r}_{\mathrm{ref}}^2}, &
\bar{t} &= \frac{t}{t_{\mathrm{ref}}}, \\
\delta_{\mathrm{ref}} &= \frac{\alpha}{\dot{r}_{\mathrm{ref}}}, &
\bar{x} &= \frac{x}{\delta_{\mathrm{ref}}}, \\
R(\bar{t}) &= \frac{\dot{r}(t)}{\dot{r}_{\mathrm{ref}}}.
\end{aligned}
```

Here, 
$T_{s,\mathrm{ref}}$ 
is the reference surface temperature, 

$\dot{r}_{\mathrm{ref}}$ 

is the reference regression rate, and $\delta_{\mathrm{ref}}$ is the reference thermal layer thickness.

The normalized boundary conditions are:

```math
\begin{aligned}
\bar{T} &\to 0 &&\text{as } \bar{x} \to \infty, \\
E_Q &= -\left.\frac{\partial \bar{T}}{\partial \bar{x}}\right|_{\bar{x}=0}
+ E_L R(\bar{t}).
\end{aligned}
```

The heat-flux and gasification parameters are:

```math
E_Q = \frac{\dot{Q}_w(t)}{\dot{r}_{\mathrm{ref}}\rho C\Delta T},
\qquad
E_L = \frac{L_v}{C\Delta T}.
```

$C$ is the fuel's specific heat. 
$E_Q$ 
represents the normalized incident heat flux, while 
$E_L$ 
is a fuel property held fixed during a simulation run.

## Simulation stages

### Pre-ignition: inert heating

Before ignition, $R = 0$, so the governing equation reduces to one-dimensional transient heat conduction:

```math
\frac{\partial \bar{T}}{\partial \bar{t}}
= \frac{\partial^2 \bar{T}}{\partial \bar{x}^2}.
```

For constant incident heat flux, the analytical solution is:

```math
\bar{T}(\bar{x},\bar{t})
= 2E_Q\sqrt{\bar{t}}\,ierfc
\left(\frac{\bar{x}}{2\sqrt{\bar{t}}}\right).
```

The fuel ignites when the normalized surface temperature reaches $\bar{T}_s = 1$. The ignition time therefore satisfies:

```math
\begin{aligned}
\bar{T}(0,\bar{t}_{\mathrm{ign}})
&= \frac{2E_Q\sqrt{\bar{t}_{\mathrm{ign}}}}{\sqrt{\pi}} = 1, \\
\bar{t}_{\mathrm{ign}} &= \frac{\pi}{4E_Q^2}.
\end{aligned}
```

The temperature distribution at ignition is:

```math
\bar{T}(\bar{x},\bar{t}_{\mathrm{ign}})
= \sqrt{\pi}\,ierfc
\left(\frac{E_Q\bar{x}}{\sqrt{\pi}}\right).
```

### Ignition and combustion

The temperature distribution at ignition provides the initial condition for combustion. Spatial gradients are discretized using central differences, and a fourth-order Runge–Kutta (RK4) scheme advances the solution in time:

```math
\begin{aligned}
\left.\frac{d\bar{T}}{d\bar{t}}\right|_i
&= \frac{\bar{T}_{i+1}-2\bar{T}_i+\bar{T}_{i-1}}{(\Delta\bar{x})^2} \\
&\quad + R(\bar{t})\frac{\bar{T}_{i+1}-\bar{T}_{i-1}}{2\Delta\bar{x}} \\
&= f_i(\bar{T}).
\end{aligned}
```

The far boundary is held at $\bar{T} = 0$. At each time step, the surface temperature and regression rate must simultaneously satisfy the surface energy balance and regression law:

```math
\begin{aligned}
E_Q &= -\left.\frac{\partial\bar{T}}{\partial\bar{x}}\right|_{\bar{x}=0}
+ E_L R(\bar{t}), \\
R(\bar{T}_s) &= \exp\left[
\frac{E_a}{R_u}\left(
\frac{1}{T_{s,\mathrm{ref}}}
- \frac{1}{T_a+\bar{T}_s\Delta T}
\right)\right].
\end{aligned}
```

Here, $E_a$ is the activation energy and $R_u$ is the universal gas constant. Both the surface temperature and regression rate vary with time.

### Throttle-down

At three seconds, the heat input $E_Q$ is reduced by 50%. The solution method remains the same as during combustion.

## Results

The example simulation uses the following parameters for PMMA solid fuel:

| Parameter | Value |
| --- | --- |
| Ambient temperature, $T_a$ | 300 K |
| Reference surface temperature, $T_{s,\mathrm{ref}}$ | 620 K |
| Reference regression rate, $\dot{r}_{\mathrm{ref}}$ | 0.5 mm/s |
| Activation-temperature ratio, $E_a/R_u$ | 15,097 K |
| Specific heat, $C$ | 0.37 cal/(g·K) |
| Gasification enthalpy, $L_v$ | 231 cal/g |
| Normalized spatial step, $\Delta\bar{x}$ | 0.05 |
| Normalized time step, $\Delta\bar{t}$ | 0.001 |
| Initial normalized heat input, $E_Q$ | 3 |
| Throttle-down | 50% heat-input reduction at 3 s |
| Total simulation time | 5 s |

<img src="rep_plot.png" style="background-color: white; padding: 10px; border-radius: 5px;" alt="Description">


The regression rate overshoots upon ignition before settling toward a steady value. A similar transient response occurs after throttle-down.

The measured post-ignition response time is approximately $\Delta\bar{t}_{\mathrm{rx}} = 1.62$. Converting to dimensional time gives:

```math
\Delta t_{\mathrm{rx}}
= \Delta\bar{t}_{\mathrm{rx}}\,t_{\mathrm{ref}}
= \Delta\bar{t}_{\mathrm{rx}}\frac{\alpha}{\dot{r}_{\mathrm{ref}}^2}.
```

For PMMA at the stated reference conditions, this gives a **post-ignition response time of approximately 0.7 s**.

## Model limitations

- The model is one-dimensional.
- Heat transfer within the solid is limited to conduction.
- Convective and radiative heat transfer and losses are not modeled.
- Heat-input changes are instantaneous steps; actual changes may occur gradually.

## Reference

Karabeyoglu, M. A., David Altman, and Daniel Bershader. “Transient combustion in hybrid rockets.” *31st Joint Propulsion Conference and Exhibit*, 1995.
