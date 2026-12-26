# Hybrid Rocket Transient Response

## Introduction
A one-dimensional numerical model of a hybrid rocket fuel slab's transient thermal and regression response during **preheating, ignition, combustion and a step reduction in incident heat-flux.** 
- Total simulation time is 5 seconds 
- Igniter heats up fuel slab until surface temperature reaches threshold. Fuel ignites
- Regression/burning continues under constant incident heat flux 
- 3 seconds into simulation, heat supply is cut by 50%, simulating a 50% throttle-down
- Changes in heat input are introduced as step-changes 
- Transient behavior of regression rate and surface temperature is captured

## Code Overview
- **solver.cpp** implements the numerical solution and performs solution calculations. Output is stored in two csv files
- **plot_script.py** makes three graphs: x-position vs temperature at different times, regression rate vs time and surface temperature vs time 
- **temperature_vs_time.py** plots temperature wrt time for four different x-positions 
- **vid_maker.py** creates animation from the numerical solution 

## Mathematical Model 

The mathematical model and setup of the simulation is shown in the figure below. 

<p align="center">
  <img src="schematic.png" style="background-color: white; padding: 10px; border-radius: 5px;" alt="Description" width="500">
</p>

The governing equation is given as follows 
```math
\frac{\partial T}{\partial t} = \alpha \frac{\partial^2 T}{\partial x^2} + \dot{r}(t)\frac{\partial T}{\partial x}
```
where, 
T: Temperature 

t: Time 

$\alpha$: Thermal diffusivity 

x: The x-coordinate with x = 0 denoting the fuel surface and x increasing with fuel depth

$\dot{r}(t)$: Instantaneous regression rate


The above equation is subjected to the following boundary conditions

```math
T = T_a, x \to \infty \newline

\dot{Q_w}(t) = -\alpha\left. \frac{\partial T}{\partial x} \right|_{x = 0} + \rho \dot{r}(t) L_v 
```
where, 


$T_a$ is the far-side temperature which is usually the ambient temeprature 

$\rho$ is fuel density 

$L_v$ is the gassification enthalpy or the heat needed to gassify unit mass of solid fuel 

$\dot{Q_w}(t)$ is the incident heat-flux at the fuel surface, supplied by the ignition system or the flame from propellant combustion 

The corresponding normalized equation is given by 
```math
\frac{\partial \bar{T}}{\partial \bar{t}} = \frac{\partial^2 \bar{T}}{\partial \bar{x}^2}  + R(\bar{t})\frac{\partial \bar{T}}{\partial \bar{x}}
```
where, 

$\bar{T}(\bar{x},\bar{t}) = \frac{T(x,t) - T_a}{T_{s,ref} - T_a}$,



$\bar{t} = \frac{t}{t_{ref}}$, 
$R(\bar{t}) = \frac{\dot{r}(t)}{\dot{r}_{ref}}$, 
$t_{ref} = \frac{\alpha}{r^2_{ref}}$.
$\bar{x} = \frac{x}{\delta_{ref}}$, 
$\delta_{ref} = \frac{\alpha}{\dot{r}_{ref}}$,
$\delta$ is the thermal layer thickness 

Hence, the normalized boundary conditions are as follows: 

```math
\bar{T} = 0, x \to \infty \newline 
E_Q = -\left. \frac{\partial \bar{T}}{\partial x} \right|_{x = 0} + E_L\dot{R}(\bar{t})

```

where

$E_Q = \frac{\dot{Q_w}(t)}{\dot{r}_{ref} \rho C \Delta T}$

$E_L = \frac{L_v}{C\Delta T}$

C is specific heat of the fuel material and $\Delta T = T_{s,ref} - T_a$

$E_Q$ is normalized expression denoting incident heat flux on the fuel surface while $E_L$ is a property of the fuel and is fixed during the simulation run. 


### Pre-ignition/Inert-heating

At this stage, R = 0 and the governing equation reduces to the standard 1D transient heat conduction equation as shown below: 

```math
\frac{\partial \bar{T}}{\partial \bar{t}} = \frac{\partial^2 \bar{T}}{\partial \bar{x}^2}

```

The above equation has an analytical solution as shwon below: 
```math
\bar{T}(\bar{x},\bar{t}) = 2E_Q \sqrt{\bar{t}} \times ierfc\left(\frac{\bar{x}}{2\sqrt{\bar{t}}}\right)
```

The fuel ignites when the surface temperature, $\bar{T}_s = 1$. Hence, the time to ignition, $\bar{t}_{ign}$ is derived as follows: 
```math 
\bar{T}(0,\bar{t}) = \frac{2E_Q\sqrt{\bar{t}_{ign}}}{\sqrt{\pi}} = 1\newline 
\Rightarrow \bar{t}_{ign} = \left(\frac{\pi}{4E_Q^2}\right)

```

The spatial distribution of temperature at the moment of igntion is given as 
```math
\bar{T}(\bar{x},\bar{t}_{ign}) = \sqrt{\pi}\times ierfc \left (\frac{E_Q\bar{x}}{\sqrt{\pi}}\right)
```


### Ignition and Combustion

At this stage, the fuel ignites and combustion initiates. The temperature distribution determined at the end of the prior pre-ignition heating step is used as the initial condition for this stage. The spatial gradients are discretized using central differencing and an RK4 time-marching scheme is utilized to determine temperature distribution with advancing time. The simulation starts with the temperature distribution at $\bar{t} = \bar{t}_{ign}$ serving as the initial condition, as described in the prior section. 

Methematically, 
```math 
\left. \frac{d\bar{T}}{d\bar{t}} \right|_i = \frac{\bar{T}_{i+1} - 2\bar{T}_i + \bar{T}_{i-1}}{\Delta \bar{x}^2} + R(\bar{t})\frac{\bar{T}_{i+1} - \bar{T}_{i-1}}{2\Delta \bar{x}} = f_i(\bar{T})
```
The above expression is used as input to the RK4 integrator which advances a small time-step to produce the temperature distribution at the next time-step. THe far boundary is held at a constant value of $\bar{T} = 0$. At each time-step, the the surface temperature and regression rates need to simultaneously satisfy the following equations: 

```math
\bar{T} = 0, x \to \infty \newline 
E_Q = -\left. \frac{\partial \bar{T}}{\partial x} \right|_{x = 0} + E_L\dot{R}(\bar{t}) \newline 
R(\bar{T}_s) = exp \left[\frac{E_a}{R_u}\left(\frac{1}{T_{s,ref}} - \frac{1}{T_a + \bar{T_s}\Delta T}   \right)      \right]

```
Both surface temperature and regression rates are allowed to vary with time during the simulation run. 


### Throttle Down

At this stage,t he rocket is throttled such that the heat input is cut by 50%. The solution method remains the same as described in the prior section; however the heat-input $E_Q$ is now reduced by 50%. 

### Results 
To run a standard simulation, the following input set of parameters were used, representing the combustion of a PMMA solid fuel. 
- $T_a = 300K$
- $T_s  = 620K$
- $\dot{r}_{ref} = 0.5 mm/s$
- $\frac{E_A}{R_u} = 15097$
- Specific heat C = 0.37 cal/gm-K 
- $L_v = 231$ cal/gm
- $\Delta x = 0.05$
- $\Delta t = 0.001$
- $E_Q = 3$
- Throttled down to 50% at 3s mark
The following results were obtained. 
<p align="center">
  <img src="rep_plot.png" style="background-color: white; padding: 10px; border-radius: 5px;" alt="Description" width="1200">
</p>

As the figure shows, the regression rate jumps and overshoots upon ignition, followed by a transient time within which it settles to a more steady-state value. A simiar trend is also observed at the throttle-down phase of the operation. 

The response time of the regression rate after the initial ignition event was measured as $\Delta \bar{t}_{rx} \approx 1.62$ dimensionaless time units. To convert to actual time, $\Delta \bar{t}_{rx} = \Delta \bar{t}_{rx} \frac{\alpha}{r^2_{ref}} $. For PMMA, the regerence regression rate is 0.5 mm/s for a reference temperature of 620 K. **This gives a transient post-ignition response time of ~0.7s.**
## Model limitations
- 1D model 
- Only conductive heat-transfer is considered
- Convective and radiative heat transfer/loss is not modeled
- Heat inputs are introduced as sudden step-changes when in reality, this is not the case.  
## Reference 
Karabeyoglu, M. A., David Altman, and Daniel Bershader. "Transient combustion in hybrid rockets." 31st Joint Propulsion Conference and Exhibit. 1995.