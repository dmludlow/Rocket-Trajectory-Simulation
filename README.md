# Multi-Stage Rocket Trajectory Simulation (6-DOF)

A high-fidelity six-degree-of-freedom (6-DOF) flight dynamics simulation for multi-stage model rockets, custom-built in MATLAB. The framework models the complex physics of multi-stage flight, changing mass distribution, environmental variables, and recovery event triggers.

## Overview

The simulation utilizes a **14-variable state vector** to model the trajectory, orientation, and physical properties of the rocket:
$$\mathbf{X} = [x, y, z, u, v, w, q_0, q_1, q_2, q_3, p, q, r, m]^T$$

Where:
* **Position ($x, y, z$):** North-East-Down (NED) world frame coordinates.
* **Body Velocity ($u, v, w$):** Velocity components in the rocket's local body-fixed frame.
* **Attitude Quaternions ($q_0, q_1, q_2, q_3$):** Scalar-first quaternion representation to avoid gimbal lock (numerical singularity).
* **Body Angular Rates ($p, q, r$):** Roll, pitch, and yaw rates in the body frame.
* **Mass ($m$):** Instantaneous mass of the vehicle, dynamically updated as propellant burns.

---

## Key Features

1. **6-DOF Rigid Body Dynamics:** Converts forces and moments between the global NED frame and local body frame using a Direction Cosine Matrix (DCM).
2. **1-DOF Launch Rail Constraint:** Simulates the initial guidance by suppressing rotations and lateral movements until the rocket reaches the end of the launch rail.
3. **Dynamic Mass & Inertia Properties:** Propellant mass flow rates derived from high-resolution thrust curves dynamically update the center of gravity (CG) and moment of inertia (MOI) in real time.
4. **Modified Barrowman Aerodynamic Model:** 
   * Estimates normal force coefficients ($C_{N\alpha}$) and center of pressure ($CP$) dynamically across varying Mach numbers.
   * Accounts for skin friction drag, base drag, and nosecone pressure drag.
   * Models cross-flow lift on body tubes at non-zero angles of attack.
   * Implements pitch/yaw aerodynamic damping derivatives ($C_{mq}$).
5. **Atmospheric & Wind Model:** Dynamic air density variations with altitude coupled with a 1/7th power-law wind shear profile to simulate realistic weathercocking.
6. **Discrete Event-Driven Recovery:**
   * Uses MATLAB's `ode45` event handlers to detect rail exit, staging transitions, and apogee.
   * Implements a point-mass recovery module with a gradual parachute inflation area model to prevent unrealistically high instantaneous deceleration.

---

## File Structure

* **[main.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/main.m):** Main script executing the multi-stage simulation timeline.
* **[configure.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/configure.m):** Configures physical launch conditions, stage parameters, parachute dimensions, and launch rail geometry.
* **[init_rocket.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/init_rocket.m):** Initialises rocket structural dimensions, mass properties, and stages.
* **[rocket_ode.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/rocket_ode.m):** Core 6-DOF differential equations governing forces, moments, kinematics, and mass depletion.
* **[aero_calc.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/aero_calc.m):** Computes Mach-dependent aerodynamic coefficients ($C_{N\alpha}$, $CP$, $C_D$) for nosecone, transitions, body tubes, and fins.
* **[gif.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/gif.m):** Utility script for generating trajectory visualization animations (e.g., `trajectory_360.gif`).
* **[optimized_delay.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/optimized_delay.m):** Logic to optimize stage delays for maximum altitude.
* **`Engines/`:** Contains thrust-curve CSV profiles (e.g., `D20.csv`, `G74.csv`).
* **`drag_vals.mat`:** Precompiled drag data for specific aerodynamics parameters.

---

## Usage

### 1. Configuration
Open [configure.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/configure.m) to configure launch variables, stage delay, parachute size, and motor selection:
```matlab
design.wind_speed = 4.47;             % Wind speed (m/s)
design.launch_angle_deg = 5;          % Launch angle from vertical (degrees)
design.s1_motor_path = 'Engines/D20.csv'; % Booster motor path
design.s2_motor_path = 'Engines/G74.csv'; % Sustainer motor path
```

### 2. Run
Run [main.m](file:///Users/danielludlow/Downloads/Current%20Classes/157/Trajectory%20Simulation/main.m) in MATLAB to run the simulation, generate flight metrics, and plot the 3D trajectory:
```matlab
run('main.m')
```
