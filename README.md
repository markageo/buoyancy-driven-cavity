# 2D Buoyancy Driven Cavity

A MATLAB solver for natural convection in a 2D cavity, for steady or unsteady laminar flow.

![Velocity magnitude with streamlines, and temperature](streamlines_temperature.png)

 <p align="center"><em>Velocity magnitude (left) and temperature field (right) for steady solution with Ra &asymp; 6.6 &times; 10<sup>4</sup>.</em></p>


## Physics

The 2D cavity has a hot left wall, a cold right wall, and adiabatic top and bottom walls. All walls are no-slip. Fluid rises along the hot wall and sinks along the cold wall, which creates recirculating flow in the cavity.

The flow is governed by the incompressible Navier-Stokes equations, coupled to an energy equation for temperature. Buoyancy is included through the Boussinesq approximation, where density variations only appear in the gravity term. The dimensionless parameter that governs this flow is the Rayleigh number:

$$Ra = \frac{g \beta (T_h - T_c) L^3}{\nu \alpha}$$


## Numerical Methods

- **Discretisation:** Finite volume method on a uniform collocated grid, with ghost cells to enforce boundary conditions.

- **Pressure-velocity coupling:** Unsteady SIMPLE, with momentum weighted (Rhie-Chow type) interpolation to prevent pressure checkerboarding.

- **Advection:** The user can switch between the following (The second order schemes use deferred correction):
    - First order upwind 
    - Second order upwind 
    - Central differencing 


- **Diffusion:** Second order central differencing.

-   **Time stepping:** The user can switch between the following:
    -  First order backwards Euler
    -  Three-level second order backwards 
    -  Crank-Nicolson and 
    -  Explicit forward Euler is also available for the energy equation only.

    A pseudo-transient option is also available for solving steady problems, which stops according to a criterion time derivatives.

## Running the Code

Set the parameters and schemes in `main.m`, then run it in MATLAB. All numerics are implemented in the `SIMPLE_cavity.m` file.
