# HW10: Spring-suspended block with a pendulum

The derivation is in the main [README](../README.md#hw10-spring-block-and-pendulum-hamilton-and-lagrange).

- [`hw10_equations.m`](hw10_equations.m): symbolic derivation with Lagrange's equation, checked against Hamilton's principle
- [`hw10_simulation.m`](hw10_simulation.m): `ode45` simulation, energy check and animation
- [`figures/`](figures/): problem figure and simulation animation

```matlab
hw10_equations
hw10_simulation                      % default: M=2, m=1, l=1, K=60
hw10_simulation('th0',90,'dy0',0)
hw10_simulation('gif','figures/animation.gif','fps',15,'tEnd',8)
```
