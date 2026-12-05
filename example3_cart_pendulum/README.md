# Example 3: Spring cart and pendulum

The Newton and Lagrange equations of motion are in the main [README](../README.md#example-3-spring-cart-and-pendulum-newton-and-lagrange).

- [`example3_equations.m`](example3_equations.m): equations of motion only (symbolic Newton and Lagrange derivation, comparison, $T$ and $N$)
- [`example3_simulation.m`](example3_simulation.m): simulation and animation (`ode45`, $\ddot x$ and $\ddot\theta$ of both methods plotted in different colors; for parameters, see [Section 5 of the main README](../README.md#5-matlab))
- [`example3_lqr.m`](example3_lqr.m): LQR controller, designed on the linear model and tested on the nonlinear one (plots of $x$, $\theta$, $F$)
- [`example3_lqr_gif.m`](example3_lqr_gif.m): makes `figures/lqr_control.gif`
- [`figures/`](figures/): problem slide, free-body diagrams, simulation animation, and LQR control animation
