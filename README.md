# ME 502 Advanced Dynamics

Solutions for ME 502 Advanced Dynamics (Gaziantep University, Prof. Dr. S. Kapucu). The equations of motion are in this file; MATLAB code and figures are in the matching folders.

## Contents

| Section | Topic | Methods | Folder |
|---|---|---|---|
| [Example 3](#example-3-spring-cart-and-pendulum-newton-and-lagrange) | Spring cart + pendulum (Lagrangian examples) | Newton, Lagrange, state space, LQR control, MATLAB animation | [`example3_cart_pendulum`](example3_cart_pendulum/) |
| [HW10](#hw10-spring-block-and-pendulum-hamilton-and-lagrange) | Spring block + pendulum | Hamilton, Lagrange, MATLAB animation | [`hw10_spring_block_pendulum`](hw10_spring_block_pendulum/) |

---

## Example 3: Spring cart and pendulum (Newton and Lagrange)

ME 502 Advanced Dynamics, lecture notes *Lagrangian examples* (Prof. Dr. S. Kapucu), Example 3, slides 5–11.

![Animation of Example 3](example3_cart_pendulum/figures/animation.gif)

*Simulation with the default parameters (first 10 s). The motion comes from two sources: the external force* $F(t) = 5\sin(4t)$ *N acting on the cart, and the initial condition: the pendulum is released from rest at* $\theta(0) = 25^\circ$ *with* $x(0) = 0$. *Bottom:* $\ddot x$ *and* $\ddot\theta$ *from the Newton equations (blue) and the Lagrange equations (orange, dashed) lie on top of each other.*

### Problem

![Example 3, slide 5 of the lecture notes](example3_cart_pendulum/figures/problem_slide5.png)

*Lecture notes, Lagrangian examples, slide 5.*



The system has 2 degrees of freedom. Generalized coordinates:

- $x$: displacement of the cart from the unstretched spring position (positive to the right)
- $\theta$: angle of the pendulum from the vertical (positive to the right)



---

### 1. Lagrange method

Lagrange's equation for each generalized coordinate $q_i$, with $L = T - V$ and $Q_i$ the generalized nonconservative force:

$$
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q_i}\right) - \frac{\partial L}{\partial q_i} = Q_i,
\qquad q_i \in \lbrace x,\ \theta\rbrace
$$

**Results:**

$$
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

$$
\boxed{m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0}
$$

---

### 2. Newton method

#### Free-body diagrams

![Free-body diagrams of the cart and the pendulum bob](example3_cart_pendulum/figures/free_body_diagrams.png)

*Left: cart* ($m_1$), $N = N_1 + N_2$. *Right: pendulum bob* ($m_2$), *with the unit vectors* $\hat e_\theta$ *(normal to the rod) and* $\hat e_r$ *(along the rod, away from the pin).*

**Results:**

$$
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

$$
\boxed{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}
$$

---

### 3. State-space representation

State variables $\mathbf x = [x,\ v,\ \theta,\ \omega]^T$ with $v = \dot x$, $\omega = \dot\theta$, input $u = F(t)$. The equations are linearized about the equilibrium $x = v = \theta = \omega = F = 0$ ($\sin\theta \approx \theta$, $\cos\theta \approx 1$, $\sin^2\theta \approx 0$, $\omega^2 \approx 0$):

```math
\begin{bmatrix}\dot x\\ \dot v\\ \dot\theta\\ \dot\omega\end{bmatrix}
=
\begin{bmatrix}
0 & 1 & 0 & 0\\
-\dfrac{k}{m_1} & 0 & \dfrac{m_2 g}{m_1} & 0\\
0 & 0 & 0 & 1\\
\dfrac{k}{m_1 l} & 0 & -\dfrac{(m_1+m_2)\thinspace g}{m_1 l} & 0
\end{bmatrix}
\begin{bmatrix}x\\ v\\ \theta\\ \omega\end{bmatrix}
+
\begin{bmatrix}0\\ \dfrac{1}{m_1}\\ 0\\ -\dfrac{1}{m_1 l}\end{bmatrix}
F(t),
\qquad
\begin{bmatrix}x\\ \theta\end{bmatrix}
=
\begin{bmatrix}1 & 0 & 0 & 0\\ 0 & 0 & 1 & 0\end{bmatrix}
\begin{bmatrix}x\\ v\\ \theta\\ \omega\end{bmatrix}
```

---

### 4. Control (LQR)

![LQR control of the cart and pendulum](example3_cart_pendulum/figures/lqr_control.gif)

*Top: LQR moves the cart to* $x_{\text{ref}} = 0.5$ *m and stops the swing. Middle: the same system without control. Both start from* $\theta(0) = 25^\circ$.

Without control the system oscillates forever (open-loop poles $\pm 6.28j$, $\pm 3.15j$). An LQR state-feedback controller is designed on the linear model of section 3 and tested on the nonlinear equations:

$$
F = -\mathbf K(\mathbf x - \mathbf x_{\text{ref}}) + k\thinspace x_{\text{ref}},
\qquad
\mathbf K = \texttt{lqr}(\mathbf A, \mathbf B, \mathbf Q, R)
$$

The term $k\thinspace x_{\text{ref}}$ holds the cart against the spring at the target. LQR design follows Ogata, *Modern Control Engineering*, Section 10-8 (see [References](#references)).

| | Value |
|---|---|
| Weights | $\mathbf Q = \mathrm{diag}(100,\ 1,\ 50,\ 1)$, $R = 0.1$ |
| Gain | $\mathbf K = [10.99,\ 16.31,\ -18.28,\ 0.41]$ |
| Closed-loop poles | $-2.87 \pm 6.62j$, $-1.01 \pm 2.93j$ |
| Swing settles ($\lvert\theta\rvert < 1^\circ$) | about 3.4 s |
| Largest force | 33.5 N |


---

### 5. MATLAB

#### Parameters of simulation

**Physical parameters**

| Name | Symbol | Meaning | Default | Unit |
|---|---|---|---|---|
| `m1` | $m_1$ | cart mass | 2 | kg |
| `m2` | $m_2$ | pendulum (bob) mass | 1 | kg |
| `l` | $l$ | rod length (massless rod) | 0.5 | m |
| `k` | $k$ | spring stiffness | 40 | N/m |
| `g` | $g$ | gravitational acceleration | 9.81 | m/s² |

**External force:** $F(t) = F_0\sin(\omega t)$

| Name | Symbol | Meaning | Default | Unit |
|---|---|---|---|---|
| `F0` | $F_0$ | force amplitude (0 = no force) | 5 | N |
| `w` | $\omega$ | force frequency | 4 | rad/s |

**Initial conditions and simulation** (the system starts at rest: $\dot x(0) = \dot\theta(0) = 0$)

| Name | Symbol | Meaning | Default | Unit |
|---|---|---|---|---|
| `x0` | $x(0)$ | initial cart position | 0 | m |
| `th0` | $\theta(0)$ | initial pendulum angle | 25 | deg |
| `tEnd` | $t_{\text{end}}$ | simulation time | 12 | s |


### References

- Prof. Dr. S. Kapucu, *ME 502 Advanced Dynamics* lecture notes, *Chapter 5.1: Lagrangian Examples*, slides 5–11.
- Dr. M. E. Kütük, *ME 523 Advanced Control System Analysis & Design* lecture notes, *Chapter 3: Modeling in the Time Domain* (state-space representation).
- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010, *Chapter 10: Control Systems Design in State Space*, Section 10-8 *Quadratic Optimal Regulator Systems* (LQR, Riccati equation).
- MathWorks, [`lqr`: Linear-Quadratic Regulator (LQR) design](https://www.mathworks.com/help/control/ref/lti.lqr.html), Control System Toolbox documentation.

---

## HW10: Spring block and pendulum (Hamilton and Lagrange)

*Derive the equations of motion of the system given in the figure using Hamilton's principle.* The Lagrange solution is given as well.

![HW10 figure](hw10_spring_block_pendulum/figures/problem.png)

![Animation of HW10](hw10_spring_block_pendulum/figures/animation.gif)

Coordinates (2 degrees of freedom, holonomic system with independent coordinates, so no Lagrange multipliers):

- $y$: downward displacement of the block from the unstretched spring position
- $\theta$: angle of the pendulum from the vertical

The rod is massless, the block moves only vertically, and there is no friction.

### Kinematics and energy

Position of the mass $m$ ($x$ to the right, $Y$ downwards):

$$
x_m = l\sin\theta, \qquad Y_m = y + l\cos\theta
$$

$$
v_m^2 = \dot x_m^2 + \dot Y_m^2 = \dot y^2 - 2 l\dot y\dot\theta\sin\theta + l^2\dot\theta^2
$$

$$
T = \tfrac12 (M+m)\dot y^2 - m l\dot y\dot\theta\sin\theta + \tfrac12 m l^2\dot\theta^2
$$

Datum: the horizontal line through the pivot when $y = 0$.

$$
V = \tfrac12 K y^2 - M g y - m g (y + l\cos\theta)
$$

### Solution 1: Hamilton's principle

$$
\delta\int_{t_1}^{t_2} (T - V)\,dt = 0, \qquad \delta y = \delta\theta = 0 \text{ at } t_1, t_2
$$

Variations:

$$
\delta T = \left[(M+m)\dot y - m l\dot\theta\sin\theta\right]\delta\dot y + \left[m l^2\dot\theta - m l\dot y\sin\theta\right]\delta\dot\theta - m l\dot y\dot\theta\cos\theta\,\delta\theta
$$

$$
\delta V = \left[K y - (M+m) g\right]\delta y + m g l\sin\theta\,\delta\theta
$$

Integrating the $\delta\dot y$ and $\delta\dot\theta$ terms by parts (the boundary terms vanish):

$$
\int_{t_1}^{t_2}\Big\lbrace -\big[(M+m)\ddot y - m l\ddot\theta\sin\theta - m l\dot\theta^2\cos\theta + K y - (M+m) g\big]\delta y - \big[m l^2\ddot\theta - m l\ddot y\sin\theta + m g l\sin\theta\big]\delta\theta \Big\rbrace dt = 0
$$

$\delta y$ and $\delta\theta$ are independent and arbitrary, so both brackets are zero.

### Solution 2: Lagrange's equation

With $L = T - V$ and no nonconservative forces, $\frac{d}{dt}\left(\frac{\partial L}{\partial\dot q}\right) - \frac{\partial L}{\partial q} = 0$.

For $q = y$:

$$
\frac{\partial L}{\partial\dot y} = (M+m)\dot y - m l\dot\theta\sin\theta, \qquad \frac{\partial L}{\partial y} = -K y + (M+m) g
$$

For $q = \theta$:

$$
\frac{\partial L}{\partial\dot\theta} = m l^2\dot\theta - m l\dot y\sin\theta, \qquad \frac{\partial L}{\partial\theta} = -m l\dot y\dot\theta\cos\theta - m g l\sin\theta
$$

### Equations of motion

Both methods give the same two coupled equations:

$$
\boxed{(M+m)\ddot y - m l\left(\ddot\theta\sin\theta + \dot\theta^2\cos\theta\right) + K y - (M+m) g = 0}
$$

$$
\boxed{l\ddot\theta - \ddot y\sin\theta + g\sin\theta = 0}
$$

Code: [`hw10_spring_block_pendulum`](hw10_spring_block_pendulum/).
