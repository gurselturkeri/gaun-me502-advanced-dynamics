# ME 502 Advanced Dynamics: homework and example solutions

Solutions for ME 502 Advanced Dynamics (Gaziantep University, Prof. Dr. S. Kapucu). The equations of motion are in this file; MATLAB code and figures are in the matching folders.

## Contents

| Section | Topic | Methods | Folder |
|---|---|---|---|
| [Example 3](#example-3-spring-cart-and-pendulum-newton-and-lagrange) | Spring cart + pendulum (Lagrangian examples) | Newton, Lagrange, MATLAB animation | [`example3_cart_pendulum`](example3_cart_pendulum/) |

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

A system is represented in state space by

$$
\boxed{\dot{\mathbf x} = \mathbf A\mathbf x + \mathbf B\mathbf u}\quad\text{(state equation)},
\qquad
\boxed{\mathbf y = \mathbf C\mathbf x + \mathbf D\mathbf u}\quad\text{(output equation)}
$$

where $\mathbf x$ is the state vector, $\mathbf u$ the input vector, $\mathbf y$ the output vector, $\mathbf A$ the system matrix, $\mathbf B$ the input matrix, $\mathbf C$ the output matrix and $\mathbf D$ the feedforward matrix.

#### 3.1 Equations of motion

From the Lagrange equations (section 1):

$$
(m_1+m_2)\frac{d^2x}{dt^2} + m_2 l\cos\theta\thinspace\frac{d^2\theta}{dt^2} - m_2 l\sin\theta\left(\frac{d\theta}{dt}\right)^2 + kx = F(t)
$$

$$
m_2 l\cos\theta\thinspace\frac{d^2x}{dt^2} + m_2 l^2\frac{d^2\theta}{dt^2} + m_2 g l\sin\theta = 0
$$

#### 3.2 Selecting the state variables

The system is of 4th order (two second-order equations), so 4 state variables are needed. With

$$
\frac{d^2x}{dt^2} = \frac{dv}{dt}, \qquad \frac{d^2\theta}{dt^2} = \frac{d\omega}{dt}
$$

select $x$, $v$, $\theta$ and $\omega$ as state variables, and $u = F(t)$ as the input.

#### 3.3 State equations (nonlinear)

Solving the two equations of motion for $dv/dt$ and $d\omega/dt$:

$$
\frac{dx}{dt} = +v
$$

$$
\frac{dv}{dt} = \frac{-kx + m_2 l\omega^2\sin\theta + m_2 g\sin\theta\cos\theta + F(t)}{m_1 + m_2\sin^2\theta}
$$

$$
\frac{d\theta}{dt} = +\omega
$$

$$
\frac{d\omega}{dt} = \frac{kx\cos\theta - m_2 l\omega^2\sin\theta\cos\theta - (m_1+m_2)\thinspace g\sin\theta - F(t)\cos\theta}{l\left(m_1 + m_2\sin^2\theta\right)}
$$

#### 3.4 Linear approximation

Linearized about the equilibrium $x = v = \theta = \omega = F = 0$ using $\sin\theta \approx \theta$, $\cos\theta \approx 1$, $\sin^2\theta \approx 0$, $\omega^2 \approx 0$:

$$
\frac{dx}{dt} = +v
$$

$$
\frac{dv}{dt} = -\frac{k}{m_1}x + \frac{m_2 g}{m_1}\theta + \frac{1}{m_1}F(t)
$$

$$
\frac{d\theta}{dt} = +\omega
$$

$$
\frac{d\omega}{dt} = +\frac{k}{m_1 l}x - \frac{(m_1+m_2)\thinspace g}{m_1 l}\theta - \frac{1}{m_1 l}F(t)
$$

#### 3.5 Vector-matrix form

State equation, $\dot{\mathbf x} = \mathbf A\mathbf x + \mathbf B u$:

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
F(t)
```

Output equation, $\mathbf y = \mathbf C\mathbf x + \mathbf D u$, with the cart position and the pendulum angle as outputs:

```math
\begin{bmatrix}x\\ \theta\end{bmatrix}
=
\begin{bmatrix}1 & 0 & 0 & 0\\ 0 & 0 & 1 & 0\end{bmatrix}
\begin{bmatrix}x\\ v\\ \theta\\ \omega\end{bmatrix}
+
\begin{bmatrix}0\\ 0\end{bmatrix}F(t)
```

---

### 4. MATLAB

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
