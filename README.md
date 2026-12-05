# ME 502 Advanced Dynamics: homework and example solutions

Solutions for ME 502 Advanced Dynamics (Gaziantep University, Prof. Dr. S. Kapucu). The solutions, with all equations, are in this file; MATLAB code and figures are in the matching folders.

## Contents

| Section | Topic | Methods | Folder |
|---|---|---|---|
| [Example 3](#example-3-spring-cart-and-pendulum-newton-and-lagrange) | Spring cart + pendulum (Lagrangian examples) | Newton, Lagrange, MATLAB animation | [`example3_cart_pendulum`](example3_cart_pendulum/) |

---

## Example 3: Spring cart and pendulum (Newton and Lagrange)

ME 502 Advanced Dynamics, lecture notes *Lagrangian examples* (Prof. Dr. S. Kapucu), Example 3, slides 5–11.

![Animation of Example 3](example3_cart_pendulum/figures/animation.gif)

*Simulation with the default parameters (first 10 s). Bottom:* $\ddot x$ *and* $\ddot\theta$ *from the Newton equations (blue) and the Lagrange equations (orange, dashed) lie on top of each other.*

### Problem

![Example 3, slide 5 of the lecture notes](example3_cart_pendulum/figures/problem_slide5.png)

*Lecture notes, Lagrangian examples, slide 5.*

A cart of mass $m_1$ is attached to a wall by a spring of stiffness $k$ and moves on a frictionless rail. A horizontal force $F(t)$ acts on the cart. A pendulum of mass $m_2$ hangs from a pin on the cart on a massless rod of length $l$. Wheel inertia is neglected.


The system has 2 degrees of freedom. Generalized coordinates:

- $x$: displacement of the cart from the unstretched spring position (positive to the right)
- $\theta$: angle of the pendulum from the vertical (positive to the right)

Axes: $x$ to the right ($\hat\imath$), $y$ up ($\hat\jmath$), $\hat k$ out of the page.

---

### 1. Lagrange method

#### 1.1 Positions

$$
\vec r_1 = x\thinspace\hat\imath \qquad\text{(cart, pin)}
$$

$$
\vec r_2 = (x + l\sin\theta)\thinspace\hat\imath - l\cos\theta\thinspace\hat\jmath \qquad\text{(pendulum bob)}
$$

The vector from the pin to $m_2$ is $\vec r_{2/\text{pin}} = l\sin\theta\thinspace\hat\imath - l\cos\theta\thinspace\hat\jmath$. Because the angle is measured from the vertical, the horizontal component uses $\sin$ and the vertical component uses $\cos$. The vertical component is negative because $m_2$ is below the pin.

#### 1.2 Velocities (chain rule)

$$
\vec v_1 = \dot x\thinspace\hat\imath, \qquad
\vec v_2 = (\dot x + l\dot\theta\cos\theta)\thinspace\hat\imath + l\dot\theta\sin\theta\thinspace\hat\jmath
$$

$$
v_2^2 = \dot x^2 + 2l\dot x\dot\theta\cos\theta + l^2\dot\theta^2(\cos^2\theta + \sin^2\theta)
= \dot x^2 + l^2\dot\theta^2 + 2l\dot x\dot\theta\cos\theta
$$

#### 1.3 Energies and the Lagrangian

$$
T = \frac{1}{2} m_1\dot x^2 + \frac{1}{2} m_2 v_2^2
= \frac{1}{2}(m_1+m_2)\dot x^2 + \frac{1}{2} m_2\left(l^2\dot\theta^2 + 2l\dot x\dot\theta\cos\theta\right)
$$

$$
V = \frac{1}{2} kx^2 + m_2 g l(1-\cos\theta)
$$

$$
L = T - V
$$

The cart's height does not change, so the potential energy of $m_1 g$ is constant and is left out of $V$.

#### 1.4 Generalized forces

The spring and gravity are in $V$. The only nonconservative force left is $F$, acting on the cart in the $\hat\imath$ direction:

$$
Q_x = F\thinspace\hat\imath\cdot\frac{\partial\vec r_1}{\partial x} = F, \qquad
Q_\theta = F\thinspace\hat\imath\cdot\frac{\partial\vec r_1}{\partial\theta} = 0
$$

The normal force $N$ is perpendicular to $\delta\vec r_1 = \delta x\thinspace\hat\imath$, so it does no work and does not enter the equations.

#### 1.5 The $x$ equation

$$
\frac{\partial L}{\partial\dot x} = (m_1+m_2)\dot x + m_2 l\dot\theta\cos\theta
$$

$$
\frac{d}{dt}\frac{\partial L}{\partial\dot x} = (m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta,
\qquad
\frac{\partial L}{\partial x} = -kx
$$

$$
\frac{d}{dt}\frac{\partial L}{\partial\dot x} - \frac{\partial L}{\partial x} = Q_x
\quad\Rightarrow\quad
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

#### 1.6 The $\theta$ equation

$$
\frac{\partial L}{\partial\dot\theta} = m_2 l^2\dot\theta + m_2 l\dot x\cos\theta
$$

$$
\frac{d}{dt}\frac{\partial L}{\partial\dot\theta} = m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta - m_2 l\dot x\dot\theta\sin\theta,
\qquad
\frac{\partial L}{\partial\theta} = -m_2 l\dot x\dot\theta\sin\theta - m_2 g l\sin\theta
$$

On subtraction the $m_2 l\dot x\dot\theta\sin\theta$ terms cancel:

$$
\boxed{m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0}
$$

---

### 2. Newton method

#### 2.1 Free-body diagrams

![Free-body diagrams of the cart and the pendulum bob](example3_cart_pendulum/figures/free_body_diagrams.png)

*Left: cart* ($m_1$), $N = N_1 + N_2$. *Right: pendulum bob* ($m_2$), *with the unit vectors* $\hat e_\theta$ *(normal to the rod) and* $\hat e_r$ *(along the rod, away from the pin).*


#### 2.2 Acceleration of $m_2$ (rigid-body formula)

From the lecture notes (*Dynamics of Rigid Body Kinematics*, slide 13):

$$
\vec a_2 = \vec a_o + \dot{\vec\omega}\times\vec r + \vec\omega\times(\vec\omega\times\vec r)
$$

| Term | Expression | Meaning |
|---|---|---|
| $\vec a_o$ | $\ddot x\thinspace\hat\imath$ | acceleration of the pin (cart) |
| $\vec r$ | $l\sin\theta\thinspace\hat\imath - l\cos\theta\thinspace\hat\jmath$ | vector from the pin to $m_2$ |
| $\vec\omega$ | $\dot\theta\thinspace\hat k$ | angular velocity of the rod |
| $\dot{\vec\omega}$ | $\ddot\theta\thinspace\hat k$ | angular acceleration of the rod |

Using the cross products $\hat k\times\hat\imath = \hat\jmath$ and $\hat k\times\hat\jmath = -\hat\imath$:

$$
\dot{\vec\omega}\times\vec r = l\ddot\theta\thinspace(\cos\theta\thinspace\hat\imath + \sin\theta\thinspace\hat\jmath) \qquad\text{(tangential)}
$$

$$
\vec\omega\times\vec r = l\dot\theta\thinspace(\cos\theta\thinspace\hat\imath + \sin\theta\thinspace\hat\jmath)
$$

$$
\vec\omega\times(\vec\omega\times\vec r) = l\dot\theta^2\thinspace(-\sin\theta\thinspace\hat\imath + \cos\theta\thinspace\hat\jmath) \qquad\text{(centripetal, toward the pin)}
$$

Summing all terms:

$$
\vec a_2 = \left(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta\right)\hat\imath +
\left(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta\right)\hat\jmath
$$

Check: differentiating $\vec v_2$ with respect to time gives the same result.

#### 2.3 Newton equations for each body

From the free-body diagrams in 2.1 (with rod tension $T$ acting along the rod):

| Equation | Body, axis | $\sum F = m a$ |
|---|---|---|
| A1 | cart, $x$ | $F - kx + T\sin\theta = m_1\ddot x$ |
| A2 | cart, $y$ | $N - m_1 g - T\cos\theta = 0$ |
| B1 | pendulum, $x$ | $-T\sin\theta = m_2(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta)$ |
| B2 | pendulum, $y$ | $T\cos\theta - m_2 g = m_2(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta)$ |

Unknowns: $\ddot x$, $\ddot\theta$, $T$, $N$. Because the cart does not move vertically, A2 only gives the normal force $N$.

#### 2.4 The $x$ equation: $(\text{A1}) + (\text{B1})$

The $T\sin\theta$ terms cancel (internal force, action and reaction):

$$
F - kx = m_1\ddot x + m_2\left(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta\right)
$$

$$
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

#### 2.5 The $\theta$ equation: $(\text{B1})\cos\theta + (\text{B2})\sin\theta$

$$
-T\sin\theta\thinspace\cos\theta + T\cos\theta\thinspace\sin\theta - m_2 g\sin\theta
= m_2\left(\ddot x\cos\theta + l\ddot\theta\cos^2\theta - l\dot\theta^2\sin\theta\thinspace\cos\theta + l\ddot\theta\sin^2\theta + l\dot\theta^2\sin\theta\thinspace\cos\theta\right)
$$

The $\dot\theta^2$ terms cancel and $\cos^2\theta + \sin^2\theta = 1$:

$$
-m_2 g\sin\theta = m_2\left(\ddot x\cos\theta + l\ddot\theta\right)
$$

Dividing by $m_2$:

$$
\boxed{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}
$$


---

### 3. Comparison

**$x$ equation:**

| Term | Newton | Lagrange | Ratio (L/N) |
|---|---|---|---|
| $\ddot x$ | $m_1+m_2$ | $m_1+m_2$ | 1 |
| $\ddot\theta$ | $m_2 l\cos\theta$ | $m_2 l\cos\theta$ | 1 |
| remaining | $kx - F - m_2 l\dot\theta^2\sin\theta$ | $kx - F - m_2 l\dot\theta^2\sin\theta$ | 1 |

**$\theta$ equation:**

| Term | Newton | Lagrange | Ratio (L/N) |
|---|---|---|---|
| $\ddot x$ | $\cos\theta$ | $m_2 l\cos\theta$ | $m_2 l$ |
| $\ddot\theta$ | $l$ | $m_2 l^2$ | $m_2 l$ |
| remaining | $g\sin\theta$ | $m_2 g l\sin\theta$ | $m_2 l$ |

**Turning one $\theta$ equation into the other.** Multiply the Newton equation by $m_2 l$, term by term:

$$
m_2 l\cdot\left(l\ddot\theta + \ddot x\cos\theta + g\sin\theta\right)
= m_2 l\cdot l\ddot\theta + m_2 l\cdot\ddot x\cos\theta + m_2 l\cdot g\sin\theta
= m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta
$$

$$
\underbrace{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}_{\text{Newton}}
\qquad\overset{\times\thinspace m_2 l}{\longrightarrow}\qquad
\underbrace{m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0}_{\text{Lagrange}}
$$

The other way, divide the Lagrange equation by $m_2 l$:

$$
\frac{m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta}{m_2 l}
= \frac{m_2 l^2}{m_2 l}\ddot\theta + \frac{m_2 l}{m_2 l}\ddot x\cos\theta + \frac{m_2 g l}{m_2 l}\sin\theta
= l\ddot\theta + \ddot x\cos\theta + g\sin\theta
$$

$$
\underbrace{m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0}_{\text{Lagrange}}
\qquad\overset{\div\thinspace m_2 l}{\longrightarrow}\qquad
\underbrace{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}_{\text{Newton}}
$$



### 4. Matrix form

```math
\begin{bmatrix} m_1+m_2 & m_2 l\cos\theta \\ m_2 l\cos\theta & m_2 l^2 \end{bmatrix}
\begin{bmatrix}\ddot x\\ \ddot\theta\end{bmatrix}
+
\begin{bmatrix} 0 & -m_2 l\sin\theta \\ 0 & 0\end{bmatrix}
\begin{bmatrix}\dot x^2\\ \dot\theta^2\end{bmatrix}
+
\begin{bmatrix} kx \\ m_2 g l\sin\theta\end{bmatrix}
=
\begin{bmatrix} F \\ 0\end{bmatrix}
```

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
- Prof. Dr. S. Kapucu, *ME 502 Advanced Dynamics* lecture notes, *Chapter 4.1: Dynamics of Rigid Body Kinematics*, slide 13.
