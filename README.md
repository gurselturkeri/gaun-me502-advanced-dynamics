# ME 502 Advanced Dynamics: homework and example solutions

Solutions for ME 502 Advanced Dynamics (Gaziantep University, Dr. S. Kapucu). The solutions, with all equations, are in this file; MATLAB code and figures are in the matching folders.

## Contents

| Section | Topic | Methods | Folder |
|---|---|---|---|
| [Example 3](#example-3-spring-cart-and-pendulum-newton-and-lagrange) | Spring cart + pendulum (Lagrangian examples) | Newton, Lagrange, MATLAB animation | [`example3_cart_pendulum`](example3_cart_pendulum/) |

The MATLAB code was tested with R2025b; the symbolic derivations need the Symbolic Math Toolbox. Change to the folder and type the file name:

```matlab
cd example3_cart_pendulum
example3_cart_pendulum
```

---

## Example 3: Spring cart and pendulum (Newton and Lagrange)

ME 502 Advanced Dynamics, lecture notes *Lagrangian examples* (Dr. S. Kapucu), Example 3, slides 5–11.

![Animation frame](example3_cart_pendulum/figures/animation_frame.png)

### Problem

A cart of mass $m_1$ is attached to a wall by a spring of stiffness $k$ and moves on a frictionless rail. A horizontal force $F(t)$ acts on the cart. A pendulum of mass $m_2$ hangs from a pin on the cart on a massless rod of length $l$. Wheel inertia is neglected.

```
   wall --[ k ]-- [ cart m1 ] --> F(t)      (frictionless rail)
                       |\
                       | \  l
                       |θ \
                           o m2
```

The system has 2 degrees of freedom. Generalized coordinates:

- $x$: displacement of the cart from the unstretched spring position (positive to the right)
- $\theta$: angle of the pendulum from the vertical (positive to the right)

Axes: $x$ to the right ($\hat\imath$), $y$ up ($\hat\jmath$), $\hat k$ out of the page.

### Result (both methods give this)

$$
(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F
$$

$$
l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0
\qquad\Longleftrightarrow\qquad
m_2 l^2\ddot\theta + m_2 l\ddot x\cos\theta + m_2 g l\sin\theta = 0
$$

The two forms of the second equation are the same equation; the right one is $m_2 l$ times the left one.

---

### 1. Lagrange method

#### 1.1 Positions

$$
\vec r_1 = x\,\hat\imath \qquad\text{(cart, pin)}
$$

$$
\vec r_2 = (x + l\sin\theta)\,\hat\imath - l\cos\theta\,\hat\jmath \qquad\text{(pendulum bob)}
$$

The vector from the pin to $m_2$ is $\vec r_{2/pin} = l\sin\theta\,\hat\imath - l\cos\theta\,\hat\jmath$. Because the angle is measured from the vertical, the horizontal component uses $\sin$ and the vertical component uses $\cos$. The vertical component is negative because $m_2$ is below the pin.

#### 1.2 Velocities (chain rule)

$$
\vec v_1 = \dot x\,\hat\imath, \qquad
\vec v_2 = (\dot x + l\dot\theta\cos\theta)\,\hat\imath + l\dot\theta\sin\theta\,\hat\jmath
$$

$$
v_2^2 = \dot x^2 + 2l\dot x\dot\theta\cos\theta + l^2\dot\theta^2(\cos^2\theta + \sin^2\theta)
= \dot x^2 + l^2\dot\theta^2 + 2l\dot x\dot\theta\cos\theta
$$

#### 1.3 Energies and the Lagrangian

$$
T = \tfrac12 m_1\dot x^2 + \tfrac12 m_2 v_2^2
= \tfrac12(m_1+m_2)\dot x^2 + \tfrac12 m_2\left(l^2\dot\theta^2 + 2l\dot x\dot\theta\cos\theta\right)
$$

$$
V = \tfrac12 kx^2 + m_2 g l(1-\cos\theta)
$$

$$
L = T - V
$$

The cart's height does not change, so the potential energy of $m_1 g$ is constant and is left out of $V$.

#### 1.4 Generalized forces

The spring and gravity are in $V$. The only nonconservative force left is $F$, acting on the cart in the $\hat\imath$ direction:

$$
Q_x = F\,\hat\imath\cdot\frac{\partial\vec r_1}{\partial x} = F, \qquad
Q_\theta = F\,\hat\imath\cdot\frac{\partial\vec r_1}{\partial\theta} = 0
$$

The normal force $N$ is perpendicular to $\delta\vec r_1 = \delta x\,\hat\imath$, so it does no work and does not enter the equations.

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
\;\Rightarrow\;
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

**Cart ($m_1$):** $F$ to the right, spring force $kx$ to the left, weight $m_1 g$ down, normal force $N$ up. The rod pulls the cart toward the pendulum:

$$
\vec T_{cart} = T(\sin\theta\,\hat\imath - \cos\theta\,\hat\jmath)
$$

**Pendulum bob ($m_2$):** rod force toward the pin, weight down:

$$
\vec T = T(-\sin\theta\,\hat\imath + \cos\theta\,\hat\jmath), \qquad \vec W_2 = -m_2 g\,\hat\jmath
$$

#### 2.2 Acceleration of $m_2$ (rigid-body formula)

Lecture notes *Dynamics of Rigid Body Kinematics*, slide 13:
$\vec a = \vec a_o + \dot{\vec\omega}\times\vec r + \vec\omega\times(\vec\omega\times\vec r)$.

Here $\vec a_o = \ddot x\,\hat\imath$ (the pin), $\vec\omega = \dot\theta\,\hat k$, $\dot{\vec\omega} = \ddot\theta\,\hat k$, and $\vec r = l\sin\theta\,\hat\imath - l\cos\theta\,\hat\jmath$ (from the pin to $m_2$).

Tangential term ($\hat k\times\hat\imath = \hat\jmath$, $\hat k\times\hat\jmath = -\hat\imath$):

$$
\dot{\vec\omega}\times\vec r = l\ddot\theta\,(\cos\theta\,\hat\imath + \sin\theta\,\hat\jmath)
$$

Centripetal term (toward the pin):

$$
\vec\omega\times\vec r = l\dot\theta\,(\cos\theta\,\hat\imath + \sin\theta\,\hat\jmath), \qquad
\vec\omega\times(\vec\omega\times\vec r) = l\dot\theta^2\,(-\sin\theta\,\hat\imath + \cos\theta\,\hat\jmath)
$$

Sum:

$$
\vec a_2 = \left(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta\right)\hat\imath
+ \left(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta\right)\hat\jmath
$$

Check: differentiating $\vec v_2$ with respect to time gives the same result.

#### 2.3 The four Newton equations

| Equation | Body, axis | Equation |
|---|---|---|
| A1 | cart, $x$ | $F - kx + T\sin\theta = m_1\ddot x$ |
| A2 | cart, $y$ | $N - m_1 g - T\cos\theta = 0$ |
| B1 | pendulum, $x$ | $-T\sin\theta = m_2(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta)$ |
| B2 | pendulum, $y$ | $T\cos\theta - m_2 g = m_2(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta)$ |

Unknowns: $\ddot x$, $\ddot\theta$, $T$, $N$. The right side of A2 is zero because the cart does not move vertically; this equation only gives $N$.

#### 2.4 The $x$ equation: A1 + B1

The $T\sin\theta$ terms cancel (internal force, action and reaction):

$$
F - kx = m_1\ddot x + m_2\left(\ddot x + l\ddot\theta\cos\theta - l\dot\theta^2\sin\theta\right)
$$

$$
\boxed{(m_1+m_2)\ddot x + m_2 l\ddot\theta\cos\theta - m_2 l\dot\theta^2\sin\theta + kx = F}
$$

#### 2.5 The $\theta$ equation: B1 $\cdot\cos\theta$ + B2 $\cdot\sin\theta$

This combination projects the equation of $m_2$ onto the direction perpendicular to the rod ($\hat e_\theta = \cos\theta\,\hat\imath + \sin\theta\,\hat\jmath$). $T$ acts along the rod, so it drops out:

$$
-T\sin\theta\cos\theta + T\cos\theta\sin\theta - m_2 g\sin\theta
= m_2\left(\ddot x\cos\theta + l\ddot\theta\cos^2\theta - l\dot\theta^2\sin\theta\cos\theta + l\ddot\theta\sin^2\theta + l\dot\theta^2\sin\theta\cos\theta\right)
$$

The $\dot\theta^2$ terms cancel and $\cos^2\theta + \sin^2\theta = 1$:

$$
-m_2 g\sin\theta = m_2\left(\ddot x\cos\theta + l\ddot\theta\right)
$$

Dividing by $m_2$:

$$
\boxed{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}
$$

| Term | Meaning |
|---|---|
| $l\ddot\theta$ | tangential acceleration of $m_2$ about the pin |
| $\ddot x\cos\theta$ | tangential component of the pin (cart) acceleration; this is how $F$ affects $\theta$ |
| $g\sin\theta$ | tangential component of gravity |

Multiplying by $\cos\theta$ and $\sin\theta$ and adding does not change the result. It is a rotation of axes: the determinant of the transformation is $\cos^2\theta + \sin^2\theta = 1$, so it can be undone for every $\theta$.

#### 2.6 What Newton gives in addition: $T$ and $N$

Projecting B1 and B2 onto the rod direction:

$$
T = m_2\left(g\cos\theta + l\dot\theta^2 - \ddot x\sin\theta\right)
$$

Combining A2 and B2 (or writing the $y$ equation of the whole system):

$$
N - m_1 g - m_2 g = m_2\,a_{2y}
\;\Rightarrow\;
N = (m_1+m_2)g + m_2\left(l\ddot\theta\sin\theta + l\dot\theta^2\cos\theta\right)
$$

There is no $\ddot x$ in this equation, because a horizontal acceleration cannot enter the $y$ equation. Check: with the pendulum at rest hanging straight down, $N = (m_1+m_2)g$.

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
\quad\xrightarrow{\;\times\, m_2 l\;}\quad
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
\quad\xrightarrow{\;\div\, m_2 l\;}\quad
\underbrace{l\ddot\theta + \ddot x\cos\theta + g\sin\theta = 0}_{\text{Newton}}
$$

Since $m_2 l \neq 0$ and the right-hand side is zero ($m_2 l\cdot 0 = 0$), multiplying or dividing does not change the solution: both forms give the same $\ddot\theta$ for the same $x$, $\theta$, $\ddot x$.

- The $x$ equation is identical in both methods.
- In the $\theta$ equation every term is scaled by the same factor $m_2 l$. Newton gives the tangential force balance of $m_2$ (units m/s²); Lagrange gives the moment balance about the pin (units N·m).
- Physically the two results are the same and give the same $x(t)$ and $\theta(t)$.

| Topic | Lagrange | Newton |
|---|---|---|
| What is written | $T$ and $V$ (scalars) | $\sum\vec F = m\vec a$ for each body |
| Acceleration | not needed, $v_2^2$ is enough | $\vec a_2$ is needed |
| Unknowns | 2 ($\ddot x$, $\ddot\theta$) | 4 ($\ddot x$, $\ddot\theta$, $T$, $N$) |
| Internal forces | do not appear | $T$ and $N$ are found |

---

### 4. Matrix form and the sign error on slide 11

$$
\begin{bmatrix} m_1+m_2 & m_2 l\cos\theta \\ m_2 l\cos\theta & m_2 l^2 \end{bmatrix}
\begin{bmatrix}\ddot x\\ \ddot\theta\end{bmatrix}
+
\begin{bmatrix} 0 & -m_2 l\sin\theta \\ 0 & 0\end{bmatrix}
\begin{bmatrix}\dot x^2\\ \dot\theta^2\end{bmatrix}
+
\begin{bmatrix} kx \\ m_2 g l\sin\theta\end{bmatrix}
=
\begin{bmatrix} F \\ 0\end{bmatrix}
$$

> **Note:** On slide 11 the entry of the second matrix is written as $+m_2 l\sin\theta$. The correct entry is $-m_2 l\sin\theta$. The scalar equation on the same slide is correct.

$$
\det M = m_2 l^2\left(m_1 + m_2\sin^2\theta\right) > 0
$$

---

### 5. MATLAB

[`example3_cart_pendulum/example3_cart_pendulum.m`](example3_cart_pendulum/example3_cart_pendulum.m):

1. Derives the Lagrange equations symbolically.
2. Derives the Newton equations symbolically (the acceleration of $m_2$ from the rigid-body formula).
3. Compares the two results term by term in a table, shows the $\theta$ equation converted both ways (Newton $\times\, m_2 l$ = Lagrange, Lagrange $\div\, m_2 l$ = Newton) and checks that they are equal.
4. Solves the equations with `ode45` and computes $T$ and $N$.
5. Animates the system (cart, spring, pendulum, $F$ and $T$ arrows, $x(t)$ and $\theta(t)$ plots).

```matlab
example3_cart_pendulum                       % default values
example3_cart_pendulum('F0',0,'th0',60)      % no force, release from 60°
example3_cart_pendulum('m1',5,'k',100)       % change cart mass and spring stiffness
example3_cart_pendulum('speed',0.5)          % play at half speed
example3_cart_pendulum('save',true)          % save example3_cart_pendulum.avi
r = example3_cart_pendulum('show',false);    % compute only, return results
```

#### Parameters

Every parameter is given as a name–value pair, e.g. `example3_cart_pendulum('m2',2,'l',1)`. Parameters that are not given keep their default values.

**Physical parameters**

| Name | Symbol | Meaning | Default | Unit |
|---|---|---|---|---|
| `m1` | $m_1$ | cart mass | 2 | kg |
| `m2` | $m_2$ | pendulum (bob) mass | 1 | kg |
| `l` | $l$ | rod length (massless rod) | 0.5 | m |
| `k` | $k$ | spring stiffness | 40 | N/m |
| `g` | $g$ | gravitational acceleration | 9.81 | m/s² |

**External force** $F(t) = F_0\sin(\omega t)$

| Name | Symbol | Meaning | Default | Unit |
|---|---|---|---|---|
| `F0` | $F_0$ | force amplitude (0 = no force) | 5 | N |
| `w` | $\omega$ | force frequency | 4 | rad/s |

**Initial conditions and simulation** (the system starts at rest: $\dot x_0 = \dot\theta_0 = 0$)

| Name | Symbol | Meaning | Default | Unit |
|---|---|---|---|---|
| `x0` | $x(0)$ | initial cart position | 0 | m |
| `th0` | $\theta(0)$ | initial pendulum angle | 25 | deg |
| `tEnd` | | simulation time | 12 | s |

**Animation and output**

| Name | Meaning | Default |
|---|---|---|
| `fps` | animation frame rate [frames/s] | 30 |
| `speed` | playback speed factor (0.5 = half speed) | 1 |
| `show` | show the animation window | `true` |
| `save` | save the animation as a video | `false` |
| `file` | video file name | `'example3_cart_pendulum.avi'` |

**Returned structure** `r`

| Field | Content |
|---|---|
| `t` | time vector [s] |
| `x`, `xd` | cart position [m] and velocity [m/s] |
| `th`, `thd` | pendulum angle [rad] and angular velocity [rad/s] |
| `T` | rod force [N] |
| `N` | normal force on the cart [N] |
| `EOM` | symbolic equations of motion (Lagrange) |
| `same_as_newton` | `true` if the Newton and Lagrange equations were shown to be equal |

Record the video in MATLAB with a display. In `matlab -batch` mode some frames can show broken, dashed-looking lines.

[`example3_cart_pendulum/example3_solution_page_tr.html`](example3_cart_pendulum/example3_solution_page_tr.html): an interactive web page of the same solution, with a simulation (opens in a browser; the page is in Turkish).

### References

- `notes/6_Bölüm 5_1 Lagrangian examples.pdf`, slides 5–11 (`1_merged.pdf` pp. 204–210)
- `notes/4_Bölüm 4_1 Dynamics of Rigid Body Kinematics.pdf`, slides 13 and 22 (`1_merged.pdf` pp. 102 and 111)
