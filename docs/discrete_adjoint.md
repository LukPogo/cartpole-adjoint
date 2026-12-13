# Discrete adjoint for the implicit Euler (BDF1) scheme

The gradient is derived **directly from the discrete model** used in the simulation (*discretize-then-differentiate*), not by discretizing the continuous adjoint equations. It is therefore the exact gradient of the discrete cost, up to the Newton tolerance and round-off.

## 1. Model

Planar multibody system in absolute coordinates, $n = 9$ coordinates, $m = 6$ constraints:

```math
M\ddot q + \Phi_q(q)^{\mathsf T}\lambda = Q(u), \qquad \Phi(q) = 0,
```

```math
q = [\,x_1;\ y_1;\ \varphi_1;\ x_2;\ y_2;\ \varphi_2;\ x_3;\ y_3;\ \varphi_3\,], \qquad Q(u) = Q_{\text{grav}} + Q_u\,u,
```

where $M$ is constant and diagonal and $`Q_u`$ selects the cart coordinate $`x_1`$. The geometric stiffness block is

```math
K(q, \lambda) = \frac{\partial}{\partial q}\Big(\Phi_q(q)^{\mathsf T}\lambda\Big).
```

## 2. Conventions

- Nodes $`t_k`$, $`k = 0,\dots,N`$, carry the state $`z_k`$. Intervals $`[t_k, t_{k+1})`$, $`k = 0,\dots,N-1`$, carry the control $`u_k`$ (zero-order hold), the step residual $`\mathbb{F}_k`$, the adjoint $`p_k`$ and the Jacobians $`A_k, B_k, C_k`$.
- **The index denotes membership, not the evaluation point**: interval objects carry the index of the left end; where they are evaluated follows from their arguments.
- $`z_0`$ is given and consistent with the constraints.

## 3. Discrete dynamics

State vector:

```math
z_k = [\,q_k;\ v_k;\ a_k;\ \lambda_k\,] \in \mathbb{R}^{3n+m}.
```

Implicit Euler applied to the position-level (index-3) DAE:

```math
\mathbb{F}_k(z_k, z_{k+1}, u_k) =
\begin{bmatrix}
q_{k+1} - q_k - h\,v_{k+1} \\
v_{k+1} - v_k - h\,a_{k+1} \\
M a_{k+1} + \Phi_q(q_{k+1})^{\mathsf T}\lambda_{k+1} - Q(u_k) \\
\Phi(q_{k+1})
\end{bmatrix} = 0.
```

Each step is solved with Newton–Raphson, $`A_k^{(\nu)}\Delta z^{(\nu)} = -\mathbb{F}_k^{(\nu)}`$, starting from $`z_{k+1}^{(0)} = z_k`$, with the mixed stopping criterion $`\Vert \Delta z\Vert < \varepsilon(1 + \Vert z_{k+1}\Vert)`$, $`\Vert \mathbb{F}_k\Vert < \varepsilon`$, $`\varepsilon = 10^{-6}`$.

Jacobians of the residual:

```math
A_k = \frac{\partial \mathbb{F}_k}{\partial z_{k+1}} =
\begin{bmatrix}
I & -hI & 0 & 0 \\
0 & I & -hI & 0 \\
K(q_{k+1}, \lambda_{k+1}) & 0 & M & \Phi_q(q_{k+1})^{\mathsf T} \\
\Phi_q(q_{k+1}) & 0 & 0 & 0
\end{bmatrix},
```

```math
B_k = \frac{\partial \mathbb{F}_k}{\partial z_k} =
\begin{bmatrix}
-I & 0 & 0 & 0 \\
0 & -I & 0 & 0 \\
0 & 0 & 0 & 0 \\
0 & 0 & 0 & 0
\end{bmatrix},
\qquad
C_k = \frac{\partial \mathbb{F}_k}{\partial u_k} =
\begin{bmatrix} 0 \\ 0 \\ -Q_u \\ 0 \end{bmatrix}.
```

The same matrix $`A_k`$ serves as the Newton iteration matrix and as the system matrix of the adjoint step.

## 4. Cost

Right-rectangle quadrature, consistent with BDF1 (the running cost is evaluated at $`z_{k+1}`$):

```math
J = h\sum_{k=0}^{N-1} l(z_{k+1}, u_k) + S(z_N),
```

```math
l = \tfrac12 b_{\varphi 2}\big(\varphi_2 - \tfrac{\pi}{2}\big)^2 + \tfrac12 b_{\varphi 3}\big(\varphi_3 - \tfrac{\pi}{2}\big)^2 + \tfrac12 b_u\,u_k^2,
```

```math
S = \tfrac12 \bar b_{\varphi 2}\big(\varphi_{2,N} - \tfrac{\pi}{2}\big)^2 + \tfrac12 \bar b_{\varphi 3}\big(\varphi_{3,N} - \tfrac{\pi}{2}\big)^2
+ \tfrac12 \bar b_{x1}\,x_{1,N}^2 + \tfrac12 \bar b_{v1}\,\dot x_{1,N}^2 + \tfrac12 \bar b_{v2}\,\dot\varphi_{2,N}^2 + \tfrac12 \bar b_{v3}\,\dot\varphi_{3,N}^2 .
```

$S$ depends only on $`q_N`$ and $`v_N`$. The weights follow Bryson's rule ($`1/\text{tolerance}^2`$).

## 5. Adjoint equations

Augmented functional:

```math
\bar J = \sum_{k=0}^{N-1}\Big[h\,l(z_{k+1}, u_k) + p_k^{\mathsf T}\mathbb{F}_k\Big] + S(z_N).
```

Taking the variation, shifting the terms in $`\delta z_k`$ to $`\delta z_{k+1}`$ ($`\delta z_0 = 0`$) and requiring the coefficients of every $`\delta z_{k+1}`$ to vanish gives the backward recursion

```math
A_k^{\mathsf T}p_k = -h\left(\frac{\partial l_k}{\partial z_{k+1}}\right)^{\mathsf T} - B_{k+1}^{\mathsf T}p_{k+1}, \qquad k = N-1,\dots,0,
```

with the terminal condition introduced through a fictitious $`p_N`$:

```math
p_N = -\left(\frac{\partial S}{\partial z_N}\right)^{\mathsf T}\quad(\text{blocks } q, v).
```

This is valid because $`B^{\mathsf T}`$ transfers only the $q$ and $v$ blocks and $S$ depends only on $`q_N, v_N`$.

The gradient of the reduced cost $`\hat J(u) = J(z(u), u)`$:

```math
\nabla_{u_k}\hat J = h\,\frac{\partial l_k}{\partial u_k} + C_k^{\mathsf T}p_k = h\,b_u\,u_k - Q_u^{\mathsf T}p^a_k .
```

Structure:

- $`B_{k+1}^{\mathsf T}p_{k+1} = [-p^q_{k+1};\ -p^v_{k+1};\ 0;\ 0]`$: only $p^q$ and $p^v$ propagate backward; $p^a$ and $`p^\lambda`$ are local to the step.
- One adjoint step is a single linear solve with $`A_k^{\mathsf T}`$, while a forward step needs several Newton iterations. Hence one backward sweep costs about 0.32 of a forward simulation.

## 6. Verification

`tests/test_gradient_functional.cpp` compares $`\nabla_u\hat J`$ with central finite differences in every $`u_k`$ (step $`\zeta = 10^{-3}`$, random $u$, all weights different, horizon 0.2 s, $h = 10^{-3}$). Criterion: $`\max_k|E_k| / \max_k|\nabla_{u_k}\hat J| \le 10^{-6}`$; observed $`\sim 10^{-9}`$. Errors in indices, signs or a missing term gave relative errors of $10^{-2}$ to $1$.