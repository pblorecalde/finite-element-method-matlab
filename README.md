# Finite Element Method in MATLAB: Linear and Quadratic Elements

This project applies the finite element method (FEM) to a one-dimensional boundary value problem. I used the Galerkin formulation to assemble and solve the resulting linear systems, comparing piecewise-linear (P1) and piecewise-quadratic (P2) approximations. The analytical solution is available, so the numerical errors can be evaluated directly.

The work was developed for the **Advanced Numerical Methods** course of the Master's programme in Advanced Physics at **UNED (2025–2026)**.

## Problem formulation

The problem is defined on the interval $[0,1]$:

$$
u''(x)+u(x)+x=0,\qquad 0<x<1,
$$

with boundary conditions

$$
u(0)=0,\qquad u'(1)=0.
$$

The first condition is imposed directly at the left endpoint (Dirichlet), while the second is a natural Neumann boundary condition. The analytical solution used to check the numerical approximations is

$$
u(x)=\frac{\sin x}{\cos 1}-x.
$$

## Numerical method

Multiplying the differential equation by a test function $v$, integrating by parts and applying the boundary conditions gives the weak formulation

$$
\int_0^1 u'(x)v'(x)\,dx-\int_0^1 u(x)v(x)\,dx
=\int_0^1 x\,v(x)\,dx.
$$

The interval is divided into uniform finite elements. The approximation is written in terms of local shape functions and assembled into the global system

$$KU=F.$$

In the scripts, the **global stiffness matrix $K$ and load vector $F$ are assembled element by element**. The degree of freedom at $x=0$ is removed to enforce the Dirichlet condition; the natural condition at $x=1$ is accounted for by the weak formulation. The system is then solved with an **explicit implementation of Gaussian elimination with partial pivoting** (`gauss_pp`), without using MATLAB's built-in linear-system solver.

### Linear interpolation (P1)

Each element has two endpoint nodes and linear shape functions. For a uniform element of length $h$, the element matrix is

$$
K^{(e)}=\frac{1}{h}
\begin{pmatrix}1&-1\\-1&1\end{pmatrix}
-\frac{h}{6}
\begin{pmatrix}2&1\\1&2\end{pmatrix}.
$$

The element load vector is evaluated analytically. I considered meshes with **4 and 8 elements**.

### Quadratic interpolation (P2)

Each element has three nodes (the two endpoints and the midpoint). The quadratic shape functions are defined on the reference interval $[-1,1]$:

$$
N_1(\xi)=\frac{\xi(\xi-1)}{2},\qquad
N_2(\xi)=1-\xi^2,\qquad
N_3(\xi)=\frac{\xi(\xi+1)}{2}.
$$

The implementation uses a **two-point Gauss quadrature** to evaluate the element load vector and an analytical expression for the P2 element matrix. Element connectivity and the global matrix are assembled explicitly. I considered meshes with **2 and 4 elements**. In these cases the solution is also reconstructed inside each element using the quadratic shape functions, rather than connecting nodal values with straight lines.

## Results

For each discretisation, the scripts print the global matrix $K$, load vector $F$, nodal unknowns $U$, and a table comparing the approximate and analytical solution at every node. They also plot the solutions.

The error reported below is the **maximum absolute error at the mesh nodes**:

$$E_{\mathrm{nodes}}=\max_i|u_h(x_i)-u(x_i)|.$$

| Approximation | Elements | Free degrees of freedom | Maximum nodal error |
|---|---:|---:|---:|
| Linear P1 | 4 | 4 | $4.7742\times10^{-3}$ |
| Linear P1 | 8 | 8 | $1.2105\times10^{-3}$ |
| Quadratic P2 | 2 | 4 | $2.2160\times10^{-4}$ |
| Quadratic P2 | 4 | 8 | $1.5499\times10^{-5}$ |

These values are obtained from the same four discretisations as in the coursework. The errors decrease when the mesh is refined. In this example, quadratic interpolation is more accurate than linear interpolation for the discretisations studied, including when comparing systems with the same number of unknowns.

### Linear elements

**P1, 4 elements**

![P1 approximation with 4 elements](figures/p1_4_elements.png)

**P1, 8 elements**

![P1 approximation with 8 elements](figures/p1_8_elements.png)

### Quadratic elements

**P2, 2 elements**

![P2 approximation with 2 elements](figures/p2_2_elements.png)

**P2, 4 elements**

![P2 approximation with 4 elements](figures/p2_4_elements.png)

The P2 figures show the reconstructed piecewise-quadratic approximation. This is useful when comparing the shape of the approximate solution with the analytical curve.

## Files and execution

```text
finite-element-method-matlab/
├── README.md
├── fem_p1_4_elements.m
├── fem_p1_8_elements.m
├── fem_p2_2_elements.m
├── fem_p2_4_elements.m
└── figures/
    ├── p1_4_elements.png
    ├── p1_8_elements.png
    ├── p2_2_elements.png
    └── p2_4_elements.png
```

Open the project directory in **MATLAB** or **GNU Octave** and run the scripts individually:

```matlab
fem_p1_4_elements
fem_p1_8_elements
fem_p2_2_elements
fem_p2_4_elements
```

Each script uses the mesh specified in the original assignment. The P1 scripts share the same implementation with different values of `n`; the P2 scripts implement the two discretisations separately. No specialised toolbox is required by the code.

## Conclusions

The results show how both mesh refinement and interpolation order affect the accuracy of a finite element approximation. The nodal error falls when increasing the number of elements in either method. For the cases considered, quadratic elements provide a smaller nodal error with fewer elements and, in some comparisons, with the same number of free degrees of freedom.

The analytical solution makes it possible to check the nodal approximations directly. The comparison also highlights why the quadratic solution must be reconstructed within each element to display its actual shape.

*Academic coursework, Advanced Numerical Methods — UNED, 2025–2026.*
