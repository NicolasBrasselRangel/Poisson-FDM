## Poisson-FDM
## Finite Difference Method for Poisson's Equation

This project uses a finite difference method implemented in MATLAB to solve the Poisson equation

$$
-\Delta u = f \quad \text{in } \Omega
$$

in two dimensions with Dirichlet boundary conditions

$$
u = g \quad \text{on } \partial \Omega.
$$

$f$ can explicitly depend on the time $t$ and the changing solutions are presented visually. 

## Discretization

A grid is used with spacing $h = \Delta x = \Delta y $, and the solution is approximated at discrete grid points. For an interior grid point $(i, j)$, the Laplacian is approximated using a 5-point stencil:

$$
-\Delta u_{i,j}
\approx
\frac{-u_{i+1,j} - u_{i-1,j} - u_{i,j+1} - u_{i,j-1} + 4u_{i,j}}{h^2}.
$$

Rearranging gives the finite difference equation:

$$
4u_{i,j}-u_{i+1,j} - u_{i-1,j} - u_{i,j+1} - u_{i,j-1} = h^2 f_{i,j}.
$$

If a neighbor of $(i,j)$ lies on the boundary, its boundary value is moved to the right-hand side.

## Linear System

All unknown interior grid values are collected into a vector $u$.
The known right-hand side source terms are collected in a vector $f$.
Known boundary values are stored in a vector $g$.

This results in the linear system:

$$
A u = R g + h^2 f,
$$

where:

* $A$ is the sparse discrete Laplacian matrix,
* $R$ maps boundary values into the correct interior equations,
* $g$ contains the Dirichlet boundary values.

Solving this system gives the numerical approximation of $u$ on the grid.

## Implementation

The MATLAB program displays the solution from time $T_S=0$ to time $T_E=1$ on a 2D grid using different colours for the values of the solution.
