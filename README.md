# Brownian Motion in Three Dimensions

A C++17 simulation of a particle taking 65,536 random steps in three dimensions. The project also simulates fractional Brownian motion to explore how correlations between steps change the path.

<p align="center"><img src="figures/trajectory-3d.gif" width="650" alt="A growing three-dimensional Brownian path with blue circles marking the start and current position"></p>

## What is Brownian motion?

A particle suspended in a fluid moves erratically as surrounding molecules collide with it. Brownian motion models the accumulated effect of those collisions. Its increments over disjoint time intervals are independent, and the variance of each increment grows with the length of the interval.

In physics, this describes the diffusion of tracer particles. In finance, Brownian motion supplies the random shocks in models such as geometric Brownian motion for asset prices.

## Governing equations

For a particle starting at the origin with diffusion coefficient $D$, each position update is

$$
\mathbf{X}_{n+1}=\mathbf{X}_n+\sqrt{2D\,\Delta t}\,\mathbf{Z}_n,
\qquad \mathbf{Z}_n\sim\mathcal{N}(\mathbf{0},I_3).
$$

The solver draws a fresh Gaussian vector at each step. In three dimensions the mean square displacement is $\mathbb{E}[\|\mathbf{X}(t)\|^2]=6Dt$. The animation uses $D=1/2$ in model units.

For one-dimensional fractional Brownian motion, $\mathbb{E}[B_H(t)^2]=t^{2H}$. The Hurst exponent $H$ controls how increments correlate. The code uses Cholesky factorisation to compare $H=0.2$, $0.5$ and $0.8$. [View the comparison](figures/hurst-comparison.gif)

## Run

With a C++17 compiler, Python 3 and Make installed, run from the project folder:

```sh
python3 -m pip install -r requirements.txt
make figures
```

On Windows, use an x64 Visual Studio Developer Command Prompt:

```bat
cl /std:c++17 /O2 /EHsc src\brownian.cpp /Fe:brownian.exe
brownian.exe
py -m pip install -r requirements.txt
py render.py
```
