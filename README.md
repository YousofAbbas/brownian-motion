# Brownian Motion

A C++17 simulation of a particle diffusing in three dimensions. The project traces one Brownian path, then uses fractional Brownian motion to investigate how correlations between successive steps affect the roughness of a trajectory.

## Governing Equation

A small particle suspended in a fluid moves erratically as surrounding molecules strike it. Brownian motion models the accumulated displacement over many collisions. The same process describes tracer diffusion in physics and supplies the random fluctuations in financial models such as geometric Brownian motion.

For a particle diffusing freely from the origin, the position update over a time interval $\Delta t$ is

$$
\mathbf{X}_{n+1}=\mathbf{X}_n+\sqrt{2D\Delta t}\,\mathbf{Z}_n,
\qquad \mathbf{Z}_n\sim\mathcal{N}(\mathbf{0},I_3).
$$

Here $D$ is the diffusion coefficient. Each step uses three independent standard normal draws, one for each coordinate. The mean displacement is zero, but the mean squared distance from the origin grows with time. In three dimensions,

$$
\mathbb{E}\!\left[\|\mathbf{X}(t)\|^2\right]=6Dt.
$$

## Three-Dimensional Trajectory

<p align="center"><img src="figures/trajectory-3d-reframed.gif" width="650" alt="A three-dimensional Brownian trajectory growing from its starting point"></p>

<p align="center"><i>One path over a unit time interval. The blue circles mark the starting point and the current position.</i></p>

The simulation takes 65,536 steps with $D=1/2$ in model units. The particle can double back towards its starting point at any step. The linear growth in squared distance describes an average over many paths.

## Fractional Brownian Motion

The second experiment compares one-dimensional paths with Hurst exponents $H=0.2$, $0.5$ and $0.8$. At $H=0.2$, successive increments are negatively correlated and the path frequently reverses direction. At $H=0.8$, increments are positively correlated and longer trends emerge. The middle case, $H=0.5$, recovers ordinary Brownian motion. [View the three paths side by side](figures/hurst-comparison.gif)

## Numerical Method

For each $H$, the code builds the covariance matrix of 512 equally spaced increments and computes its Cholesky factor. Multiplying this factor by a vector of independent Gaussian draws produces the correlated increments. Their cumulative sum gives the path. All three cases use the same underlying draws within each trial.

The simulation averages the squared displacement over 1,024 paths for each $H$ and compares it with the theoretical scaling law

$$
\mathbb{E}[B_H(t)^2]=t^{2H}.
$$

On logarithmic axes the predicted slopes are $0.4$, $1.0$ and $1.6$. [View the scaling comparison](figures/scaling.png)

## Build and Reproduce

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

The C++ program writes the trajectories and ensemble averages to `output/`. The Python renderer reads these files and generates the figures and animations in `figures/`.
