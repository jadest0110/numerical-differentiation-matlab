# Numerical Differentiation in MATLAB

An undergraduate numerical analysis project comparing real-axis finite differences with complex-variable differentiation. The emphasis is on numerical accuracy, floating-point stability, and the trade-off between discretization and roundoff errors.

## Objectives and methods

- **Forward finite difference:** estimate the first derivative using real function evaluations and examine the competition between $O(h)$ truncation error and $O(\epsilon_{\mathrm{mach}}/h)$ roundoff amplification.
- **Complex-step approximation:** estimate the first derivative of an analytic function that is real-valued on the real axis, using $\frac{\mathrm{Im}(f(x+ih))}{h}$. This has $O(h^2)$ truncation error and avoids subtracting nearly equal real function values.
- **Cauchy–FFT differentiation:** sample an analytic function on a circular contour, recover normalized Fourier coefficients via FFT, and compute derivatives of orders zero through a requested maximum order (less than the number of samples).
- **Fifth-derivative central finite difference:** compare a second-order-accurate six-point stencil against the contour-based method and investigate the effect of $h^{-5}$ roundoff amplification.

The Cauchy–FFT implementation uses the approximation

$$
f^{(n)}(z_0) \approx \frac{n!}{Nr^n}\sum_{k=0}^{N-1}f(z_0+r e^{2\pi i k/N}) e^{-2\pi i kn/N}.
$$

The FFT evaluates the discrete Fourier coefficients efficiently; the solver applies the appropriate factorial and radius scaling and checks basic input constraints.

## Numerical experiments and selected results

All numerical values below come from the original MATLAB coursework report, not a new MATLAB execution of this portfolio adaptation.

### 1. First-derivative comparison

The derivative of $f(x)=\sin(x)$ is evaluated at $x=\pi/4$ over 100 logarithmically spaced step sizes between $10^{-16}$ and $10^{-1}$.

| Method | Best sampled step size | Minimum absolute error |
| --- | ---: | ---: |
| Forward finite difference | 1.8738e-9 | 5.2869e-10 |
| Complex-step | 1.0000e-16 | 0 (in floating-point arithmetic) |

The finite-difference error exhibits a U-shaped pattern as truncation error and cancellation dominate different step-size regimes. The complex-step method reaches the floating-point accuracy limit for this example; a reported zero error does not imply exact arithmetic.

### 2. High-order derivatives via Cauchy–FFT

The solver is first validated on $f(z)=e^z$, whose derivatives at zero are all one. The reported real-part absolute errors for orders 0 through 5 are at most 7.0610e-14.

The main benchmark is $f(z)=e^z/(\sin^3 z+\cos^3 z)$, with exact fifth derivative $f^{(5)}(0)=-164$. Two contour radii and four sample counts are compared.

| Contour points N | Absolute error (r = 0.3) | Absolute error (r = 0.4) |
| ---: | ---: | ---: |
| 16 | 2.2192e-5 | 2.2142e-3 |
| 32 | 1.9611e-12 | 4.6122e-8 |
| 64 | 1.7906e-12 | 1.1369e-13 |
| 128 | 2.8422e-13 | 1.1369e-13 |

Increasing the number of contour points reduces discretization error until finite-precision effects dominate. The contour radius also affects both discretization error and amplification through the factor $n!/r^n$.

### 3. Fifth-derivative comparison

| Method | Real approximation | Absolute error |
| --- | ---: | ---: |
| Central finite difference (best sampled h = 1.6681e-3) | -163.9955102039058 | 4.4880e-3 |
| Cauchy–FFT (r = 0.4, N = 32) | -164.000000046122 | 4.6122e-8 |

For this benchmark, the Cauchy–FFT approximation at the primary setting has an error approximately five orders of magnitude smaller than the best finite-difference result on the tested grid.

## Limitations

- Complex-step differentiation requires a suitable analytic extension that preserves the imaginary perturbation; the first-derivative formula assumes the function is real on the real axis.
- The Cauchy contour and its interior must lie within an analytic region; the solver cannot automatically detect enclosed singularities.
- High derivative orders and very small radii can amplify rounding errors through factorial and radius scaling. Increasing the contour resolution indefinitely does not guarantee better accuracy.
- The comparison is specific to the chosen analytic benchmarks, parameter grids, and double-precision arithmetic. Exact floating-point minima may vary across implementations and platforms.
- The reported FFT absolute error is calculated from the real part; the imaginary residual is reported separately by the MATLAB code.

## Repository structure

```text
main.m                         # Run all three numerical experiments
first_derivative_comparison.m  # Forward difference and complex-step experiments
cauchy_fft_experiments.m       # FFT validation and parameter sensitivity
cauchy_fft_derivatives.m       # General contour-based derivative solver
fifth_derivative_comparison.m  # Fifth-derivative benchmark comparison
fifth_derivative_fd5.m         # Vectorized central finite-difference stencil
.gitignore                     # MATLAB local and generated files
```

## Running the experiments

Use a recent MATLAB release supporting `table`, `yline`, string arrays, and the `MarkerIndices` graphics property. No external datasets or additional toolboxes are required by the provided scripts.

1. Download or clone the repository and open the project folder as the MATLAB Current Folder.
2. Run the following command:

```matlab
main
```

The script prints numerical summaries and tables, opens four figures, and stores experiment results in MATLAB workspace structures. The original numerical algorithms and parameter grids are retained. The portfolio version was reviewed and the formulas were independently checked using Python/NumPy; it has not been executed in MATLAB in this preparation environment.

## References

- Fornberg, B. (1981). Numerical differentiation of analytic functions. *ACM Transactions on Mathematical Software*, 7(4), 512–526. https://doi.org/10.1145/355972.355979
- Lyness, J. N., & Moler, C. B. (1967). Numerical differentiation of analytic functions. *SIAM Journal on Numerical Analysis*, 4(2), 202–210. https://doi.org/10.1137/0704019
- Martins, J. R. R. A., Sturdza, P., & Alonso, J. J. (2003). The complex-step derivative approximation. *ACM Transactions on Mathematical Software*, 29(3), 245–262. https://doi.org/10.1145/838250.838251
- Trefethen, L. N. (2000). *Spectral Methods in MATLAB*. SIAM. https://doi.org/10.1137/1.9780898719598

## Project context and attribution

Originally completed as undergraduate numerical analysis coursework. The benchmark problems and initial code template were supplied in the course materials; the implementation was adapted and extended for the experiments. As disclosed in the original report, ChatGPT provided technical support with numerical method implementation, MATLAB debugging, mathematical derivations, and LaTeX formatting. The original author reviewed and revised the assisted work and was responsible for the submitted analysis and interpretation. This portfolio adaptation also used AI assistance for documentation, file naming, and presentation. No new MATLAB experimental results are claimed.
