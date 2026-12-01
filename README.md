# Numerical Differentiation in MATLAB

This project compares real-axis finite differences with complex-variable methods for numerical differentiation. The experiments focus on truncation error, subtractive cancellation, floating-point roundoff, and the accuracy of high-order derivatives.

## Methods

- **Forward finite difference:** approximates the first derivative using real function evaluations. Its leading truncation error is $O(h)$, while roundoff can be amplified on the order of $O(\epsilon_{\mathrm{mach}}/h)$.
- **Complex-step approximation:** estimates the first derivative of an analytic function that is real-valued on the real axis using
  $$f'(x) \approx \frac{\operatorname{Im}(f(x+ih))}{h}.$$
  The method has $O(h^2)$ truncation error and avoids subtracting two nearly equal real function values.
- **Cauchy–FFT differentiation:** samples an analytic function on a circular contour and uses FFT coefficients to approximate derivatives of several orders. For a contour of radius $r$ around $z_0$,
  $$
f^{(n)}(z_0) \approx \frac{n!}{Nr^n}\sum_{k=0}^{N-1} f\!\left(z_0+r e^{2\pi i k/N}\right)e^{-2\pi i kn/N}.
  $$
- **Fifth-derivative central finite difference:** uses a six-point central stencil with second-order truncation accuracy and compares it with the Cauchy–FFT result. The stencil contains an $h^{-5}$ scaling factor, which strongly amplifies roundoff for small step sizes.

## Numerical experiments

### 1. First derivative: forward difference and complex-step

The test function is $f(x)=\sin(x)$ at $x_0=\pi/4$. Both methods are evaluated over 100 logarithmically spaced step sizes from $10^{-16}$ to $10^{-1}$.

| Method | Best sampled step size | Minimum absolute error |
| --- | ---: | ---: |
| Forward finite difference | $1.8738\times10^{-9}$ | $5.2869\times10^{-10}$ |
| Complex-step | $1.0000\times10^{-16}$ | $0$ at the reported floating-point precision |

The forward finite-difference error first decreases as truncation error falls, then increases as cancellation and roundoff become more important. The complex-step method avoids this subtraction and reaches machine-level accuracy in this test.

![Forward finite difference and complex-step error comparison](figures/first_derivative_error.png)

*Absolute error against step size for $f(x)=\sin(x)$ at $x=\pi/4$. The plotted complex-step curve uses machine epsilon as a lower display floor on the logarithmic axis; this does not alter the error values stored by the code.*

### 2. High-order derivatives using Cauchy–FFT

The implementation is first checked using $f(z)=e^z$, for which $f^{(n)}(0)=1$ for all derivative orders. The reported real-part absolute errors for orders 0 through 5 are no greater than $7.0610\times10^{-14}$.

The main test function is

$$
f(z)=\frac{e^z}{\sin^3 z+\cos^3 z}, \qquad f^{(5)}(0)=-164.
$$

The primary calculation uses $z_0=0$, contour radius $r=0.4$, and $N=32$ contour points. The effect of the number of contour points and contour radius is summarised below.

| Contour points $N$ | Absolute error ($r=0.3$) | Absolute error ($r=0.4$) |
| ---: | ---: | ---: |
| 16 | $2.2192\times10^{-5}$ | $2.2142\times10^{-3}$ |
| 32 | $1.9611\times10^{-12}$ | $4.6122\times10^{-8}$ |
| 64 | $1.7906\times10^{-12}$ | $1.1369\times10^{-13}$ |
| 128 | $2.8422\times10^{-13}$ | $1.1369\times10^{-13}$ |

For the fixed radius $r=0.4$, the error decreases substantially as $N$ increases from 16 to 64, then remains near the double-precision limit. The radius also affects accuracy through both contour discretisation and the factor $n!/r^n$. The tested radii, $0.3$ and $0.4$, lie within the analytic region $|z|<0.5$ for this function.

![Cauchy-FFT accuracy against the number of contour points](figures/cauchy_fft_convergence.png)

*Absolute error in the fifth-derivative estimate as the number of contour points $N$ increases, with fixed radius $r=0.4$.*

### 3. Fifth-derivative finite-difference comparison

The same analytic function is evaluated on the real axis, with exact value $f^{(5)}(0)=-164$. The six-point central finite-difference stencil is evaluated over 100 logarithmically spaced step sizes from $10^{-12}$ to $10^{-1}$.

| Method | Approximation | Absolute error |
| --- | ---: | ---: |
| Fifth-derivative central finite difference (best sampled $h=1.6681\times10^{-3}$) | $-163.9955102039058$ | $4.4880\times10^{-3}$ |
| Cauchy–FFT ($r=0.4$, $N=32$) | $-164.000000046122$ | $4.6122\times10^{-8}$ |

The finite-difference error is large for very small $h$, decreases to a minimum over an intermediate range, and then increases as truncation error becomes more significant. The $h^{-5}$ factor amplifies roundoff and cancellation in the stencil. For this test, the Cauchy–FFT estimate is more accurate than the best sampled finite-difference estimate.

![Fifth-derivative finite-difference error and Cauchy-FFT reference](figures/fifth_derivative_error.png)

*Absolute error of the fifth-derivative central finite-difference estimate against step size. The dashed line marks the Cauchy–FFT reference error.*

## Running the code

No external datasets or additional MATLAB toolboxes are required.

1. Clone or download this repository.
2. Open the repository folder in MATLAB so it is the Current Folder.
3. Run:

```matlab
main
```

The script runs the first-derivative comparison, Cauchy–FFT experiments, and fifth-derivative comparison. It prints numerical summaries and tables and opens four figures. The repository includes the three selected figures shown above; the script also opens a contour-radius comparison figure.

## Repository structure

```text
numerical-differentiation-matlab/
├── README.md
├── main.m
├── first_derivative_comparison.m
├── cauchy_fft_experiments.m
├── cauchy_fft_derivatives.m
├── fifth_derivative_comparison.m
├── fifth_derivative_fd5.m
├── .gitignore
└── figures/
    ├── first_derivative_error.png
    ├── cauchy_fft_convergence.png
    └── fifth_derivative_error.png
```

## Limitations

- The complex-step formula requires an analytic extension that preserves the imaginary perturbation; the stated first-derivative formula assumes the function is real-valued on the real axis.
- The Cauchy contour and its interior must remain in a region where the function is analytic. The implementation checks input dimensions and finite contour samples but does not automatically locate singularities.
- Increasing $N$ indefinitely does not guarantee improved accuracy once floating-point effects dominate. High derivative orders and small contour radii can also amplify rounding errors through the factorial and radius scaling.
- The numerical comparisons use specific analytic test functions, step-size grids, contour radii, and double-precision arithmetic. Results may vary slightly across platforms.

## References

- Fornberg, B. (1981). Numerical differentiation of analytic functions. *ACM Transactions on Mathematical Software*, 7(4), 512–526. https://doi.org/10.1145/355972.355979
- Lyness, J. N., & Moler, C. B. (1967). Numerical differentiation of analytic functions. *SIAM Journal on Numerical Analysis*, 4(2), 202–210. https://doi.org/10.1137/0704019
- Martins, J. R. R. A., Sturdza, P., & Alonso, J. J. (2003). The complex-step derivative approximation. *ACM Transactions on Mathematical Software*, 29(3), 245–262. https://doi.org/10.1145/838250.838251
- Trefethen, L. N. (2000). *Spectral Methods in MATLAB*. SIAM. https://doi.org/10.1137/1.9780898719598
