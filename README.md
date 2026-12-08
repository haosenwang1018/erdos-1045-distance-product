# Erdős Problem #1045 — Improved Even-$n$ Asymptotic Lower Bound & Certified $n = 5$ Proof

This repository contains two self-contained, independently machine-verified results on **Erdős Problem #1045** (Erdős–Herzog–Piranian, 1958): maximizing
$$\Delta(z_{0}, \dots, z_{n-1}) = \prod_{0 \le i \neq j < n} |z_{i} - z_{j}| \qquad \text{subject to } \max_{i,j}|z_{i} - z_{j}| \le 2.$$

## 1. Main Result — New Asymptotic Lower Bound for Even $n$

Along all even integers $n = 2m$,
$$\liminf_{\substack{n \to \infty \\ 2 \mid n}} \frac{\Delta_{\max}(n)}{n^{n}} \ge \exp\!\left(\frac{7}{24}\zeta(3) - \frac{\pi^{4}}{864}\right) = 1.2685289558\dots$$

- **Improvement:** Improves Nat Sothanaphan's December 2025 bound $\exp\!\left(\tfrac{7}{8}\zeta(3) - \tfrac{\pi^{4}}{96}\right) \approx 1.03781938$ by **$7.10\times$ in excess over $1$** ($+0.26853$ vs.\ $+0.03782$).
- **Mechanism:** For odd $p \ge 1$, the $p$-fold symmetric $\frac{2\pi}{p}$-periodic triangle-wave radial perturbation $r_{j} = 1 + \frac{\pi^{2}}{4pn}(1 - \frac{2}{n})\Lambda_{p}(2\pi j/n)$ yields $\exp\!\left(\frac{7\zeta(3)}{8p} - \frac{\pi^{4}}{96p^{2}}\right)$. Sothanaphan's construction corresponds to $p = 1$, where the $k = 1$ harmonic wastes slope budget on a rigid translation ($k - 1 = 0$). Setting $p = 3$ eliminates $k = 1$ completely and maximizes the exponent over all odd $p$.
- **Complete Proof:** [`PROOF_EVEN_ASYMPTOTIC.md`](PROOF_EVEN_ASYMPTOTIC.md) (1-page elementary proof using uniform Taylor remainder $|w_{ij}| < 2.4/n$, exact circulant discrete Parseval diagonalization, and nonnegativity truncation).
- **Independent Verification:**
  ```bash
  python3 verify_even_record.py
  ```

## 2. Companion Result — Certified Global Optimality & Uniqueness for $n = 5$

Self-contained zero-gap proof that the regular pentagon of diameter $2$ is the unique global maximizer of $\Delta(z_{1}, \dots, z_{5})$:
- **Complete Proof:** [`PROOF_N5.md`](PROOF_N5.md)
- **Independent Verification** (outward-rounded C++17 interval branch-and-bound + SymPy symbolic KKT + 4D interval Hessian):
  ```bash
  python3 verify_goal.py
  ```

## Attribution & License

Developed by Haosen Wang (`haosenwang1018`) with AI assistance. Released under the MIT License.
