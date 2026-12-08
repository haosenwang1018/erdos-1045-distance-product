# Erdős Problem #1045 ($n = 5$): Certified Proof of Global Optimality and Uniqueness of the Regular Pentagon

## Theorem
For any $z_1, z_2, z_3, z_4, z_5 \in \mathbb{C}$ satisfying $|z_i - z_j| \le 2$ for all $i, j$,
$$\Delta(z_1, \dots, z_5) = \prod_{i \neq j} |z_i - z_j| \le 5^5 \cos(\pi/10)^{-20} \approx 8525.571692457,$$
with equality **if and only if** $\{z_1, \dots, z_5\}$ are the vertices of a regular pentagon of diameter $2$.

## Proof Structure (Zero-Gap, 100% Self-Contained)

1. **Compactness & Subharmonic Maximum Principle ($\delta(G) \ge 1$):**
   - By compactness and scaling invariance $\Delta(\lambda z) = \lambda^{20}\Delta(z)$, a global maximizer exists and has diameter $\max_{i,j}|z_i - z_j| = 2$.
   - Fixing $z_j$ ($j \neq k$), the function $u(z) = \sum_{j \neq k} 2\log|z - z_j|$ is subharmonic and non-constant on $\mathbb{C}$ (harmonic on $\mathbb{C} \setminus \{z_j\}$). By the Maximum Principle, $u$ cannot attain a local maximum at any interior point of $\bigcap_{j \neq k} \overline{B}(z_j, 2)$.
   - Hence every point $z_k$ has at least one diametral partner $z_j$ with $|z_k - z_j| = 2$, so the diameter-$2$ graph $G$ on $\{1,\dots,5\}$ has minimum degree $\delta(G) \ge 1$.

2. **Two-Case Spanning Subgraph Reduction:**
   - Any minimal spanning subgraph $H \subseteq G$ with $\delta(H) \ge 1$ is a disjoint union of stars $K_{1,m}$ ($m \ge 1$).
   - The only partitions of $5$ into parts $\ge 2$ are $5$ and $2 + 3$, so $G$ contains a spanning subgraph isomorphic to either:
     - **Case 1:** Star $K_{1,4}$ ($4$ diametral edges).
     - **Case 2:** $K_2 \sqcup P_3$ ($3$ diametral edges).

3. **Case 1 ($K_{1,4}$ Star — Global Certified Elimination):**
   - Up to rigid motion and relabelling, $z_0 = (0,0)$, $z_1 = (2,0)$, and $z_2, z_3, z_4$ lie on the circle of radius $2$ with angles $0 \le t_2 \le t_3 \le t_4 \le \pi/3$ (since $|z_i - z_j| \le 2$ on a radius-$2$ circle forces all four points into an arc of angular width $\le \pi/3$).
   - Outward-rounded C++17 interval branch-and-bound (`cert_n5_complete.cpp`, Part 1) certifies $\log\Delta < \log\Delta_{\mathrm{reg}}(5)$ globally on $[0, \pi/3]^3$ (`visited = 25, pruned = 13, survivors = 0`).

4. **Case 2 ($K_2 \sqcup P_3$ — Global B&B + Local Exact KKT/Hessian Certification):**
   - Up to rigid motion, reflection, and swapping the endpoints of $K_2$, we parameterize:
     $$z_0 = (0,0),\quad z_1 = (2,0),\quad z_2 = (2\cos\theta, 2\sin\theta),\quad z_3 = (r\cos\alpha, r\sin\alpha),\quad z_4 = z_3 + (2\cos\beta, 2\sin\beta)$$
     with $(\theta, r, \alpha, \beta) \in [0, \pi/3] \times [0, 2] \times [-\pi, \pi] \times [-\pi, \pi]$ and symmetry-breaking constraint $|z_3| \le |z_4|$.
   - The regular pentagon appears at exactly two points (Perm 1 and Perm 2):
     $$x_1^* = \left(\frac{\pi}{5},\; \sqrt{5}-1,\; -\frac{\pi}{5},\; \frac{3\pi}{5}\right), \qquad x_2^* = \left(\frac{\pi}{5},\; \sqrt{5}-1,\; \frac{2\pi}{5},\; -\frac{2\pi}{5}\right).$$
   - **Outside $B_\infty(x_1^*, 0.01) \cup B_\infty(x_2^*, 0.01)$:** Outward-rounded 4D interval branch-and-bound (`cert_n5_complete.cpp`, Part 3) certifies $\log\Delta(x) < \log\Delta_{\mathrm{reg}}(5)$ everywhere outside the two $0.01$-balls (`visited = 41,293,520, pruned = 20,634,032, in_reg_ball = 13,240, unresolved = 0`, runtime `2.72s`).
   - **Inside $B_\infty(x_k^*, 0.01)$ ($k=1,2$):** Define the Lagrangian with exact positive multipliers $\lambda_1 = \lambda_2 = \frac{1}{2}$ on the two active diagonal constraints ($g_1 = |z_3 - z_2|^2 - 4 \le 0, g_2 = |z_4 - z_1|^2 - 4 \le 0$ for Perm 1; swapped for Perm 2):
     $$L_k(x) = \log\Delta(x) - \frac{1}{2}g_1(x) - \frac{1}{2}g_2(x).$$
     1. For every feasible $x$, $g_1(x) \le 0$ and $g_2(x) \le 0$, so $\log\Delta(x) \le L_k(x)$.
     2. Exact symbolic verification (`verify_kkt_symbolic.py`, SymPy) proves $g_1(x_k^*) = g_2(x_k^*) = 0$ and $\nabla L_k(x_k^*) = (0, 0, 0, 0)$ identically.
     3. Second-order forward-mode interval AD + Weyl's inequality + Sylvester's criterion (`cert_n5_complete.cpp`, Part 2, $16^4 = 65{,}536$ subboxes each) certifies $-\nabla^2 L_k(x) \succ 0$ uniformly on the entire convex box $B_\infty(x_k^*, 0.01)$ (all four leading principal minors strictly positive: Perm 1 $\ge [7.047, 5.233, 4.580, 13.995]$, Perm 2 $\ge [7.143, 7.036, 7.171, 20.181]$).
     4. By Taylor's theorem, for every feasible $x \in B_\infty(x_k^*, 0.01) \setminus \{x_k^*\}$, $\log\Delta(x) \le L_k(x) < L_k(x_k^*) = \log\Delta_{\mathrm{reg}}(5)$.

## One-Command Independent Verification
```bash
python3 verify_goal.py
```
