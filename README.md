# Pivot triangle certificate

This verifier checks the triangle condition for Pivot with LP distances at approximation factor $601/500$.

## Run

Use Python 3.6 or newer. The script uses only the standard library.

```sh
python3 verify_pivot_triangles.py
```

Expected output

```text
Pivot triangle certificate: PASS
Boxes visited: 137737
Certified terminal boxes: 68869
Smallest scaled lower bound: 12037845
```

## Inequality

For a pair $\{u,v\}$, let $d_{uv}$ be the fraction of inputs separating $u,v$ and let $x_{uv}$ be their LP distance. The verifier uses the same $F_{uv}$ as the rounding proof, with $\alpha=601/500$, $p_2=\alpha-1$, and $p_3=197/1000$.

$$
F_{uv}=p_3d_{uv}+2p_2d_{uv}^2+
       \alpha(1-2d_{uv})\frac{x_{uv}^2}{1+x_{uv}}.
$$

For a triangle $a,b,c$ with LP-positive pairs $\{a,b\}$ and $\{a,c\}$ and LP-negative pair $\{b,c\}$, the verifier checks

$$
[F_{ab}-p_3(1-d_{ab})]+[F_{ac}-p_3(1-d_{ac})]+[F_{bc}-p_3d_{bc}]\ge 0.
$$

Both distance triples lie in $[0,1]^3$ and satisfy the triangle inequalities. The verifier uses $4d_{uv}+x_{uv}\le 5/2$ for $\{a,b\}$ and $\{a,c\}$ and $4d_{bc}+x_{bc}\ge 5/2$ for $\{b,c\}$, including equality at the threshold.

## How the check works

The verifier uses interval branch-and-bound. See [Moore, Kearfott, and Cloud, Section 11.2.1](https://doi.org/10.1137/1.9780898717716).

1. Start with the box $[0,1]^6$. Tighten its intervals using the triangle and sign inequalities, rounding endpoints outward to the grid of spacing $2^{-19}$.
2. Minimize each of the three terms on its rectangle. At fixed $d_{uv}$ the term is affine in $x_{uv}^2/(1+x_{uv})$, which increases with $x_{uv}$. At each endpoint of the $x_{uv}$ interval, minimize the quadratic in $d_{uv}$ by clipping its stationary point to the interval.
3. Multiply each minimum by $10^{15}$ and round it down. Certify the box if the sum is nonnegative. Otherwise, split a widest interval at a grid midpoint and check both children.

Each split covers the parent interval, and the outward-rounded bounds retain every feasible point. The script uses integers and `fractions.Fraction` throughout.
