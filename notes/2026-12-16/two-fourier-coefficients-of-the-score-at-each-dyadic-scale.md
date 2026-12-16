# Two Fourier coefficients of the score at each dyadic scale

At each dyadic scale $T$ one ordinary score fixes a threshold. Two prescribed coefficients of its Lambert series suffice to test for a positive Mahler gap. If the gap vanishes, at least one coefficient loses its entire top-divisor contribution at every sufficiently large scale. The estimate comes from comparing two consecutive odd powers of the *same* minimizing polynomial.

For a nontorsion algebraic unit let $P$ be its minimal polynomial, $d=\deg P$, $H_P=\ln M(P)$ and $P^{[r]}$ the polynomial with all roots raised to the $r$th power with multiplicity. Let $L$ be the sum of absolute coefficients, $G_r=\min_P 2^dL(P^{[r]})$ and $h=\inf_P H_P$. Write $T=2^j$ and fix $0<u\le\ln 2$. Set

```math
 b_T=\min\{u,T^{-1}\ln G_T\},\qquad
 F_T(z)=\frac1{24}+\sum_{\substack{r\ge1\ \mathrm{odd}\\G_r\ge e^{rb_T}}}
                \frac{r q^r}{1-q^r},\qquad
 E(z)=\frac{2E_2(2z)-E_2(z)}{24},\qquad q=e^{2\pi iz}.
```

Here $E$ is the weight-two Eisenstein series on $\Gamma_0(2)$ whose Lambert sum takes every odd part. Put $m=6\lceil(15T/8-5)/6\rceil+5$. Thus $m$ is the first integer at least $15T/8$ congruent to five modulo six. For $r=m,m+2$ put $D_T(r)=[q^r]\big(E-F_T\big)/r$. For all sufficiently large $T$ each $D_T(r)$ is either zero or one. Moreover

```math
 h>0\quad\Longleftrightarrow\quad
 \text{there is a fixed }u>0\text{ in the stated range with }
 D_T(m)=D_T(m+2)=0\text{ at infinitely many dyadic }T.                 \tag{1}
```

Both values always vanish when $0<u\le h$. If $h=0$, every fixed $u>0$ has $\max(D_T(m),D_T(m+2))=1$ at all sufficiently large $T$. The required arithmetic recurrence of simultaneous agreement for one cap is open. This test concerns a family of score series whose threshold uses $G_T$. The level-31 parity series for the sharp degree-ten benchmark has its own fixed selector. [Level-31 arithmetic selector](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md) · [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

## Passing from the minimum to the two coefficients

The elementary bounds $2^d e^{rH_P}\le2^dL(P^{[r]})\le4^d e^{rH_P}$ imply $r^{-1}\ln G_r\to h$ by testing each fixed polynomial. If $2s\le T$, testing the winner at $s$ also gives

```math
 T^{-1}\ln G_T\le H_P+2d\ln2/T\le H_P+d\ln2/s\le s^{-1}\ln G_s.
```

Both chosen indices are odd and prime to three. Since they are below $2T$ eventually, their proper divisors are at most $2T/5<T/2$. Every proper divisor therefore passes the threshold. At each chosen index the Lambert coefficient can lose only that index's own summand. In particular (1) can be stated using just the three numbers $G_T,G_m,G_{m+2}$.

If $h\ge u$, both coefficients agree by the lower bound for every score. If $h=0$, the cap is eventually inactive. For a winner $P$ at $T$ we then have $H_P\to0$ and $d\to\infty$ by bounded-degree finiteness. Write $A_r(P)=\ln L(P^{[r]})-rH_P$. At any surviving $r$, this particular polynomial must satisfy

```math
 A_r(P)\ge (r/T-1)d\ln2.                                                \tag{2}
```

Indeed $r b_T\ge rH_P+(r/T)d\ln2$, whereas $\ln G_r\le rH_P+d\ln2+A_r(P)$.

## One coefficient just before twice the width

There is a one-coefficient version at the price of going farther out. Let $r$ be the largest odd integer below $2T$ coprime to three, so $2T-r\le3$. For the same cap and the same $F_T$,

```math
 \begin{aligned}
  u\le h &\quad\Longrightarrow\quad G_r e^{-rb_T}\ge4,\\
  u>h &\quad\Longrightarrow\quad \limsup_{T\to\infty}G_r e^{-rb_T}\le 1/4 .
 \end{aligned}
```

Consequently at this single index $[q^r]\big(E-F_T\big)$ is always zero in the former case and is exactly $r$ at every sufficiently large dyadic scale in the latter. The cap $u$ is fixed before taking the limit.

For a winning polynomial at $T$ use the unit norm to group its conjugates inside and outside the circle. Within each group the product of the normalized radii at power $r$ is $e^{-rH_P}$. Applying $(1+x)(1+y)\le2(1+xy)$ repeatedly for $x,y\in[0,1]$ gives
$L(P^{[r]})\le 2^{d-2}e^{rH_P}(1+e^{-rH_P})^2$. Each group is nonempty since $H_P>0$ and the polynomial is a unit. If $u>h$, the cap is eventually inactive. The resulting ratio is at most $2^{d(2-r/T)}(1+e^{-rH_P})^2/4$. Here $d/T\le(T^{-1}\ln G_T-h)/\ln2\to0$, and $rH_P\to\infty$ by the degree-height bound $H_P\gg(\ln(2d))^{-3}$ at $d=O(T)$. This proves the upper limit. If $u\le h$, the lower score bound gives $G_r\ge4e^{ru}$ since every admissible degree is at least two. As for the pair, all proper divisors of $r$ pass. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

## The angular loss between two powers

For any sequence of such polynomials of growing degree and bounded log measure, uniformly in the positive integer $m$,

```math
 \frac{A_m(P)+A_{m+2}(P)}{2d}
 \le \frac12\int_0^1\ln\big(2(1+|\cos(\pi x)|)\big)\,dx+o(1)
 \le \tfrac12\ln(2+4/\pi)+o(1).                                      \tag{3}
```

To see this, $L(Q)\le\sqrt{d+1}\max_{|z|=1}|Q(z)|$ for a degree-$d$ polynomial, by Cauchy–Schwarz and Parseval. Choose maximizing arguments $v_m,v_{m+2}$. If $\alpha_i$ has argument $\theta_i$ and $\rho_i=\min(|\alpha_i|,|\alpha_i|^{-1})$, its normalized factor at power $m$ has modulus $|1-\rho_i^m e^{i(m\theta_i-v_m)}|$. The two angular arguments differ by $s=2\theta_i+v_m-v_{m+2}$.

At every $s$ and $w$, the product $|1-ae^{iw}|\,|1-be^{i(w+s)}|$, $0\le a,b\le1$, is separately convex in $a,b$. At a corner with at least one zero it is at most two. At $(1,1)$ the product-to-sum identity bounds it by $2(1+|\cos(s/2)|)$. This proves the same bound for the original two factors. Applying it over the roots costs only $\ln(d+1)/(2d)$ in (3). The conjugate angles become equidistributed since the absolute height $H_P/d$ tends to zero. The average of the continuous periodic majorant converges uniformly over global translations by compactness and uniform continuity. Multiplication of angles by two preserves Haar measure, and Jensen gives the last bound in (3). [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

The constant is strictly smaller than $(7/8)\ln2$. Indeed $2+4/\pi<10/3<2^{7/4}$, the last inequality following from $10^4<2^7\cdot3^4$. If both selected indices survived, (2) would bound the left of (3) below by $(7/8)\ln2$. This proves (1). It also gives a strict loss in the raw scores. For any $0<c<(7/8)\ln2-\tfrac12\ln(2+4/\pi)$, in the gapless case every sufficiently large $T$ has an $r\in\{m,m+2\}$ with $G_r\le e^{-cd}G_T^{r/T}$, where $d$ is the winning degree at $T$.

## A fixed block arbitrarily close to the reference scale

Fix $1<\gamma<2$. There is an explicit integer $B=B(\gamma)$ that replaces the pair by $B$ prescribed coefficients at $\gamma T+O_\gamma(1)$. Choose any $B\ge2$ so large that

```math
 \ln(1+B^{-1/2})+B^{-1/2}\ln\big((\sqrt B+1)/2\big)<(\gamma-1)\ln2.   \tag{4}
```

Take $m$ to be the first integer at least $\gamma T$ congruent to one modulo six and use $r_l=m+6l$, $0\le l<B$. All proper divisors again pass. For example, $\gamma=5/4$ allows $B=400$. If $h=0$, at least one of these coefficients loses exactly its index at every sufficiently large $T$. Conversely agreement at all $B$ prescribed coefficients on infinitely many dyadic scales for one fixed cap would prove $h>0$.

Here is an explicit average estimate. Write $w_i=\rho_i e^{i\theta_i}$ and $s_j=d^{-1}\sum_i w_i^j$. For fixed $0<v<1$ the same circle norm comparison and the Fourier series of $\ln|1-z|$ give

```math
 \frac{A_r(P)}d\le\frac{\ln(d+1)}{2d}+\ln\frac2{1+v}
                  +\sum_{k\ge1}\frac{v^k}{k}|s_{kr}|.                  \tag{5}
```

Indeed $|1-z|/|1-vz|\le2/(1+v)$ on the closed disk by the maximum modulus principle, with the boundary maximum at $z=-1$. For fixed $k$ the $B$ vectors with entries $d^{-1/2}e^{-i6kl\theta_i}$ have Gram matrix tending to the identity by angular equidistribution. Pair them with the vector having entries $d^{-1/2}w_i^{km}$, of norm at most one. These pairings differ, up to the convention for complex conjugation in the pairing, from $s_{k r_l}$ by $O_B(1/m)$, since $0\le y^m(1-y^{6l})\le 6l/(m+1)$ for $0\le y\le1$, applied to $y=\rho_i^k$. It follows that $B^{-1}\sum_l|s_{k r_l}|\le B^{-1/2}+o(1)$ for each fixed $k$. The summable weights in (5) justify passage to the full sum. With $v=(\sqrt B-1)/(\sqrt B+1)$ the resulting upper bound on the mean of $A_{r_l}/d$ is the left of (4) plus $o(1)$. This contradicts (2) if all $B$ indices survive. The choice $B=O((\gamma-1)^{-2}\log^2(2/(\gamma-1)))$ is sufficient as $\gamma\downarrow1$.
