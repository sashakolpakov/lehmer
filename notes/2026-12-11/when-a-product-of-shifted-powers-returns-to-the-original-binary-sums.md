# When a product of shifted powers returns to the original binary sums

For each $i=1,\ldots,J$ let
```math
 q_i(T)=1+\sum_\ell b_{i\ell}(1-\epsilon_{i\ell}T^{a_{i\ell}}),
 \qquad b_{i\ell},a_{i\ell}\in\mathbb Z_{\ge1},\qquad \epsilon_{i\ell}=\pm1 ,
```
with at least one summand. If $y$ is an algebraic unit, call a factor active at $y$ when $\epsilon_{i\ell} y^{a_{i\ell}}\ne1$ for at least one summand. If all factors are active and
```math
               \prod_{i=1}^J q_i(y)=U(y),\qquad
               U\in\mathbb Z[T],\qquad \|U\|_1\le s,\quad s\ge1 ,
```
then $J<64\ln^3(2s)$. For reciprocal units the sharper bound $s\ge(3/2)^{J/2}$ holds. In particular the result allows a different power at every step; the degree of $U$ and the exponents in the factors can all be arbitrarily large. At $s=1$ no product with even one active factor is possible.

## A common estimate on the circle

On the closed unit disk every factor has real part at least one. It has no zeros in the open disk, and its constant term $c_i$ is at least two. Let $Q=\prod q_i$ and $L=\ln(2s)$. The Jensen argument for $F=Q-U$ bounds its total inward logarithmic root radii by
```math
  -\ln(1-s/2^J)+\int \ln(1+s/|Q(e^{it})|)\,\frac{dt}{2\pi}
```
when $2^J>s$. For one selected term from factor $i$, set $v_i=\epsilon_{i\ell} e^{ia_{i\ell}t}$. Then $|q_i(e^{it})|\ge 2-\mathop{\mathrm{Re}}v_i$. The function $g(w)=\ln(1+s e^{-w})$ is decreasing and convex. Thus pointwise
```math
 g\!\left(\sum_i\ln|q_i|\right)
       \le\frac1J\sum_i g\!\left(J\ln(2-\mathop{\mathrm{Re}}v_i)\right).
```
Each $v_i$ is angularly uniform when integrated. With $v=\mathop{\mathrm{dist}}(t/2,\pi\mathbb Z)$ one has $\ln(2-\cos t)=\ln(1+2\sin^2 v)\ge(\ln3)\sin^2v$. Consequently the same Gaussian integral as for a single power bounds the integral by $(L^{3/2}+1/(4\sqrt L))/\sqrt{J\ln3}$. At $J\ge64L^3$ the full Jensen bound is below $\ln\theta$, where $\theta$ is the plastic number. This excludes every nonreciprocal unit by Smyth's theorem. [Single-power integral and constants](how-a-short-original-representation-of-one-quadratic-trace-power-forces-growth.md#jensens-bound-for-a-return-in-characteristic-zero)

## A common choice of conjugate for reciprocal units

Let $y$ now be reciprocal. For a uniformly chosen conjugate $u$ of $y$, set $u'=u$ for $|u|\le1$ and $u'=1/\bar u$ otherwise. These are all conjugates in the closed disk. Choose for each $q_i$ one term active at $y$, and denote the corresponding signed power by $z_i=\epsilon_i y^{a_i}$. Put $h_i=h(z_i)$ for the absolute logarithmic Weil height and $r_i=e^{-h_i}$. With $v_i=\epsilon_i(u')^{a_i}$ the identity
```math
     |1-\epsilon_i u^{a_i}|=\max(1,|u|^{a_i})|1-v_i|
```
and the nonzero integral norm of $1-z_i$ give $\mathbb E\ln|1-v_i|\ge-h_i$. Also $\mathop{\mathrm{Re}}q_i(u')\ge1+(1-\mathop{\mathrm{Re}}v_i)\ge1+|1-v_i|^2/2$. By convexity of $l\mapsto\ln(1+e^{2l}/2)$ the folded mean of $\ln|q_i|$ is at least $\ln(1+r_i^2/2)$.

Take also a single conjugate $u_0$ of $y$ of least modulus, independent of $i$. The unit norm gives $|u_0|\le e^{-h(y)}$. Hence $|u_0|^{a_i}\le r_i$ and $|q_i(u_0)|\ge2-r_i$. Mix the folded measure and this point with equal probabilities. For every factor the resulting mean log modulus is at least
```math
 \tfrac12\ln\big[(1+r_i^2/2)(2-r_i)\big]\ge\tfrac12\ln(3/2).
```
The cubic inside the logarithm decreases on $[0,1]$, as its derivative is $-1+2r-3r^2/2<0$. After summing, one inside conjugate has $|Q|\ge(3/2)^{J/2}$, whereas $|U|\le s$. This proves the reciprocal bound, and implies $J<64\ln^3(2s)$ for integer $s\ge2$. At $s=1$, every active factor has real part strictly greater than one at every inside embedding, since at least one $v_i\ne1$ with $|v_i|\le1$. This last argument also covers nonreciprocal units and cost one.

## Consequence for $C_p$

Fix a menu of $M_n$ products before selecting the prime or multiplier. Suppose all product degrees and logarithms of their coefficient one-norms are at most $n^A$ for fixed $A>0$, with $n=\lfloor\log_2p\rfloor$. On a density-one set of primes, take any nonzero $x$ and any product from the menu whose factors are all active at $x$. Suppose its value equals an integer word $U(x)$ on the original $n$ sites with $`\|U\|_1\le s\le n`$:
```math
 K_n(x)\gg_A\frac{p}{n^{O_A(1)}\,M_n\,2^s\binom{n+s}{s}}
 \quad\text{if }J\ge64\ln^3(2s).
```
Again cost one needs only $J\ge1$. For any signed difference word $W$ omit its zero root and its irreducible factors on which any whole $q_i$ is inactive. Such a factor divides all binomials $\epsilon_{i\ell}T^{a_{i\ell}}-1$ for that index, so cannot vanish at a qualifying modular $x$. Every root of the remaining monic part $W_0$ is a unit with all factors active. Its nonzero resultant with $Q-U$ has log absolute value polynomial in $n$ since the roots of $W_0$ have modulus below two. Summing its dyadic prime divisors over the menu, candidate words and fair differences proves the estimate by the same weighted Markov argument as for a single power. A menu of $\exp(o(n))$ products and a cost $o(n)$ therefore give $K_n(x)\ge p^{1-o(1)}$. [Transfer and notation](how-a-short-original-representation-of-one-quadratic-trace-power-forces-growth.md#prime-field-bounds)

For example, for each fixed $A$ one may allow any $o(n/\ln n)$ choices from the factors $2\pm T^a$, $1\le a\le n^A$, with arbitrary multiplicities through $n^A$ on the chosen factors. This still gives a subexponential menu. A positive multiplicative relation between such active factors returning to a single original site already forces growth of exponent tending to one. Producing such a positive relation with this description bound for every slow candidate is open.

## The saving needed for a fixed family of factors

Fix a finite set of the polynomials $q_i$ above, $\eta\in(0,1)$ and $A>0$. On a density-one set of primes, at all $x$ of order greater than $n^2$, an original representation $Q(x)=U(x)$ with $1\le J\le n^A$, $\deg U<n$ and $`s=\|U\|_1\le n`$ implies
```math
   Y_n(x)>p^{c_\eta}\quad\text{whenever}\quad
   \ln s\le(1-\eta)\ln\|Q\|_{\infty,\mathbb T},
   \qquad \|Q\|_{\infty,\mathbb T}=\max_{|z|=1}|Q(z)| .
```
Here $Y_n$ counts the original subset sums and the positive constant may also depend on the fixed family. The zero representative gives the same conclusion. Each polynomial has real part at least one on the closed disk, so the functions $\ln|q_i|$ are continuous there. For all products from the fixed list, $J^{-1}\ln|Q|$ is a convex combination of these finitely many functions and hence is uniformly equicontinuous. Also $`\ln\|Q\|_{\infty,\mathbb T}\ge\ln|Q(0)|\ge J\ln2`$.

If $Y_n(x)\le p^c$ with $c$ small, take the reciprocal nontorsion label used in the proof for $x^2-2$. Its inside conjugates come uniformly close to every point of the circle as $c\to0$: apply Bilu on a finite net of arcs and fold the outside conjugates by reciprocity. At one of these inside conjugates $u$, close to a maximizer, equicontinuity gives $`\ln|Q(u)|\ge\ln\|Q\|_{\infty,\mathbb T}-(\eta/2)J\ln2>\ln s`$. This excludes native equality for each affordable representative. There are only polynomially many products, since the multiplicities in the fixed family determine $Q$. The same minimum-cost representative count and norm sieve as for the single power complete the transfer. [Positive exponent from affordable representatives](how-a-short-original-representation-of-one-quadratic-trace-power-forces-growth.md#a-positive-exponent-as-soon-as-the-binomial-expansion-can-be-shortened-in-exponential-rate)

This circle maximum describes the exponential rate of the cost of formal expansion too. Parseval and Cauchy–Schwarz give $`\|Q\|_{\infty,\mathbb T}\le\|Q\|_1\le\sqrt{1+\deg Q}\,\|Q\|_{\infty,\mathbb T}`$, and $\deg Q=O(J)$ for the fixed family. Thus a fixed fractional saving in the logarithm of the formal coefficient cost, for large $J$, suffices for positive growth at $x$.
