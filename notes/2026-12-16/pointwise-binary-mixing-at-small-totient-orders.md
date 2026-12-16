# Pointwise binary mixing at small-totient orders

Let $p$ be prime, $Q=\ln p$, and let $x$ have multiplicative order $r$ in the prime field. Assume
~~~math
                         r\ge\log_2 p,\qquad d=\varphi(r)\le Q .
~~~
Write $\gamma$ for Euler's constant. For every fixed $A>0$, independent fair bits on the first
~~~math
             r(\ln r)^{2e^\gamma\ln 2+o(1)}
                =Q(\ln Q)^{2e^\gamma\ln 2+o(1)}                      \tag{1}
~~~
positions suffice for the law $\nu$ of their sum with weights $1,x,x^2,\ldots$ to satisfy $p\max_y|\nu(y)-1/p|\le Q^{-A}$. The exponent is approximately 2.469. The error in the width exponent tends to zero uniformly over the stated primes and multipliers. For full support alone, $r(\ln r)^{e^\gamma\ln 2+o(1)}$ positions suffice. Both statements are upper bounds.

The pointwise bound also holds for independent bits of different biases in any fixed interval $[\delta,1-\delta]$ with $0<\delta\le 1/2$. More generally it suffices to retain the requisite number of bits in **each** residue class of positions modulo $r$. This allows deletion of any fixed fraction of whole cycles after increasing the original number of cycles by a fixed factor.

## The minimum determinant on a cycle

Use Euclidean covolumes in the span of each lattice. Put $v=(1,x,\ldots,x^{r-1})$, choosing arbitrary integer representatives, and $\Lambda=\mathbb Z^r+\mathbb Z v/p$. Its dual consists of the integer coefficient vectors evaluating to zero at $x$ modulo $p$. Write $S$ for the cyclic coordinate shift corresponding to multiplication by $T$ in $\mathbb Q[T]/(T^r-1)$. Modulo $p$, $Sv=x^{-1}v$, so $S$ preserves $\Lambda$.

For a nonempty set $E$ of divisors of $r$, put
~~~math
  F=\prod_{a\in E}\Phi_a,\quad G=(T^r-1)/F,\quad e=\deg F,\quad
  V_E=\ker F(S),\quad C_E=\det(\mathbb Z^r\cap V_E).
~~~
The least log determinant per rank of a nonzero sublattice of $\Lambda$ is exactly
~~~math
 \min_E \frac{\ln C_E-\mathbf 1_{r\in E} Q}{e},
 \qquad C_E^2=|\operatorname{Res}(F,G)|.                             \tag{2}
~~~

Indeed, choose a saturated minimizing sublattice of largest rank. A minimum exists since integral exterior products in each rank have bounded denominators in $\Lambda$ and form discrete sets. For two minimizers the determinant inequality for sum and intersection implies their sum also minimizes. Applying this to cyclic shifts shows the chosen span is invariant. The distinct rational irreducible factors of $T^r-1$ occur once in the regular representation, so every invariant rational span is a $V_E$. Its integral lattice consists of the multiples of $G$ of degree below $r$, by monic division. Its reduction modulo $p$ is $\ker F(S)$ in the reduced representation, since $p\nmid r$ and $F,G$ have disjoint roots there. It contains the line of $v$ exactly when $r\in E$. Lifting a multiple of $G$ representing $v\bmod p$ in that case gives, after division by $p$, an element of $\Lambda\cap V_E$ projecting nontrivially to $\Lambda/\mathbb Z^r$. The enlarged index is therefore $p$ for $r\in E$ and one otherwise.

The orthogonal complement of $V_E$ is the sum of the other cyclic Fourier spaces, with integral lattice the multiples of $F$. The two primitive orthogonal lattices have equal covolume by the Hodge star on primitive integer exterior vectors. Their direct sum has index $|\operatorname{Res}(F,G)|$ in $\mathbb Z^r$, because the monomial shifts of $F$ and $G$ giving their two bases form the Sylvester matrix. Orthogonality proves the square identity in (2), including the full space with $G=1$. [Cyclic minimizing spans and the resultant calculation](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md#reduction-to-a-cut-in-a-finite-graph)

## How much determinant the primitive component contributes

Set $U=r/d$, $s=\ln\ln r$, and
~~~math
              L=\frac d2\sum_{\ell\mid r,\ \ell\ {\rm prime}}
                           \frac{\ln\ell}{\ell-1}.
~~~
For every $E$ containing $r$,
~~~math
                  \ln C_E\ge L-\tfrac12(e-d)s-O(d).                 \tag{3}
~~~
For $E=\{r\}$, the log determinant is exactly $L$. For each prime $\ell\mid r$ and $1\le j\le v_\ell(r)$, the resultant between $\Phi_r$ and $\Phi_{r/\ell^j}$ contributes $\varphi(r/\ell^j)\ln\ell$ to $2\ln C_{\{r\}}$. These are all its contributions by the cyclotomic resultant formula, and $\sum_j\varphi(r/\ell^j)=d/(\ell-1)$. Enlarging $E$ retains each contribution whose lower divisor stays outside $E$. At the primes $\ell>\ln r$, their combined possible loss is $O(d)$, since $\sum_{\ell\mid r}\ln\ell\le\ln r$. At the remaining primes each lost term costs at most $s$ times the degree of its lower divisor. All these divisors are distinct and the ones in $E$ have degrees summing to at most $e-d$. The additional resultant factors have integral modulus at least one. This proves (3). [Cyclotomic resultant formula, including the value at 1](https://publi.math.unideb.hu/load_doc.php?p=348&t=pap)

Mertens' product theorem gives the following two uniform bounds over primes $\ell$:
~~~math
 U\le(e^\gamma+o(1))s,\qquad
 \sum_{\ell\mid r}\frac{\ln\ell}{\ell-1}
       \ge(e^{-\gamma}-o(1))U \quad\text{if } U\longrightarrow\infty .
                                                                    \tag{4}
~~~
For the upper bound, including every prime up to $\ln r$ gives an Euler product asymptotic to $e^\gamma s$. The larger prime divisors of $r$ contribute $O(1/s)$ to the logarithm of this bound, by $\sum_{\ell\mid r}\ln\ell\le\ln r$. For the lower bound put $c_\ell=-\ln(1-1/\ell)$. Then $\ln U=\sum_{\ell\mid r}c_\ell$, and $c_\ell\le1/(\ell-1)$ gives
~~~math
 \sum_{\ell\mid r}\frac{\ln\ell}{\ell-1}
 \ge\int_0^\infty
       \left(\ln U-\sum_{\ell\le\exp(t)}c_\ell\right)_+\,dt .
~~~
For any fixed $\epsilon>0$, the full prime sum is at most $\ln t+\gamma+\epsilon$ for $t\ge t_0(\epsilon)$. Integrating up to $u=Ue^{-\gamma-\epsilon}$ gives at least $u-O_\epsilon(\ln U)$, using $\int_0^u\ln(u/t)\,dt=u$. Letting $\epsilon\downarrow0$ proves (4). [Mertens' third theorem](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/)

Write $b=e^\gamma\ln2-1/2>1/2$. Since $Q/r\le\ln2$, (4) gives
~~~math
                         (Q-L)/d\le (b+o(1))s .                     \tag{5}
~~~
Indeed the left side is bounded above when $U$ stays bounded. When $U\to\infty$ it is at most $U(\ln2-e^{-\gamma}/2+o(1))$, and the first part of (4) then gives (5). These two subsequence bounds are uniform. For $r\in E$, divide (3) by $e$ and apply (5). The upper bound for $(Q-\ln C_E)/e$ is the weighted mean of $(b+o(1))s$ and $s/2$ with respective weights $d/e$ and $1-d/e$, up to $O(1)$. For $r\notin E$, integrality gives $C_E\ge1$. Thus some $w=(b+o(1))s$ makes $e^w\Lambda$ weakly stable, meaning that every nonzero sublattice has determinant at least one. The assumptions $r\ge Q/\ln2$ and $d\le Q$, together with (4), give $Q/\ln2\le r\ll Q\ln\ln Q$. In particular $\ln r\sim\ln Q$.

## From lattice slope to the distribution of the bits

Suppose each class $j\bmod r$ contains at least $B$ independently sampled bits with biases in $[\delta,1-\delta]$. For a single such bit at frequency $u\in\mathbb R/\mathbb Z$, its characteristic function has modulus at most $\exp(-c_\delta\|u\|^2)$, where $\|u\|$ is distance to the nearest integer and $c_\delta=8\delta(1-\delta)$. This follows by squaring the modulus and using $|\sin\pi u|\ge2\|u\|$. For every nonzero frequency $a\bmod p$ the centered lift $v_a$ of $av/p\bmod\mathbb Z^r$ is a distinct nonzero point of $\Lambda$. The product Fourier bound followed by inversion therefore gives
~~~math
  p\max_y|\nu(y)-1/p|
    \le\sum_{a\ne0}\exp(-c_\delta B\|v_a\|_2^2)
    \le \left(1-\exp\!\left[-\frac{c_\delta B}{2\pi \mathrm e\,\exp(2w)}\right]\right)^{-r}-1 .
~~~
For the last inequality, apply the Gaussian mass bound for a weakly stable lattice to $e^w\Lambda$ at Gaussian scale squared $\pi e^{2w}/(c_\delta B)$ and remove the origin. Thus $B\ge(2\pi\mathrm e/c_\delta)e^{2w}\ln(4rQ^A)$ suffices. A consecutive interval of $rB$ positions supplies $B$ complete cycles. Substitution of (5) gives the exponent $1+2b=2e^\gamma\ln2$ in (1). [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

For full support, take $K=[-1,1]^r$. The covering theorem bounds the $K$-covering radius of $e^{-w}\Lambda^*$ by $\sqrt{2\mathrm e/\pi}\,\mathbb E\|Z\|_\infty\ll\sqrt{\ln(2r)}$ for a standard Gaussian $Z$, since its dual $e^w\Lambda$ is weakly stable. Every residue has an integral coefficient representative, hence one with all coordinates in $[-h,h]$ for $h=\lceil C e^w\sqrt{\ln(2r)}\rceil$. Translating this common cube by $(h,\ldots,h)$ shifts the residue set by a constant, so digits $0,\ldots,2h$ also cover the field. In $2h$ full cycles every such digit can be realized by choices of binary positions in its residue class of exponents. The resulting width is $r(\ln r)^{b+1/2+o(1)}$, as asserted. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)
