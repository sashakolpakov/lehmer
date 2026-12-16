# The binary reaching width at every prime of primorial order

Let $r$ run through the primorials and let $2^{r-1}<p<2^r$ be any prime with $r\mid p-1$. Write $Y_m(x)$ and $C_m(x)$ for the numbers of ordinary and palindromic binary subset sums on $1,x,\ldots,x^{m-1}$ modulo $p$. For every $x$ of order $r$ and each fixed $0<\delta<1$, the respective first widths reaching $p^\delta$ satisfy
~~~math
 \begin{aligned}
 w_\delta &=r(\log r)^{(\delta e^\gamma\log2-1/2)_++o(1)},\\
 w^{\rm pal}_\delta &=r(\log r)^{(2\delta e^\gamma\log2-1/2)_++o(1)} .
 \end{aligned}                                                        \tag{1}
~~~
Here $u_+=\max(u,0)$ and the errors are uniform over **all** the indicated primes and generators. Below the respective transition values $e^{-\gamma}/(2\log2)$ and $e^{-\gamma}/(4\log2)$, the corresponding width is $\Theta_\delta(r)$. The same conclusions hold with strict threshold $>p^\delta$. The former scalar support result retained a relative density-one subset of the progression primes. The proof below bounds each modular fiber and also gives joint counts for several generators at the same prime. [Earlier support thresholds and native estimates](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md)

## A fiber bound for arbitrary conductors and several generators

For any $r\ge2$ put $d=\varphi(r)$, $K=\mathbb Q(\zeta_r)$, and let $V$ be the rational primitive Fourier subspace in $\mathbb R^r$. Write $\pi$ for orthogonal projection onto $V$. Two coefficient vectors have the same value at $\zeta_r$ exactly when their projections agree. Put $C=\mathbb Z^r\cap V^\perp$ and
~~~math
               L_r=\log\det C
                 =\frac d2\sum_{\ell\mid r,\ \ell\ {\rm prime}}
                               \frac{\log\ell}{\ell-1}.
~~~
The determinant is Euclidean covolume in the span. This identity follows from the cyclotomic discriminant or the resultant of $\Phi_r$ and $(T^r-1)/\Phi_r$. [Fourier Gram and resultant calculation](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md#reduction-to-a-cut-in-a-finite-graph)

Choose $k$ distinct order-$r$ generators $x_i\in\mathbb F_p$. Let $L$ be the integral kernel of evaluating the coefficient vectors at this tuple. The Vandermonde matrix on the first $k$ positions has rank $k$ modulo $p$, so $[\mathbb Z^r:L]=p^k$. One has $C\subset L$ since $\Phi_r(x_i)=0$ for every $i$. Thus $J=\pi L$ is a lattice in $V$ with
~~~math
             \det J=p^k e^{-L_r},\qquad
             \rho=(\det J)^{1/d}=\exp((k\log p-L_r)/d).
~~~
In particular $J/\rho$ is stable: it has determinant one and every nonzero sublattice has determinant at least one. Indeed the cyclic coordinate shift is an isometry of $J$. It acts rationally irreducibly on $V$, with minimal polynomial $\Phi_r$. Among the sublattices minimizing the logarithm of the determinant divided by rank, take one of largest rank. Its rational span is shift-invariant, by the determinant inequality for intersections and sums applied to its shifts. Irreducibility makes this the whole space, giving the stated lower bound in every rank. This stability holds separately for each tuple and prime.

If integral words lie in a ball of radius $R$ about any common center in coefficient space, the number of different complex values at $\zeta_r$ in any one joint modular fiber is at most
~~~math
             e^{O(d)}\max\{1,R/(\rho\sqrt d)\}^{d}.                      \tag{2}
~~~
In fact their distinct projections lie in a ball of radius $R$ in a translate of $J$. Let $s=\max(\rho,R/\sqrt d)$. The number is at most $e^{\pi d}$ times the Gaussian mass of that translated lattice at scale $s$, centering at the center of the ball. Poisson summation bounds this by the centered mass. By duality this is at most $(s/\rho)^d$ times the scale-one Gaussian mass of the dual of the stable lattice $J/\rho$. This dual is stable and its mass is $e^{O(d)}$ by the reverse Minkowski bound. [Letwin, Reis and Rothvoss, Corollary 4.4 and (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

Let $A_B$ be all native sums with digits $0,\ldots,B$ on the $r$ sites, for integer $B\ge1$. Its image at the tuple will be denoted $A_B(\mathbf x)$. Taking $R=B\sqrt r/2$ in (2) gives
~~~math
 \log |A_B(\mathbf x)|\ge \log |A_B|
   -\big(d\log B+L_r-k\log p\big)_+
   -O\big(d\log(2r/d)\big).                                           \tag{3}
~~~
There are always upper bounds $\log|A_B|$ and $k\log p$. In particular, whenever $d=o(r)$ and $\log|A_B|=L_r+d\log B+o(r)$, (3) gives $\log|A_B(\mathbf x)|=\min(\log|A_B|,k\log p)+o(r)$ at every such prime.

## Primorial counts in the ordinary and symmetric words

Put $B=\lceil(\log r)^\lambda\rceil$ with fixed $\lambda>0$. For the primorials, $d/r\sim e^{-\gamma}/\log\log r$ and $L_r/r\to e^{-\gamma}/2$. The native digit count is $\log|A_B|=L_r+d\log B+o(r)$. Its proof gives an upper bound by the volume of the power-basis zonotope and a lower bound by combining a wide fixed alphabet with independent power-basis residues. Thus the error in (3) is $o(r)$ and for each fixed $k$ one has
~~~math
 \log |A_B(\mathbf x)|/r\longrightarrow
              \min\{k\log 2,\ e^{-\gamma}(1/2+\lambda)\}.                 \tag{4}
~~~
The native bounds also show that for each $\epsilon>0$ some fixed $B$ gives $\log|A_B|\ge(e^{-\gamma}/2-\epsilon)r$ eventually. For this choice the positive-part loss in (3) is zero for large $r$. An ordinary word of length $Br$ at $x$ realizes exactly $A_B(x)$ by grouping complete cycles. This proves the scalar support input to (1). [Native primorial count](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md#counting-ordinary-values-before-reduction)

The symmetric version works over any fixed-degree group of symmetries of the cyclotomic field. Let $U\subseteq (\mathbb Z/r)^\times$ be a subgroup of order $h$, fixed in size. Let $T_B$ be the set of relative traces of $A_B$ to the fixed field $K^U$. The powers $1,\zeta_r,\ldots,\zeta_r^{h-1}$ form a basis over this field. The trace pairing on $K/K^U$ is nondegenerate, and $A_B$ is invariant under multiplication by $\zeta_r$. Hence $h$ traces of the successive shifts determine an element of $A_B$, giving $|T_B|^h\ge|A_B|$. In the opposite direction $h$ elements of $T_B$ combined on the same power basis give distinct sums with a digit bound $h^2B$ on the full cycle. Consequently $\log|T_B|=(L_r+d\log B)/h+o(r)$ at the stated growing $B$.

Choose one generator $x$. Every native trace has the same reduction at the $h$ distinct marks $x^u$, $u\in U$. For a fiber of $F$ distinct native traces equal at $x$, combining $h$ of them on the power basis gives $F^h$ distinct native values in **one joint fiber** of those $h$ marks. Apply (2) with digit bound $h^2B$ and take the $h$th root. This proves
~~~math
       \log |T_B(x)|/r\longrightarrow
          \min\{\log2,\ (e^{-\gamma}/h)(1/2+\lambda)\}                 \tag{5}
~~~
uniformly in $U$ of the given size, the prime and $x$. For sufficiently large fixed $B$ the lower exponent can likewise be made at least $(e^{-\gamma}/2-\epsilon)/h$.

More generally take $k$ distinct $U$-orbits of generators and evaluate each trace at one generator per orbit. The same packing proof uses $kh$ distinct marks and gives
~~~math
 \log |T_B(x_1,\ldots,x_k)|=
      \frac1h\min\{kh\log p,\ L_r+d\log B\}+o(r)/h .
~~~
Indeed the native upper and lower trace estimates differ from $(L_r+d\log B)/h$ by $o(r)/h$, by applying the ordinary native bound also at $h^2B$. The logarithmic loss for the fiber of the $h$ packed traces is at most $(L_r+d\log B-kh\log p)_++O(d\log(2r/d)+d\log(2h))$ before dividing by $h$. These errors are uniform even for varying $h$ with $\log h=o(\log\log r)$ and any admissible $k$, since $h^2B=(\log r)^{\lambda+o(1)}$. Monotonicity between fixed exponents arbitrarily close to $\lambda$ extends the native estimate to these varying digit bounds.

For $U=\{1,-1\}$, the reductions $x^{Br}T_B(x)$ occur in ordinary palindromes of width $2Br+1$ by setting pairs of opposite bits equal and setting the central bit to zero. Conversely, every native width-$m$ palindrome for $m\le Br$ has, up to the same complex phase at that width, real value. For two such values $a,b$ the map $(a,b)\mapsto a+\zeta_r b$ is injective on the square of this set since $\zeta_r$ is nonreal. Its image lies in $A_{2B}$ after folding positions modulo $r$. This bounds each palindrome count from above by $|A_{2B}|^{1/2}$ before any reduction. Sandwich the threshold between exponents $\lambda$ just below and above the crossing in (4) or (5). A width that reaches $p^\delta$ must have at least $\delta\log_2p$ binary sites. At a zero crossing this lower bound and every fixed $\lambda>0$ give exponent zero. Below the transition the fixed-digit versions give the linear upper bound. These arguments prove both parts of (1).

In particular, for $p\equiv1\pmod{2r}$ the first width at which the palindrome differences realize a prescribed Gaussian slope satisfies $N_i\le r(\log r)^{e^\gamma\log2-1/2+o(1)}$ at every progression prime, since more than $\sqrt p$ values realize every nonzero slope. The earlier matching lower bound for this *individual slope* used a prime sieve and continues to hold on its relative density-one set. The all-prime sharp square-root claim here concerns palindrome cardinality.

Finally (4) at $k=1$ upgrades the prior primorial asymptotics for the normalized squared residues of the capped generating function to every prime in these intervals with the indicated order. The proof of those asymptotics only integrates the ordinary support profile, using its linear reaching-width bound below the transition. The large-order interval $\sqrt p<\operatorname{ord}_p x\le(p-1)/2$ relevant to the uniform gap is a separate unresolved case. [Pole mass for the divisor series](the-pole-energy-above-the-binary-width-at-primorial-orders.md) · [Residues of the inversion period](the-residues-of-the-subset-sum-period-on-a-fixed-real-interval.md)
