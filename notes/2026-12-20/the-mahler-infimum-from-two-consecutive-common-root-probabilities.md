# The Mahler infimum from two consecutive common-root probabilities

We give an ordinary ratio limit for a random polynomial. It uses all possible exterior roots at each length. There is no sum over earlier lengths, choice of prime, or degree cutoff. The limiting ratio is the inverse square of the infimum of Mahler measures.

## The random polynomial

At each length $n$ take $L=n^8$ and draw $2n$ independent coefficients of law

~~~math
                  \mathop{\mathrm{Binomial}}(2L,1/2)-L .
~~~

Equivalently each coefficient is the sum of $L$ independent differences of fair bits. Split the polynomial into even and odd parts $F(T^2)+TG(T^2)$. Let $q_n$ be the probability that $F,G$ are both nonzero and share a root of modulus greater than one, equivalently that both are nonzero and the original polynomial has opposite roots outside the disk. This is a rational probability. It is positive for $n\ge2$, for example by taking both parts equal to $T-2$.

Put $h=\inf_\alpha\ln M(\alpha)$ over nontorsion algebraic units and write $h_n$ for the minimum through degree $n$. The infimum over all noncyclotomic irreducible polynomials other than $T$, primitive over the integers, gives the same value since the nonunit cases have measure at least two. We have $h\le\ln b<(\ln2)/2$ using the real root $b>1$ of $T^3-T-1$, as in the [fixed coefficient law](the-full-exponent-for-opposite-roots-of-a-random-polynomial.md#paying-for-all-possible-roots).

**Theorem.** We have

~~~math
 \boxed{\displaystyle
         \lim_{n\to\infty}q_n^{1/n}
          =\lim_{n\to\infty}\frac{q_{n+1}}{q_n}=e^{-2h}.}           \tag{1}
~~~

In addition, at every sufficiently large $n$,

~~~math
             -\frac12\ln\frac{q_{n+1}}{q_n}
                                 \ge h_n-O(n^{-6}).                 \tag{2}
~~~

Thus one fixed positive drop along an unbounded subsequence suffices for the uniform gap. The error in (2) is smaller than the [known degree-dependent bound](the-minimum-through-degree-d-from-one-binomial-ratio.md#the-limit-and-the-size-of-the-error). The strict upper bound on the limit in (1) remains open.

There are two issues with passing from an exponential rate to consecutive terms. We need to bound the overlaps between different irreducible factors relative to the event itself. We must also control the change in the coefficient law as $n$ increases. The exponent eight was chosen to leave room in both estimates.

## A single factor and a pair of factors

Let $\mathcal P_d$ contain all monic irreducible unit polynomials of degree $d$ with $0<H(P)=\ln M(P)\le\ln2$. We need only the elementary estimate

~~~math
                     |\mathcal P_d|\le \exp(2d\ln d+O(d)).          \tag{3}
~~~

Indeed take a root and use digits $0,\ldots,B-1$ at the first $2d$ positions with $B=\lceil C d\rceil$. By the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) there are at most $e^{2dH(P)}(6(1+2dB))^d$ values. This is less than $B^{2d}$ for a sufficiently large absolute $C$. Thus $P$ divides a nonzero integer polynomial of length $2d$ with digits of absolute value less than $B$. Count those words and allow at most $2d$ factors each.

For any monic unit polynomial $R$ of degree $r\le n$, let $c_R(n,L)$ denote the probability that it divides one random part, including the zero word. We use $R=P$ or $R=P Q$ for distinct members of these lists. Write $H=\ln M(R)\le2\ln2$. At $L=n^8$,

~~~math
         c_R(n,L)\le \exp(-nH-4r\ln n+O(r)),                       \tag{4}
~~~

~~~math
         c_P(n,L)\ge \exp(-nH(P)-5d\ln n-O(d)).                    \tag{5}
~~~

To prove (4), let $v_i$ be the coordinates of $T^i$ in the integral power basis modulo $R$. Integrating over the torus with Haar probability gives

~~~math
          c_R(n,L)=\int\prod_{i\lt n}\cos^{2L}(\pi v_i^{\mathsf T}y)\,dy .
~~~

Bound each factor by $`\exp(-\pi^2 L\|v_i^{\mathsf T}y\|^2)`$, with distance to the integers. Apply the [truncated Gaussian estimate](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) at $c=\pi^2 L$. The first $r$ independent columns each give a factor at most $\sqrt{\pi/c}$. Every later Gram increment in logarithmic length is at least $H$. Indeed the integral kernel on any initial segment of length at least $r$ has the fitting shifts of $R$ as a basis by monic division, the first $r$ columns are the identity, and the [complementary volume identity](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment) gives the successive lengths of the orthogonalized shifts. Each is the coefficient norm of a monic multiple of $R$, at least $e^H$ by Jensen and Parseval. This works for the product as well. Every remaining factor is therefore at most $e^{-\Phi_c(H)}$, where uniformly for $0<H\le2\ln2$,

~~~math
      0\le H-\Phi_c(H)
         \ll \exp(-c/100) \qquad(c\ \text{sufficiently large})
~~~

by the Gaussian tail estimate with $c/(e^{2H}-1)\ge c/15$. This proves (4).

For (5) write each part as a difference of two independent words with $`\mathop{\mathrm{Binomial}}(L,1/2)`$ digits. Subtract $\lfloor L/2\rfloor$ at each position before comparing. With probability at least $1/2$ a single word has sum of absolute digits at most $3n\sqrt L$, by the variance and Markov's inequality. The embedding count gives at most $e^{nH(P)}(6(1+3n\sqrt L))^d$ values there. Cauchy–Schwarz on their masses proves (5).

## A common factor is almost always unique

Sum over $P\in\bigcup_{d\le n}\mathcal P_d$ and write

~~~math
          S_n=\sum_P c_P(n,n^8)^2,\qquad
          g_n=\min_P(nH(P)+4d_P\ln n),\qquad d_P=\deg P .
~~~

Use $n\ge3$. Then $g_n/n\to h$ by testing each fixed eligible polynomial, and $g_n/\ln n\to\infty$. Indeed boundedness of the latter ratio on a subsequence would force bounded minimizing degrees, where the positive heights are bounded away from zero.

By (5) applied at the minimum, $S_n\ge\exp(-(5/2+o(1))g_n)$. Also

~~~math
                         \ln S_n=-2nh+o(n).                          \tag{6}
~~~

For the upper bound use (3) and (4), retaining $H(P)\ge h$ and summing $\exp(-6d\ln n+O(d))$. For the lower bound use (5) at any single fixed candidate, then take the infimum.

We claim that for every fixed $A>0$,

~~~math
                     q_n=S_n(1+O_A(n^{-A})).                        \tag{7}
~~~

First, a root other than zero which is not an algebraic unit cannot satisfy any nonzero polynomial with coefficients $0,\pm1$. Thus its binary sums are distinct. Conditioning on all but one fair binary word in the coefficient construction bounds the vanishing probability by $2^{-n}$. For units with log measure greater than $\ln2$, the same Gaussian argument as in (4), using monotonicity at $\ln2$ for **all** increments, gives at most $e^{-n(\ln2-o(1))}$. Reveal a nonzero $F$ first. Even after allowing $n$ roots the total contribution of both cases is exponentially smaller than (6), since $2h<\ln2$.

Second, excluding zero words in $S_n$ changes the sum negligibly. Their probability is at most $(C n^{-4})^n$ by the central binomial estimate, and (3) permits at most $\exp(2n\ln n+O(n))$ factors across the lists.

Finally two different factors dividing both nonzero parts must have combined degree at most $n-1$. For a pair of fixed degrees $d,e$ with this property take the smallest heights at those degrees if the lists are nonempty. By (3) and (4) the sum of joint probabilities is at most

~~~math
 \begin{aligned}
   &\exp\left(-2n(H(P)+H(Q))-6(d+e)\ln n+O(d+e)\right)
                   \le \exp(-(3-o(1))g_n).
 \end{aligned}
~~~

Indeed each individual cost $2nH(P)+6d\ln n-O(d)$ is at least $(3/2-o(1))g_n$. Summing over at most $n^2$ pairs of degrees leaves a negligible error relative to the lower bound $\exp(-(5/2+o(1))g_n)$. This proves (7) by the first two inclusion-exclusion bounds. In particular conditional on success the probability of more than one distinct common irreducible factor with an exterior root is smaller than every inverse power of $n$.

## Comparing consecutive widths at one factor

For a fixed $P$ in the lists, let $v_i$ be its columns as above. With normalized Haar measure put

~~~math
          Z_j(t)=\int\exp\left(-t\sum_{i\lt j}
                            (1-\cos(2\pi v_i^{\mathsf T}y))\right)dy ,
                      \qquad Z_0(t)=1 .
~~~

We use three estimates, all uniform in $P$.

**First**, at fixed $t>0$ the ratios $Z_{j+1}(t)/Z_j(t)$ are increasing in the weak sense. To check this, write the new term at site zero and allow the already present sites to run from $1$ through $j$. This has the required integral since multiplication by $T$ is an integral automorphism modulo $P$. Integrate the derivative of the log integral in the coupling at site zero from $0$ to $t$. That derivative is the tilted mean cosine minus one, and adding another site cannot decrease it.

For the last assertion the mixed derivative is a covariance of cosines, nonnegative by the [two-copy argument](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). Indeed write the two copies as $u+v,u-v$ for independent Haar points, using surjectivity on the torus. The difference of cosines at each tested site becomes minus twice a sine at $u$ times the same sine at $v$. The common exponential weight expands, up to a positive constant, as a positive sum of products of identical cosine monomials at $u$ and $v$. Integration therefore gives a sum of real squares.

Consequently

~~~math
            Z_j(t)^{1/j}\le \frac{Z_{j+1}(t)}{Z_j(t)}
                                      \le e^{-\Phi_{8t}(H(P))}.       \tag{8}
~~~

Indeed $`1-\cos(2\pi x)\ge8\|x\|^2`$ so the Gaussian bound gives $Z_a(t)\le e^{-a\Phi_{8t}(H(P))}$ at every width $a$. An increasing sequence of ratios with that root bound cannot exceed its right side.

**Second**, for $L\ge n^8$, $t=L/2$, $j=n$ or $n+1$, we have

~~~math
       e^{-O(n^{-6})}(Z_j(t)-e^{-10n})\le c_P(j,L)\le Z_j(t).        \tag{9}
~~~

In fact with $u_i=(1-\cos(2\pi v_i^{\mathsf T}y))/2$, the factors for $c_P$ are $(1-u_i)^L$ and those for $Z_j$ are $e^{-Lu_i}$. Where $L\sum u_i\le10n$ the log discrepancy is at most $O(L\sum u_i^2)=O(n^2/L)$. The rest contributes at most $e^{-10n}$ to $Z_j$.

**Third**, with $t=n^8/2$, $t'=(n+1)^8/2$ and $j=n+1$, convexity of $\ln Z_j$ in the coupling gives

~~~math
          0\le\ln\frac{Z_j(t)}{Z_j(t')}
              \le\frac{2(t'-t)}{t}\ln\frac{Z_j(t/2)}{Z_j(t)} .        \tag{10}
~~~

In particular if $\ln Z_j(t)\ge-nh-o(n)$, the loss here is $o(1)$, since $2(t'-t)/t=O(1/n)$ and $\ln Z_j(t/2)\le-j\Phi_{4t}(h)\le-jh+o(1)$, taking $\Phi_c(0)=0$.

## Summing the comparison

Use just $P$ of degree at most $n$ in $S_{n+1}$, the remaining degree contributing at most $\exp(-6(n+1)\ln(n+1)+O(n))$ by (3) and (4). Terms with $c_P(n,n^8)<e^{-2n}$ contribute negligibly to both sums. Indeed the probabilities decrease under adding a position or increasing $L$ by the nonnegative cosine product, and

~~~math
                  \sum_{d\le n}\sum_{P\in\mathcal P_d}c_P(n,n^8)
                 \le e^{-nh}\sum_{d\le n}\exp(-2d\ln n+O(d))
~~~

by (3) and (4). For the remaining factors, (8), (9) and monotonicity in $L$ give

~~~math
             \frac{c_P(n+1,(n+1)^8)}{c_P(n,n^8)}
                        \le e^{-H(P)+O(n^{-6})}
                        \le e^{-h_n+O(n^{-6})}.
~~~

Here $\Phi_{8t}(H(P))$ differs from $H(P)$ by exponentially little in $t$. Squaring, summing and using (7) proves (2) and the upper ratio bound of (1).

For the lower bound we give the details of selecting the relevant terms. For any fixed $\delta>0$, factors of degree $d\ge\delta n/\ln n$ contribute at most $e^{-2nh-(6\delta-o(1))n}$ to $S_n$ by (3) and (4). At smaller degrees there are at most $\exp((2\delta+o(1))n)$ candidates. For any fixed $\epsilon>\delta$, the ones there with $c_P(n,n^8)<e^{-n(h+\epsilon)}$ thus also contribute exponentially little relative to (6). Taking $\epsilon$ to zero sufficiently slowly with $\delta=\epsilon/2$ shows that a fraction $1-o(1)$ of $S_n$ is carried by factors with

~~~math
                      c_P(n,n^8)\ge e^{-nh-o(n)}
~~~

uniformly. For all these factors (8) gives $Z_{n+1}(t)\ge e^{-h-o(1)} Z_n(t)$, since $Z_n(t)\ge c_P(n,n^8)$. Now (10) allows the change to $t'$ with log loss $o(1)$ and (9) at $t'$ retains the same estimate for the polynomial probabilities. We conclude

~~~math
                   S_{n+1}\ge e^{-2h-o(1)} S_n .
~~~

Together with (6) and (7) this proves (1).

The unsolved inequality now concerns just the change in probability of the same event in two consecutive finite experiments. A first strict drop alone cannot certify a gap. A fixed lower bound on its relative size infinitely often would do so, by (1).
