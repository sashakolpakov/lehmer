# Finitely many source pairs for slow ordinary binary words on a fixed curve

Fix an integer polynomial $F(X,Y)$, absolutely irreducible with positive degree in both variables. Suppose its zero set in the two-dimensional torus is not a translate of a subtorus by a torsion point. In particular this covers every fixed rational fractional linear map except $X,-X,1/X,-1/X$. For $p$ prime, $n=\lceil\log_2p\rceil$ and $z\in\mathbb F_p^\times$, let $Y_n(z)$ count the ordinary binary subset sums of $1,z,\ldots,z^{n-1}$. Let $K_n(z)$ be the inverse probability that two independent fair binary sums agree. Then $Y_n(z)\ge K_n(z)$.

For every fixed $0<\epsilon<1$, there is a **finite set of algebraic unit pairs** on $F=0$, independent of $p$, such that the following holds on density-one primes. Every pair $x,y\in\mathbb F_p^\times$ with
~~~math
                      F(x,y)=0,\qquad K_n(x)K_n(y)\le p^{1-\epsilon}     \tag{1}
~~~
is a simultaneous reduction of one of these pairs. Neither multiplicative order is restricted.

In particular, fix $\delta>0$. If $\operatorname{ord}_p(x)\ge n$ and $K_n(y)\le p^{1-\delta}$ anywhere on this curve, then $K_n(x)\ge p^{c(F,\delta)}$ with $c(F,\delta)>0$ uniformly on density-one primes. This is exponential growth at the original multiplier from any fixed entropy deficit at its companion.

A more quantitative bound holds when $x$ has order at least $n$. Put $g=(\ln Y_n(x))/n$. On a density-one prime set, along every sequence of such points on the curve with $g\to0$,
~~~math
        \limsup\frac{\ln(p/K_n(y))\,\ln(1/g)}{ng^2}\ \le\ \frac18 .    \tag{2}
~~~
For example this applies to the circle-preserving map $y=(2x+1)/(x+2)$ as well as the shift $y=x+1$. Both words use the original two digits at consecutive powers. [Earlier projective tests at fractional powers](../2026-12-15/binary-growth-from-one-projective-image-of-a-fractional-power.md)

## Heights on the curve

Write $h(z)$ for absolute logarithmic Weil height and $H(z)=\deg(z)\,h(z)$ for logarithmic Mahler measure. There are $c_F>0$ and a finite set of points on the curve such that elsewhere $h(\alpha)+h(\beta)>c_F$. Indeed a sequence of distinct points violating this would be strict for torus equidistribution. Each proper algebraic subgroup is contained in a finite union of torsion translates of proper subtori, each intersecting the curve in finitely many points. Bilu's theorem would give product circle measure as the weak limit of the conjugate pairs. All pairs lie on the same closed curve over $\mathbb Q$, whose product circle measure is zero by taking vertical sections. [Bilu, Theorems 1.1 and 5.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

The degrees of the two coordinates are comparable up to constants depending on $F$, since the degree of their common field over either coordinate field is at most the degree of $F$ in the other variable. No specialized coordinate makes the equation identically zero in the remaining variable, by absolute irreducibility. Consequently (i) at $H(\alpha),H(\beta)\le B$ only finitely many pairs occur for fixed $B$, by Northcott, and (ii) at $H(\alpha),H(\beta)\le\ln(2n)$ both degrees are $O_F(\ln(2n))$.

Use the native Gaussian bound for fair binary words. If $z$ is an algebraic unit, its collision probability $c_n(z)$ satisfies
~~~math
 c_n(z)\le 2^{-n}\left(\sum_{j\in\mathbb Z}2^{-M(z)^2j^2}\right)^n .
~~~
For a nonzero algebraic number that is not a unit the exact probability is $2^{-n}$, because a nontrivial word difference has its two end coefficients equal to $\pm1$ after trimming an initial power. [Gaussian bound for ordinary binary sums](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

## Removing simultaneous modular collisions without algebraic lifts

Work on $X=2^{n-1}<p<2X$. Draw two independent random difference polynomials $U,V$, each the difference of two width-$n$ fair words. The probability either is the zero polynomial is at most $2^{1-n}$. For each nonzero draw trim the initial powers of the variable and make the leading signs positive. The irreducible factors of the resulting monic polynomials are unit polynomials. Their individual Mahler measures are at most $n$, by the coefficient-length bound and multiplicativity.

For each irreducible factor $P$ of $U$ form the nonzero integer polynomial
~~~math
                    Q_P(Y)=\operatorname{Res}_T(P(T),F(T,Y)).
~~~
Its degree is $O_F(n)$ and its log coefficient length is $O_F(n+\ln M(P))$. Indeed it is the product of $F(\alpha,Y)$ over roots of $P$ and each factor has coefficient length at most $\|F\|_1\max(1,|\alpha|)^{\deg_X F}$. Count the dyadic primes dividing the content of $Q_P$, and those dividing the nonzero integer resultants $\operatorname{Res}(S,V)$ for its primitive irreducible factors $S$ which do not divide $V$. Altogether at most $n^{O_F(1)}$ primes are counted per draw: use $\ln|\operatorname{Res}(S,V)|\le(\deg S)\ln n+n\ln M(S)$ and $M(S)\le\|Q_P\|_1$.

At a prime outside this draw's count, if $U(x)=V(y)=F(x,y)=0$, then there are factors $P\mid U$, $S\mid V$ reducing to zero at $x,y$, respectively, and a native pair on $F=0$ with these minimal polynomials. This follows by evaluating the resultant at $y$ and factoring $Q_P$ modulo $p$. By Markov, except at $O_F(n^{O_F(1)} X^{1-\epsilon/2})$ dyadic primes the probability of belonging to the draw's count is at most $X^{-1+\epsilon/2}$. This estimate applies to every marked pair at each retained prime.

For the native matches, the preceding degree bound puts both degrees at $O_F(\ln n)$. There are only $\exp(O_F((\ln n)^2))$ possible pairs of coordinate polynomials: their coefficients have magnitude at most $n 2^{O_F(\ln n)}$. Choose $B=B(\epsilon)$ large enough that $H(z)>B$ implies $c_n(z)\le 2^{-n(1-\epsilon/4)}$. By independence the event that a particular $P$ divides $U$ and a particular $S$ divides $V$ has probability at most the product of their native collision probabilities. Thus all matches with $\max(H(P),H(S))>B$ have combined probability $O_F(X^{-1+\epsilon/3})$ for large $X$ (constants may depend on $\epsilon$). With the zero draws and the Markov error included this is smaller than $p^{-1+\epsilon}$, the joint collision probability required in (1).

The remaining native pairs with both measures bounded form a fixed finite set as above. One last finite exclusion ensures the roots at a marked pair reduce compatibly: fix a common splitting field of the finite coordinate lists and remove prime divisors of every nonzero $F(\alpha',\beta')$ for choices of conjugates. At any remaining prime choose lifts at one prime of that splitting field. Since $F(x,y)=0$, those two actual lifts lie on $F=0$. This proves (1).

For the positive original exponent, take $\epsilon=\delta/2$ (it suffices that $0<\delta<1$). Off the finite list, (1) immediately gives $K_n(x)>p^{\delta/2}$. On the list, a torsion first coordinate has bounded reduction order. At each remaining fixed unit $\alpha$ take a stride $a$ making one conjugate of $\alpha^a$ have modulus at least two. Its consecutive binary powers are dissociated in characteristic zero. Among original positions up to $bn$, for a sufficiently small fixed $b>0$, all the resulting signed differences of the powers of $\alpha$ have log absolute norm at most $d\ln(2n)+bnH(\alpha)<\ln p$. Dissociation therefore holds in characteristic $p$ on at least $\lfloor bn/a\rfloor$ original sites. Their uniform subword has collision probability $2^{-\lfloor bn/a\rfloor}$, and convolution with the other independent bits can only decrease it. Taking the minimum over the finite set proves the asserted positive exponent.

## The deficit at a slow first coordinate

The measured inverse at an eligible $x$ gives a monic irreducible nontorsion unit polynomial $P$ of degree $d\le n$ vanishing at $x$, with $H(P)\le g+O(e^{-c/g})$. On a dyad the list needed for $g\le t$ has size at most
~~~math
               \exp\left[\left(\tfrac18+o(1)\right)
                                  nt^2/\ln(1/t)\right]
~~~
uniformly as $t\downarrow0$. Also $g\gg(\ln n)^{-3}$ by the measured bound and Voutier. [Measured inverse and catalogue, (1) and (3)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Use bins with adjacent endpoints of ratio $1+1/\ln n$ in this range. At each listed $P$ use $Q_P$ above. Its roots $\beta$ are nonzero whenever they reduce to a nonzero $y$, and each is paired with a conjugate $\alpha$ of $P$. For sufficiently small $t$ the finite exceptions in the height theorem disappear by $0<H(P)\le t+O(e^{-c/t})$, restricting the list to this measure range. Thus $H(\beta)\ge c'_F d$, by the comparable degree bounds and $h(\alpha)\to0$. Furthermore $d\ge\tfrac13\exp(c't^{-1/3})$ by Voutier. The native collision estimate, including the nonunit case, gives uniformly at every such coordinate $c_n(\beta)\le2^{-n}\exp(o(nt^2/\ln(1/t)))$.

Sieve the content primes of these $Q_P$. For each of their irreducible factors $S$ sum, over all dyadic primes and nonzero scalar roots $y$ of $S$, the excess of the modular binary collision probability over $c_n(\beta)$. This sum is $n^{O_F(1)}$ per label: average the preceding nonzero resultant divisor bound over one word difference, counting at most $\deg S$ roots per prime. Native equalities reduce at every such root, and a nonnative collision makes the prime divide the nonzero resultant. Summing over factors costs only a polynomial. Thus at every mark the excess is at most
~~~math
                    X^{-1}\exp\left[(\tfrac18+\delta)
                               nt^2/\ln(1/t)\right]
~~~
except at $o(X/\ln X)$ primes on each dyad, for any fixed $\delta>0$ and sufficiently small bin cutoff. Indeed the list estimate leaves an exponential saving after Markov, since $nt^2/\ln(1/t)\gg\ln n$ uniformly, and there are polynomially many bins. The content primes also cost $o(X/\ln X)$ by taking the cutoff small. Summing the native probability and the excess, then using $p/X\le2$ and $t/g\to1$, gives the coefficient $1/8+\delta$ in (2). A diagonal choice of successive dyadic tails as $\delta\downarrow0$ gives a single relative-density-one set for (2). Neither the constant in the toric height bound nor the finite source list in (1) has been made explicit here.

## A growing order at the second coordinate

Fix $0\le\kappa<1/2$. On density-one primes, along every sequence of points $F(x,y)=0$ with $r=\operatorname{ord}_p(y)\to\infty$ and $r\le p^{\kappa+o(1)}$,
~~~math
                        K_n(x)\ge p^{1-2\kappa-o(1)}.                   \tag{3}
~~~
In particular a diverging subpower order at the companion forces nearly full ordinary binary growth at $x$. No order restriction on $x$ is needed. If one prescribes just one allowed order per dyad before testing the primes, tending to infinity and bounded by $X^{\kappa+o(1)}$, the exponent in (3) improves to $1-\kappa-o(1)$.

To see this, fix $\eta>0$ and briefly use the larger cap $R=\lfloor(2X)^{\kappa+\eta}\rfloor$. Draw only the first difference $U$ in the resultant argument and replace $V$ successively by $Y^r-1$ for $1\le r\le R$. For each primitive irreducible $S$ in a $Q_P$ the log of any nonzero $\operatorname{Res}(S,Y^r-1)$ is bounded by $(\deg S)\ln2+r\ln M(S)$. Thus all nonnative divisors together cost $R^2 n^{O_F(1)}$ per draw, or $R n^{O_F(1)}$ with one prescribed order. Markov makes the probability of a nonnative event at most $X^{-1+2\kappa+3\eta}$ except at $O_F(X^{1-\eta}n^{O_F(1)})$ primes. For the single order replace $2\kappa+3\eta$ by $\kappa+2\eta$.

At a native match, $\beta$ is a root of unity, $P\mid U$, and $H(\alpha)\le\ln n$. The height and degree bounds put both degrees at $O_F(\ln n)$. Thus the same small catalogue contains all first-coordinate polynomials, independently of the order cap. For a fixed sufficiently large $B=B(\eta)$ the total probability of such a draw with $H(\alpha)>B$ is at most $X^{-1+\eta}$. With $H(\alpha)\le B$ there are only finitely many native pairs since $H(\beta)=0$. Once $r$ exceeds the orders of all their second coordinates none reduces to the observed $y$. Together with the probability $2^{-n}$ of a zero draw these estimates prove (3), on diagonalizing over small rational $\eta$. The density-one set can also serve all fixed order exponents by diagonalizing over rational caps from above.

## A bound within a factor of the square of the width

Let $\omega(n)\to\infty$ be arbitrarily slow and fixed in advance. There is a **single finite set $E_F$ of native unit pairs**, independent of the allowed entropy deficit, such that on density-one primes
~~~math
   K_n(x)K_n(y)\gg_F\frac{p}{n^2\omega(n)}
   \quad\text{if}\quad F(x,y)=0,\quad
   \min(\operatorname{ord}_p x,\operatorname{ord}_p y)\ge n             \tag{4}
~~~
unless $(x,y)$ reduces from $E_F$. For **consecutive** nonzero $x,x+1$ the same estimate holds with no order hypothesis, apart from $x^2+x+1=0$. This improves the polynomial loss $n^8$ in the simultaneous rational-difference estimate at this one fixed shift. [Native adjacent-pair classification and earlier rational-difference bound](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md)

First sharpen the divisor accounting per pair of nonzero draws. The distinct $P\mid U$ have total degree at most $n$ and total log measure at most $\ln n$. In the elimination proof this gives $\sum_P\deg Q_P=O_F(n)$ and $\sum_P\ln\|Q_P\|_1=O_F(n)$. Summing the bounds for the nonzero $\operatorname{Res}(S,V)$ over all the primitive factors $S$ and then all $P$ costs $O_F(n\ln n+n^2)$. The log contents cost another $O_F(n)$. Dividing by $\ln X\asymp n$ gives **only $O_F(n)$ counted dyadic primes per draw**. Thus outside $O_F(X/(n\omega(n)))$ primes the probability of a counted draw is at most $n^2\omega(n)/X$.

At each marked $x$ there is at most one possible first-coordinate polynomial $P$ for all native matches across all draws; the same holds for $S$ at $y$. Indeed their degrees are $O_F(\ln n)$ and measures at most $n$. Two distinct such monic irreducibles would have a nonzero resultant divisible by $p$, whereas its log absolute value is $O_F((\ln n)^2)<\ln p$. Here use $|z-z'|\le2\max(1,|z|)\max(1,|z'|)$ for pairs of roots. The probability of all native matches can therefore be bounded by one product $c_n(\alpha)c_n(\beta)$, without multiplying by the size of a source catalogue.

For pairs of nontorsion coordinates of sufficiently large degrees the native product is at most $2^{-n}$. More explicitly, write $d=\max(\deg\alpha,\deg\beta)$. By the height bound on the curve and comparability of degrees, one coordinate has $H\ge c'_F d$ for all large $d$. Its per-site collision entropy is at least $\ln2-O(2^{-\exp(2c'_F d)})$ by the Gaussian estimate. The other nontorsion coordinate has $H>2/\ln^3(3d)$ by Voutier. Its per-site collision entropy is at least $(1-e^{-2H})/2\gg1/\ln^3(3d)$ by the native largest-atom inequality. The second contribution exceeds the first loss for all sufficiently large $d$, proving the product bound uniformly in $n$. [Finite native largest-atom inequality, (1)](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

At bounded degrees the native coordinates of a match have every conjugate of modulus less than two, by dominance of the leading term in the trimmed signed word. Consequently there are only finitely many such coordinate polynomials at all widths; take their pairs on $F=0$ as $E_F$. Removing finitely many primes ensures compatible reduction of their conjugates as before. A torsion coordinate of a native match has degree $\varphi(t)=O_F(\ln n)$ for its order $t$, so $t\le2\varphi(t)^2=O_F((\ln n)^2)<n$ eventually. The order of its reduction cannot exceed $t$, excluding this case in (4). These estimates with the zero-draw probability prove (4).

For the consecutive pair, use the cited all-width native estimate $c_n(\alpha)c_n(\alpha+1)\le2^{-n}$ whenever both are nonzero, except at $\alpha^2+\alpha+1=0$. That exception requires $x^2+x+1=0$ at reduction. This replaces the degree and order exclusions by the one stated quadratic. At either exceptional residue both words do have bounded multiplicative period.
