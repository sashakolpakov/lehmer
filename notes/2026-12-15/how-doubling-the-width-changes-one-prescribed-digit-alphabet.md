# How doubling the width changes one prescribed digit alphabet

At an odd prime $p$ and a multiplier $x\in\mathbb F_p^\times$, let $K_j(p,x)$ be the least positive integer $k$ for which every residue is a sum $\sum_{i=0}^{j-1}a_i x^i$ with $0\le a_i\le k$. Write $\ell=\log 2$, $n=\lceil\log_2p\rceil$, and prescribe the integer digit cap

~~~math
 b(u)=\lfloor\log_2\lfloor\log_2 u\rfloor\rfloor,
               \qquad B_n=n^{b(n)} \quad(n\ge4).
~~~

All unmarked logarithms are natural. For each fixed real $t>1$ put

~~~math
 E_t=\limsup_{p\to\infty}
      \max_{\substack{\mathop{\mathrm{ord}}_p(x)\ge n\\K_n(p,x)\le B_n}}
                       \frac{\log K_{\lceil tn\rceil}(p,x)}{\log B_n}.
~~~

Let $`h_*`$ be the infimum of $\log M(\alpha)$ over nontorsion algebraic units. Then

~~~math
               E_t=\max\left(0,\frac{\ell-t h_*}{\ell-h_*}\right).      \tag{1}
~~~

The maxima are nonempty. For $x=2$, ordinary binary integers through $2^n-1$ cover the field, and $2^r\equiv1\pmod p$ forces $2^r\ge p+1$. Also $`h_*<\ell`$, as witnessed by the golden ratio. At $t=2$, a strict uniform power saving from the single prescribed cap at doubled width is equivalent to a positive gap. More quantitatively, $E_t\le1-\delta$ for $0<\delta\le1$ implies $`h_*\ge\ell\delta/(t-1+\delta)`$. Establishing a strict saving on the unrestricted multipliers in the maximum remains open.

In integers, the open assertion for doubled width asks for $r\ge2$ and $n_0$ such that for every odd prime with $n\ge n_0$ and each $x$ of order at least $n$,

~~~math
                  K_n(p,x)\le B_n\quad\Longrightarrow\quad
                           K_{2n}(p,x)^r\le B_n^{r-1}.
~~~

A proof for one such $r$ gives $`h_*\ge(\log 2)/(r+1)`$. Conversely $`h_*>0`$ makes $E_2<1$, so one can choose $r$ with $1-1/r>E_2$ and use the definition of the upper limit.

## Two estimates for a digit cap

Write $L=\log p$. Suppose that all residues are covered at width $j$ with cap $k$, and a monic minimal polynomial $P$ of a unit reduces to zero at $x$. Write $d=\deg P$ and $H=\log M(P)$. Each modular sum comes from a native sum at a root of $P$. Scale each embedding coordinate $\sigma$ by $\max(1,|\sigma\alpha|^{j-1})$. The scaled coordinates have modulus at most $jk$, and distinct native points have maximum coordinate distance at least $e^{-(j-1)H/d}$ by the integral norm of the difference. Comparing disjoint balls of half that radius, in the maximum norm on the $d$ real embedding dimensions, gives

~~~math
             L\le (j-1)H+d\log(1+2jk).                                  \tag{2}
~~~

This bound is uniform in $P$. [Native box bound and its reduction](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

There is an absolute $C>1$ with the following inverse. Let $w>2L/j$, $a=\lfloor L/w\rfloor<j/2$. If

~~~math
                 K_j(p,x)>\left\lceil C e^w\sqrt{\log(2j)}\right\rceil,
~~~

there are an integer $1\le k\le a$ and a primitive integral polynomial $F$ with $F(x)=0\pmod p$, $\deg F\le k$, and

~~~math
                   L>(j-2k)\log M(F)+wk.                                 \tag{3}
~~~

Here one can take a larger absolute $C$ to absorb integer rounding. For completeness, in the coefficient lattice of relations at each width $u\le j$ take the rational span of the sublattice through the last slope at most $w$. Its codimension $k_u$ is at most $a$, and every positive-rank sublattice of the orthogonal quotient has determinant greater than $`e^{w\,\mathrm{rank}}`$. If $k_u=0$, the dual of the relation lattice scaled by $e^{-w}$ is weakly stable. The cube covering theorem then gives integral representatives of every coset with coordinates bounded in magnitude by $e^w\sqrt{(4e/\pi)\log(2u)}$. Translating all digit words by the same integral vector gives the stated nonnegative cap, contradicting its failure. Thus $k_u>0$. The two padding maps preserve the low spans. Starting at $u=a+1$, the codimensions are nonincreasing. At the last equal adjacent pair $u,u+1$, write $k=k_u$. The later strict drops give $j-u\le k$. The low span consists of the fitting multiples of one primitive polynomial $F$ of degree at most $k$ vanishing at $x$. Its saturated lattice of shifts has determinant at least $M(F)^{u-k}$, by reflecting roots in the unit circle and taking a triangular Gram minor. The complementary determinant exceeds $e^{wk}$, and their product is $p$. These inequalities give (3). [Equal adjacent pair and shift determinant](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/abs/2610.29238)

## Upper bound at every prime

Let $m=\lceil tn\rceil$. Consider a sequence of qualifying marks with $\log K_m/\log B_n$ bounded below by a positive constant. Take

~~~math
              w=\log K_m-\tfrac12\log\log(2m)-\log(3C).
~~~

Then $w\gg_t\log B_n$ on that sequence, with the implicit constant also depending on its positive lower bound. The cap in (3) fails for large $p$ and $a=O(n/\log B_n)=o(n/\log n)$. In particular $w>2L/m$. Choose a primitive irreducible factor $P$ of $F$ which reduces to zero at $x$ and normalize its leading coefficient to be positive. Since $m>2k$ and $w>2L/m$, (3) implies $\log M(F)<L/m<\ell$ for large $p$. Both endpoint coefficients of $P$ have magnitude one, since its constant term is nonzero for a factor marked at $x\ne0$ and both magnitudes are at most $M(P)<2$.

This factor is noncyclotomic. A cyclotomic factor of conductor $r$ would have $`r\ge\mathop{\mathrm{ord}}_p(x)\ge n`$. Sorting the distinct prime divisors of $r$ and using $p_i/(p_i-1)\le(i+1)/i$ at the $`i`$th prime gives $r/\varphi(r)\le1+\log_2r$. Hence $\varphi(r)\ge n/(1+\log_2 n)>a$ eventually, contradicting the degree bound. We have obtained $d=\deg P\le k$ and $`h_*\le H=\log M(P)\le\log M(F)`$.

Since $w>2H$, (3) yields $w< (L-mH)/d+2H$ and $L-mH>0$. The base cap condition and (2) give $d\ge (L-(n-1)H)/\log(1+2nB_n)$. Therefore

~~~math
 \frac{w}{\log B_n}
 \le \frac{L-mH}{L-(n-1)H}
                  \left(1+O\left(\frac{\log n}{\log B_n}\right)\right)
        +O\left(\frac1{\log B_n}\right).
~~~

The fraction decreases with $H$ on this range. Replace $H$ by $`h_*`$, use $L/n\to\ell$, and observe that $w/\log B_n$ and $\log K_m/\log B_n$ have the same limit points. This proves the upper bound in (1), including when a positive subsequential limit would contradict $`t h_*\ge\ell`$.

## Realizing the bound in a prescribed prime-size interval

If $`h_*\ge\ell/t`$, nonnegativity completes the proof. Otherwise fix any nontorsion algebraic unit $\alpha$ of logarithmic measure $H<\ell/t$. We can take a sequence of degrees $d\to\infty$ with exactly the same $H$. Namely for all sufficiently large odd primes $s$, $\alpha$ cannot be an $`s`$th power in $\mathbb Q(\alpha)$. Such a root would be a unit, and the image of $\alpha$ is nonzero in the free part of its unit group. Capelli's criterion gives irreducibility of $T^s-\alpha$ over that field. The degrees of its roots over $\mathbb Q$ grow by the factor $s$, while their absolute logarithmic heights decrease by $s$, preserving $\log M$. Denote the resulting unit by $\beta$ and its minimal polynomial by $P$. [Capelli's criteria, Theorems 8.1 and 8.2](https://arxiv.org/pdf/0904.3057#page=27)

For each such degree put

~~~math
      N=\left\lceil\frac{d\log d\,(b(d)-1/2)}{\ell-H}\right\rceil,
                     \qquad X=2^N.
~~~

In $X<p<2X$ we have $n=N+1$. There are $X^{1-o(1)}$ rational primes in this interval with a reduction of $\beta$. Indeed the discriminant of the degree-$`d`$ field divides the polynomial discriminant, whose magnitude is at most $d^d e^{2(d-1)H}$ by the Vandermonde determinant. The degree-one prime estimate gives a lower count of $X\exp[-O_H(d\log d)]/(d\log X)$ since $d\log d=o(\log X)$. The estimate uses the relative-error prime ideal theorem for the trivial extension, retaining a possible exceptional zero in its main term. The field-index primes all lie below $X$ eventually by the same discriminant bound. Also remove primes dividing any norm $N(\beta^i-1)$ with $1\le i\le(2X)^{1/3}$. The sum of their logarithmic absolute values is $O(dX^{1/3}+H X^{2/3})$, so all remaining roots have order greater than $p^{1/3}$. [Uniform degree-one prime count on a dyadic interval](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions) · [Thorner and Zaman, Theorem 1.1](https://arxiv.org/abs/1803.02823)

We may make one further deletion independent of the root and common to widths $j=n,m$. Write

~~~math
                  U_j=\frac{L-(j-1)H}{d},\qquad w_j=U_j+2H+1.
~~~

Because $tH<\ell$, both $w_j\gg_{H,t}n/d\to\infty$ and $\lfloor L/w_j\rfloor\le C_{H,t}d$. For sufficiently large $d$, failure of the inverse's cap at $w_j$ would give (3) with $k\le C_{H,t}d$ and $\log M(F)<L/j<1$. There are only $\exp(O_{H,t}(d))$ primitive irreducible polynomials $Q$ of degree at most $C_{H,t}d$ and $M(Q)\le e$, normalized up to sign. Exclude primes dividing $`\mathop{\mathrm{Res}}(P,Q)`$ for any such $Q\ne P$. These are nonzero integers with logarithmic magnitude $O_{H,t}(d^2)$, for example by Hadamard on the Sylvester matrix using the coefficient bound $`\|Q\|_1\le2^{\deg Q}M(Q)`$. Thus at most $\exp(O_{H,t}(d))$ primes are removed. [Dubickas and Konyagin, polynomial census for bounded Mahler measure](https://doi.org/10.4064/aa-86-4-325-342)

At a remaining root $x$, an irreducible factor of $F$ marked at $x$ must equal $P$. Then $k\ge d$, $\log M(F)\ge H$, and the right side of (3) is at least $jH+(w_j-2H)d=L+H+d$, a contradiction. Consequently at both widths the cube covers at the stated cap. Together with (2) this proves the two one-sided estimates

~~~math
       U_j-O_t(\log n)\ \le\ \log K_j(p,x)
                 \le\ U_j+O_{H,t}(\log\log(3n)),\qquad j=n,m.           \tag{4}
~~~

Finally $d\le n\le d^2$ eventually and $\log n/\log d\to1$. More precisely $\lfloor\log_2 n\rfloor<2\lfloor\log_2 d\rfloor$ eventually, so $b(d)\le b(n)\le b(d)+1$. Our choice of $N$ gives $U_n=(b(d)-1/2)\log d+O_{H}(1/d)$. The upper error in (4) is $o(\log d)$, so $\log K_n\le b(n)\log n$ at these primes. At the same time $U_n/\log B_n\to1$ and

~~~math
        \frac{U_m}{U_n}\longrightarrow\frac{\ell-tH}{\ell-H}.
~~~

The lower error in (4) is $o(\log B_n)$ because $b(n)\to\infty$. The surviving marks therefore contribute the displayed limit to $E_t$. Taking $H$ down to the infimum proves (1), also if the infimum is attained.
