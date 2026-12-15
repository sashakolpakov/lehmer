# The integer counted by excess residue gcd degrees

Fix $r\ge3$ and a monic irreducible nontorsion unit polynomial $P$ which divides a nonzero signed polynomial. A signed polynomial has coefficients in $`\{-1,0,1\}`$. Form $r$ independent differences of pairs of uniform binary words of width $n$, conditioning each difference to be divisible by $P$. Strip initial powers of $X$ from every nonzero difference and normalize its leading coefficient to one, obtaining $W_i$.

Let $G$ be the rational monic gcd of **all** stripped, normalized nonzero signed multiples of $P$. For each rational prime $p$ let $B_p$ be the monic gcd of all their quotients by $G$ after reduction modulo $p$. These quotients are integral and have constant term $\pm1$. If any sampled row is zero or their rational gcd differs from $G$, put $D=\infty$. Otherwise define

~~~math
    D=\prod_p p^{\deg E_p},\qquad
    E_p=\frac{\gcd(\overline{W_1/G},\ldots,\overline{W_r/G})}{B_p}.
~~~

Then for every positive integer $m$,

~~~math
              \lim_{n\to\infty}\Pr(D=m)
               =\frac{\zeta(r)}{\zeta(r-1)}\frac{\varphi(m)}{m^r}.       \tag{1}
~~~

The laws converge in total variation. Every prime is included, even when $B_p$ has positive degree. The result extends the probability of an integral Bézout identity when each $B_p=1$. For example the limiting probability for $D=2$ is precisely $2^{-r}$ times that for $D=1$. The Dirichlet transform of the limiting law at a real $s\ge0$ is $\zeta(r)\zeta(r+s-1)/(\zeta(r-1)\zeta(r+s))$. [Integral gcd theorem and its prime tail](when-three-ordinary-binary-collisions-generate-the-integer-ideal.md)

## The finite integer behind the product

Finitely many signed multiples already have rational gcd $G$. Their quotients generate an ideal containing a nonzero integer $b$ by rational Bézout. Thus $B_p=1$ for $p\nmid b$. At each prime dividing $b$, finitely many more witnesses attain $B_p$ since polynomial gcd degrees can decrease only finitely many times. Take the union. For all $n$ past their maximum width, using only signed multiples through width $n$ gives the same $G$ and all the same $B_p$ simultaneously.

For any finite list of monic integral polynomials $U_i$ with rational gcd one, the additive group $A=\mathbb Z[X]/(U_i:i)$ is finite. The ideal contains a nonzero integer and a monic polynomial. At each prime,

~~~math
              |A/pA|=p^{\deg\gcd(\bar U_i:i)}.
~~~

In particular $\rho(A)=\prod_p|A/pA|$ is the product of the radicals of the nonzero Smith invariant factors. It can be computed by reducing the other polynomials and their shifts modulo one monic member and taking Smith form. For a member of degree $d>0$ the shifts of exponents $0,\ldots,d-1$ suffice, since higher powers reduce integrally. A member equal to one gives the trivial group. Taking $A_{\rm sample}$ from the sampled quotients and $A_{\rm all}$ from the fixed witnesses above gives $D=\rho(A_{\rm sample})/\rho(A_{\rm all})$. This counts the dimensions of the first residue layers. Higher powers in the Smith invariants can change the order of the integral quotient while preserving $D$.

At width six for $P=X^2-X-1$, the only finite values of $D$ for $r\ge3$ are $1,2,8$. Their conditional probabilities have common denominator $148^r$ and respective numerators

~~~math
        84^r-20^r,\qquad 20^r-16^r-4^r,\qquad 4^r-2\cdot2^r .
~~~

Indeed the four nonzero quotients $1,X^2+1,X^3+1,X^3-1$ have respective weights $64,16,2,2$ and the zero row has weight $64$. Any pair of distinct nonconstant quotients has rational gcd one. The resultant of $X^2+1$ with either cubic has absolute value two, and their gcd modulo two is $X+1$. The two cubics have resultant of absolute value eight and coincide modulo two. Thus a tuple with no unit quotient gives $D=2$ if the quadratic and a cubic both occur, and $D=8$ if both cubics occur without the quadratic. All other all-nonconstant tuples have excess rational gcd. [Exact weights of the signed returns](when-three-ordinary-binary-collisions-generate-the-integer-ideal.md)

## The local law, including forced factors

Before stripping the row and normalizing its sign, write its difference as $W$. The residual polynomial $V_p=\overline{W/G}/B_p$ is well defined, taking it to be zero for the zero row. Stripping and changing sign preserve all divisibility events at monic irreducibles $Q\ne X$. The stripped quotients have nonzero constant terms, so their gcd always excludes $X$.

Fix finitely many primes and at each one a modulus $F_p$ with $F_p(0)\ne0$, allowing powers of irreducibles. The tuple of residues $V_p\bmod F_p$ tends to uniform on the product of the additive quotient rings. Indeed the normalized fixed witnesses, divided by $B_p$ after reduction, have gcd one at each prime. Their shifts span the whole quotient there. Across different primes the orders of these additive groups are coprime, so the simultaneous shifts span the product. Any nontrivial character therefore detects a shift of one witness. Since $X$ is a unit of finite order in this product, detection recurs on a positive density of disjoint translates. The conditioned binary switch estimate damps this character exponentially. Fourier inversion proves uniformity. The $r$ rows remain independent. [Conditioned switch estimate](the-common-integer-factors-of-two-random-binary-collisions.md#a-bound-using-only-the-width-and-size-of-signed-relations)

For $Q\ne X$ of degree $f$, the limiting probability that $Q^j$ divides all $r$ residual polynomials is $p^{-rfj}$. These valuations are asymptotically independent over any finite set of pairs $(p,Q)$, by the preceding test with prime-power polynomial moduli.

At the good primes $B_p=1$, the three-row tail theorem shows that the probability of a common factor outside an expanding finite set of pairs has upper limit tending to zero. There are only finitely many remaining primes. At any one such fixed $p$, the normalized witness quotients have gcd one, so for every $Q$ one witness has nonzero residual value modulo $Q$. The grouped switch bound shows the single-row probability of a hit is at most $(p^{-1}+C_P\sqrt{k/n})^k$ for $1\le k\le\min(f,n-w+1)$, with $w$ the maximum witness width. Take $K=\lceil10\log n\rceil$. For $f\le K$ use $k=f$ and the at most $p^f$ irreducibles of degree $f$. For large $n$ the total at degree $f$ is at most $\theta_p^f$ with a fixed $\theta_p<1$, since $p(p^{-1})^r<1$. For $f>K$, expose the first nonzero row. It has at most $n$ candidate factors, and the remaining $r-1$ independent rows give total probability at most $n(3/5)^{K(r-1)}=o(1)$. Zero rows and rational gcds different from $G$ have vanishing probability by the rational gcd theorem. For the finitely many retained pairs, large multiplicities are controlled by the fixed power tests $p^{-rfj}$ as $j$ increases. Thus no additional local probability is lost at any prime. [Grouped switch estimate and good-prime exhaustion](when-three-ordinary-binary-collisions-generate-the-integer-ideal.md#the-order-of-a-root-and-the-dimension-of-a-stabilizer) · [Rational gcd isolation](the-common-integer-factors-of-two-random-binary-collisions.md)

At $p$ a particular monic $F$ with $F(0)\ne0$ consequently has limiting probability $c_p p^{-r\deg F}$ of being exactly $E_p$, where

~~~math
        c_p=\prod_{Q\ne X}(1-p^{-r\deg Q})
              =\frac{1-p^{1-r}}{1-p^{-r}} .
~~~

The product is over monic irreducibles of $\mathbb F_p[X]$. The identity follows by unique factorization, removing the factor $X$ from the generating series of monic polynomials. There are $\varphi(p^e)$ eligible monic $F$ of degree $e$, also for $e=0$. Multiplying over primes proves (1). The masses sum to one by the Euler product $\sum_m\varphi(m)m^{-r}=\zeta(r-1)/\zeta(r)$. Pointwise convergence on these atoms now gives total variation convergence, including vanishing mass at $\infty$.

## Prescribing the integer without choosing a source

Sample the $r$ differences without conditioning. Require every row to be nonzero and its joint stripped rational gcd to have **exactly one simple noncyclotomic irreducible factor**, denoted by $P$. Enumerate all stripped, normalized nonzero signed multiples of this $P$ through width $n$. Require their rational gcd $G_n(P)$ to equal the sampled rational gcd. For the sampled list and the enumerated list separately, divide by $G_n(P)$ and compute the two finite groups above. Finally require their $\rho$-ratio to equal the prescribed positive integer $m$. Denote this finite event by $A_{n,r,m}$.

Let $q_n(P)$ be the probability a single difference is divisible by $P$ and put $\gamma=\inf_P\lim_n-n^{-1}\log q_n(P)$ over nontorsion unit irreducibles. Then

~~~math
              \lim_{n\to\infty}-\frac1n\log\Pr(A_{n,r,m})=r\gamma.       \tag{2}
~~~

For the upper bound on probability it suffices to allow any common nontorsion irreducible. At bounded Mahler measure and degree below $n$ the number of possible polynomials is $\exp(o(n))$. Each costs at most $\exp(-rn\gamma)$ since $q_n(P)$ is supermultiplicative. For measures above a fixed cutoff $\log M(P)>H_0$, expose one nonzero row and test its at most $n$ possible factors in the remaining rows. Choose $H_0$ so the single-row atom bound $I(H_0)$ satisfies $(r-1)I(H_0)>r\gamma$. This is possible for every $r\ge3$ since $\gamma<\log(6/5)$ and $I(H)\to\log2$. [Counting and cutoff estimates](when-three-ordinary-binary-collisions-generate-the-integer-ideal.md#retaining-the-full-exponential-rate-question)

For the reverse inequality fix a source with collision rate arbitrarily close to $\gamma$ whose forced $G$ has only one simple noncyclotomic factor. That factor is $P$ itself. Such sources exist by the rational isolation theorem. At this fixed $P$ the enumerated gcds stabilize simultaneously at every prime. Condition all $r$ rows to vanish there. Formula (1) supplies a strictly positive limiting probability for the chosen $m$ and exact rational gcd $G$. The unconditional cost of these returns is $q_n(P)^r$. Taking the infimum proves (2). The value of $\gamma$ may still be zero. [Selection of a single simple nontorsion factor](the-common-integer-factors-of-two-random-binary-collisions.md#a-counting-problem-with-exactly-one-noncyclotomic-factor)
