# When a reciprocal pentanomial factorization is equivalent to a missing residue

Let $a>b>0$ be coprime and let $c,d$ be signs. Normalize the reciprocal signed pentanomial by its middle coefficient and exponent to obtain

```math
 G(T)=T^a\{1+c(T^a+T^{-a})+d(T^b+T^{-b})\}.
```

Write $G_{\rm nc}$ for the product of its noncyclotomic irreducible factors over $\mathbb Q$, with multiplicities. There is an absolute effective $a_0$ such that, for every $a\ge a_0$ and each $`q\in\{3,5\}`$, the following are equivalent.

1. $G_{\rm nc}$ has at least two distinct irreducible factors.
2. At some prime $p$ there is a nonzero root $x$ of $G$ such that $n=\lceil\log_2p\rceil\ge4a$, the order of $x^q$ exceeds $8a^2$, cancellation at $x$ occurs between exponent classes modulo $q$, and $(5^q+16a)S_n(x^q)$ misses a residue of $\mathbb F_p$.
3. Such a root exists at a positive proportion of the primes in every sufficiently large dyadic interval. One can choose the roots so that the proportion of missed residues tends to one.

Here $S_n(u)$ denotes the subset sums of $1,u,\ldots,u^{n-1}$. To test cancellation, write $G(T)=\sum_{j<q}T^j G_j(T^q)$ and check that at least one $G_j(x^q)$ is nonzero. The cutoff $a_0$ concerns the primitive exponents. The result makes no assertion that a factorization in item 1 exists above this cutoff. Such a factorization would give a nontorsion unit of Mahler measure strictly below $2^{1/5}$. [Finite missing-residue implication and its constants](when-a-short-binary-collision-forces-coverage-at-a-power.md#extracting-a-factor-of-measure-below-two)

## Two bounds on the measure of the entire pentanomial

By the Boyd–Lawton theorem, $\log M(G)$ tends uniformly over the four sign choices to the logarithmic measure of $1+U+U^{-1}+V+V^{-1}$ as $a$ tends to infinity. The shortest nonzero integer relation on $(a,b)$ has maximum norm $a$ by coprimality, and independent sign changes preserve Haar measure on the torus. The quantitative convergence theorem gives an effective cutoff. [Brunault, Guilloux, Mehrabdollahei and Pengo](https://www.numdam.org/articles/10.5802/aif.3611/)

For fixed $U=e^{it}$, Jensen's formula in $V$ gives a nonzero contribution exactly when $1+2\cos t>2$. Thus the limiting measure is

```math
 m=\frac1\pi\int_0^{\pi/3} f(t)\,dt,\qquad f(t)=\mathop{\mathrm{arcosh}}(1/2+\cos t).
```

The function $f$ is concave on this interval. Integrating the chords through $0,\pi/6,\pi/4,\pi/3$ gives $m\ge f(0)/12+f(\pi/6)/8+f(\pi/4)/12$. Direct comparison of hyperbolic cosines gives $e^{f(0)}>13/5$, $e^{f(\pi/6)}>9/4$ and $e^{f(\pi/4)}>15/8$. Since $(39/8)^2(9/4)^3>2^8$, this proves $m>(\log2)/3$.

For the upper bound, use the midpoint bound on the two half intervals and the monotonicity of $f$. Then $m\le (f(0)+f(\pi/4))/6$. The inequalities $e^{f(0)}<8/3$, $e^{f(\pi/4)}<19/10$ and $(76/15)^5<2^{12}$ give $m<2(\log2)/5$. For every sufficiently large primitive exponent pair, therefore,

```math
                  2^{1/3}\lt M(G)<2^{2/5}.                                      \tag{1}
```

All noncyclotomic factors in this range are reciprocal. Indeed a nonreciprocal irreducible factor and its distinct reversal would each have measure at least the plastic number, whose square exceeds the upper bound in (1). [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Repeated roots and fifth-root twists

Every signed reciprocal pentanomial of this form is squarefree. It suffices to treat coprime $a,b$, since a common power substitution preserves simple nonzero roots in characteristic zero. At a root $z$ put $u=cz^a$, $v=dz^b$, $A=u+u^{-1}$ and $B=v+v^{-1}$. Then $A+B=-1$. At a repeated root the logarithmic derivative gives $a(u-u^{-1})=-b(v-v^{-1})$. Squaring gives

```math
        (a^2-b^2)A^2-2b^2 A+3b^2-4a^2=0.
```

Both $A,B$ are algebraic integers since $z$ is a unit. If $A$ had degree two its norm would be $-4-b^2/(a^2-b^2)$, which is nonintegral by coprimality and $a^2-b^2>1$. Thus $A,B$ are rational integers. The derivative relation makes $(A^2-4)(B^2-4)$ a rational square, hence an integer square. Writing $t=A(A+1)$ gives $(A^2-4)(B^2-4)=(t-4)^2-4$. Integer squares differing by four have smaller square zero. The derivative relation then forces both $A,B$ to be $\pm2$, although their sum is $-1$. This proves simplicity.

Suppose the finite test has a missing residue. By the finite implication there is a nontorsion unit $\gamma$ with $\beta=\gamma^q$, $F=\mathbb Q(\gamma)=\mathbb Q(\beta)$ and $M(\gamma)<2^{1/q}$. A root $\alpha$ of $G$ satisfies $\alpha=\zeta\gamma$ for $\zeta^q=1$. Write $e=[F(\zeta):F]$. Since $\alpha^q=\beta$, one has $\mathbb Q(\alpha)=F(\zeta)$ and $M(\alpha)=M(\gamma)^e$. We show $e=1$ for $q=3,5$.

If $e>1$, then $\zeta$ is primitive and its conjugates over $F$ include $\zeta^{-1}$, since every nontrivial subgroup of $(\mathbb Z/q\mathbb Z)^\times$ for these two primes contains inversion. Put $u=c\gamma^a$, $v=d\gamma^b$. At both $Z=\zeta$ and $Z=\zeta^{-1}$ we have

```math
                1+Z^a u+Z^{-a}u^{-1}+Z^b v+Z^{-b}v^{-1}=0.                 \tag{2}
```

If precisely one of $a,b$ vanishes modulo $q$, subtraction forces the other coordinate to equal its own inverse. If $a\equiv\pm b\ne0\pmod q$, subtraction gives $u-u^{-1}=\pm(v-v^{-1})$. This forces $u=\pm v$ or $u=\pm v^{-1}$, hence torsion since $a>b>0$. Coprimality excludes simultaneous vanishing. These cases exhaust $q=3$.

At $q=5$ the remaining case has all four nonzero residues. Choose the primitive root in (2) so the exponents are $1,2$, replacing $v$ by $v^{-1}$ if necessary. Put $k=\zeta+\zeta^{-1}$, so $k^2+k=1$. With $A=u+u^{-1}$ and $B=v+v^{-1}$, addition and subtraction of (2) give

```math
 kA=(1+k)B-2,\qquad u-u^{-1}=-k(v-v^{-1}).
```

Consequently

```math
 0=((1+k)B-2)^2-4k^2-k^4(B^2-4)=4(B-2)(kB+k-1).
```

Thus $B=2$ or $B=k$, making $v=1$ or $v=\zeta^{\pm1}$. This again contradicts nontorsion. We have proved that the submitted $G$ has an actual factor of measure $M(\alpha)<2^{1/q}$ in either stride. By (1) the entire noncyclotomic part has larger measure, and squarefreeness gives a second distinct factor. This proves $2\Rightarrow1$.

## Reduction of a factorization

If item 1 holds, the upper bound in (1) and multiplicativity give a root $\alpha$ of a noncyclotomic factor with $M(\alpha)<2^{1/5}$. For either $q$, the fixed $G$ already involves cancellation across classes at $\alpha$. At least two exponent classes occur since their differences include $a,b$. A class vanishing separately at a nontorsion point needs at least three signed terms. Two such classes would require six terms.

On primes splitting completely in the normal closure of $\mathbb Q(\alpha)$, reduce $\alpha$ to $x$. The nonzero partial sum stays nonzero outside the prime divisors of a fixed norm. Since $\alpha^q$ is nontorsion, the order exceeds $8a^2$ outside finitely many further primes. For $L=5^q+16a$ fixed, the standard embedding-lattice count bounds $|LS_n(x^q)|$ by $O_{\alpha,L}(n^{\deg\alpha}M(\alpha^q)^n)$. This is $o(p)$ since $M(\alpha^q)\le M(\alpha)^q<2$. Chebotarev supplies the asserted positive proportion in dyadic intervals, proving $1\Rightarrow3\Rightarrow2$. [Bounded-digit count and prime density](when-a-short-binary-collision-forces-coverage-at-a-power.md#obtaining-a-fixed-binary-collision-from-a-small-unit)

## A necessary factorization at larger odd strides

For every prime $q\ge7$, a missing residue also requires at least two distinct noncyclotomic factors once $a\ge a_0$. The cutoff in (1) works for all these strides. In the notation of (2), reduce its exponents modulo $q$ to obtain a polynomial of degree below $q$ with $m\le5$ nonzero coefficients. It is nonzero since at least two classes occur and a class containing at most two terms cannot vanish separately. It vanishes at the $e$ conjugates of $\zeta$ over $F$. Prime-order Fourier minors give $e\le m-1$. If $e=4$, all five residue classes are singletons. The evaluation matrix then has a one-dimensional kernel defined over $\mathbb Q(\zeta_q)$, forcing the ratio of a nonconstant coefficient and the constant term, and thus a nonzero power of $\gamma$, into this cyclotomic field. For a unit of measure below $\sqrt2$ this is impossible by the norm argument in the four-term theorem. Hence $e\le3$. For $q\ge11$, $M(\alpha)<2^{3/q}<2^{1/3}$. [Prime-order Fourier minors and the cyclotomic-power obstruction](when-a-short-binary-collision-forces-coverage-at-a-power.md#full-coverage-for-four-unmatched-terms-at-every-odd-prime-stride)

At $q=7$ it remains to rule out $e=3$. All four of $\pm a,\pm b$ must be distinct and nonzero modulo seven, since otherwise the Fourier support has at most three classes. After interchanging or inverting $u,v$ and choosing the primitive root, take the two residues to be $1,2$. Indeed the possible ratios outside $`\{0,\pm1\}`$ are $\pm2,\pm3$, and $3^{-1}=-2\bmod7$. The three conjugates of $\zeta$ are $\zeta^t$ for $t=1,2,4$. Thus with $\lambda=\zeta+\zeta^2+\zeta^4$,

```math
 vZ^4+uZ^3+Z^2+u^{-1}Z+v^{-1}
       =(vZ-v^{-1})(Z^3-\lambda Z^2+\bar\lambda Z-1).
```

One has $\lambda+\bar\lambda=-1$ and $\lambda\bar\lambda=2$ by summing the seventh roots. Coefficients give $v\bar\lambda+v^{-1}\lambda=1$. Multiplying the formulas for $u$ and $u^{-1}$ gives $v^2\lambda+v^{-2}\bar\lambda=-2$. Squaring the preceding linear equation and using $\bar\lambda^2=\lambda-1$ and $\lambda^2=\bar\lambda-1$ now yields $v^2+v^{-2}=1$. This contradicts nontorsion. So $e\le2$ and $M(\alpha)<2^{2/7}<2^{1/3}$. Formula (1) and squarefreeness finish the proof.

## What Schinzel's specialization conjecture would give

For this curve Schinzel's number-field specialization conjecture predicts that $G_{\rm nc}$ is irreducible for all sufficiently large primitive directions. To see why no isogeny contributes extra factors, work over $\mathbb C$ with the signs removed by torus translation. The curve has smooth plane cubic model $X^2Y+XY^2+XYZ+XZ^2+YZ^2=0$. In the affine torus a singularity would require $`U,V\in\{1,-1\}`$, which cannot satisfy its equation. The four boundary points are smooth. In the coordinates $U=X/Z,V=Y/Z$, the orders at $[0:0:1],[1:0:0],[0:1:0],[1:-1:0]$ are respectively $(1,1),(-1,1),(1,-1),(-1,-1)$. These follow by expanding the cubic with each nonzero projective coordinate set to one.

Write $K$ for its function field. If $U^iV^j$ is an $`\ell`$th power in $K$ for an odd prime $\ell$, these valuations give $i=j=0\pmod\ell$. At $\ell=2$ the only other class is $UV$. Its divisor is $2P-2Q$ at two distinct boundary points. If it were a square then $P-Q$ would be principal, giving a degree-one function on a genus-one curve. Thus the classes of $U,V$ are independent modulo every prime power test in Kummer theory. More explicitly, if $U^iV^j$ is an $`N`$th power, every prime $\ell\mid N$ divides both exponents. Divide by $\ell$ and absorb the resulting constant root of unity, which is an $`(N/\ell)`$th power in $\mathbb C$. Induction gives $N\mid i,j$. Adjoining both $`N`$th roots therefore has degree $N^2$, so every diagonal power pullback of the curve is irreducible. Every torus isogeny is dominated by one of those power maps, hence also has irreducible pullback. The same holds after a sign translation since it lifts through an isogeny.

Schinzel's conjectural factorization after finitely many such pullbacks would now leave one noncyclotomic factor, apart from finitely many orthogonal directions. Each exceptional line contains at most two primitive integer vectors. The number-field conjecture remains open for general reciprocal curves. [Amoroso and Sombra, Conjecture 2.1 and Theorem 2.4](https://www.maia.ub.edu/~sombra/publications/Factorization/Factorization.pdf#page=4)
