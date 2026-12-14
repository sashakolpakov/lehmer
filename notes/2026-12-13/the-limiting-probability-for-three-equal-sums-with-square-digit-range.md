# The limiting probability for three equal sums with digits from zero to a square

Let $m=\lceil2\log_2p\rceil$ at a prime $p$, and let $D=m^2$. Choose $m$ independent uniform residues $v_i$ modulo $p$. Group the words $`a\in\{0,\ldots,D-1\}^m`$ by their sum $\sum_i a_iv_i\bmod p$. Call $x$ eligible if its first $m$ powers are distinct and nonzero. A triple of distinct words passes if their values $W_a(x)=\sum_{i=0}^{m-1}a_i x^i$ do not all agree at any eligible $x$. Let $P_D(p)$ be the probability that some largest group contains no passing triple.

Write $`H_*`$ for the infimum of $\ln M(\alpha)$ over nontorsion algebraic units. For $X>2$ put $m_X=2\log_2 X$ and average $P_D(p)$ over the primes in $(X,2X]$, using each prime's own digit range. Then

```math
 \lim_{X\to\infty}\frac{-\ln\overline P_D(X)}{m_X^2}
   =\liminf_{p\to\infty}\frac{-\ln P_D(p)}{m^2}=H_* .                 \tag{1}
```

At every sufficiently large prime, with $F_m=(\ln\ln m/\ln m)^3$, we also have

```math
                  -\ln P_D(p)\ \ge\ (9/4-o(1))m^2F_m .                 \tag{2}
```

Thus the finite counting question is whether some fixed $\delta>0$ gives $P_D(p)\le e^{-\delta m^2}$ eventually. The existence and identification of the limit in (1) allow the value zero. The earlier binary experiment has a direct bound for ordinary subset sums at the very same prime. Its unconditional coefficient is $9/8$. Equation (2) concerns the enlarged set of words. [The experiment with ordinary subsets](the-frequency-of-exceptional-lists-of-increasing-integers.md#an-experiment-using-only-one-prime-cyclic-group)

## Counting independent equations

Let $\rho$ be the maximum over eligible $x$ and residues $y$ of $\Pr(W_a(x)=y)$ for a uniform word. Write $U=-\ln\rho$. Assume $p$ is sufficiently large that $D<p$. Every largest group has size at least $S=D^m/p$. An affine subspace of dimension $r$ over the prime field contains at most $D^r$ words, by injective projection onto $r$ coordinates. Put $k=\lfloor\log_D(S/2)\rfloor=m-O(m/\ln m)$.

In a failing largest group fix distinct words $a,b$. The polynomial $W_a-W_b$ has degree below $m$ and is nonzero modulo $p$, since the digit differences have modulus below $p$. At most $m$ eligible marks can therefore cause a third word to fail. Including repetitions, at most $mD^m\rho+2$ words can fail for this pair. Select $k$ third words successively from the group so their differences from $a$, together with $b-a$, are independent over the prime field. Before each choice the affine span has dimension at most $k$ and excludes at most $D^k\le S/2$ words. There are at least $(S/2)^k$ ordered choices. Each fixed tuple of this rank satisfies the equalities of the random labels with probability $p^{-(k+1)}$. Counting all pairs and dividing gives

```math
 P_D(p)\le D^{2m}(m D^m\rho+2)^k p^{-k-1}(2/S)^k,\qquad
             -\ln P_D(p)\ge kU-O(m\ln m).                              \tag{3}
```

Here $\rho\ge1/p$ and $D^m\ge p$. Only three distinct words are required in the definition, even though many independent equalities can be counted when a triple does not exist.

## A lower bound for the largest-atom exponent

Fix an eligible $x$. Let $L_t$ be the sublattice of $\mathbb Z^t$ consisting of the polynomials of degree below $t$ vanishing at $x$ modulo $p$. Use its Euclidean stable filtration with slope cutoff $w=\ln m$. The following facts about this filtration are proved in the linked finite inverse. Let $V_t$ be the span of the pieces of slope at most $w$. Its codimension $k_t$ is at most $b=\lfloor\ln p/w\rfloor$, since the slopes are nonnegative and sum to $\ln p$. If $V_t$ is full, every nonzero vector of $`L_t^*`$ has length at least $e^{-w}$. Otherwise every nonzero projected vector of $L_t$ in $V_t^\perp$ has length greater than $e^w$. If no $V_t$ is full through $m$, there are $t\ge m-b$ and a primitive integral polynomial $P$ of degree at most $b$ such that $P(x)=0\bmod p$ and every element of $V_t$ is a multiple of $P$ over $\mathbb Q$. Indeed inclusion and multiplication by $T$ preserve the low spaces. The last pair with $k_t=k_{t+1}>0$ has $m-t\le k_t$, and equality of successive codimensions gives the stated principal polynomial space. The low lattice is saturated in its span because its orthogonal quotient has determinant greater than one and the whole lattice has prime determinant $p$. [Stable filtration, plateau and marking](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

We use the following elementary comparison of digit laws. If $\nu$ is supported in an integer interval of length $s+1$, convolving $\nu$ with the uniform law on a suitable translated interval of length $D+s$ gives mass $1/(D+s)$ at each digit from $0$ through $D-1$. Thus at $t$ sites the largest atom for uniform $D$-digits is at most $(1+s/D)^t$ times the largest atom from $\nu$. If $\nu$ is obtained by conditioning a law on an interval of mass $q$, that conditioning costs at most another factor $q^{-t}$ relative to the original law. Adding the remaining $m-t$ independent sites can only decrease the largest atom.

**A full prefix.** Take independent $\mathrm{Bin}(m^3,1/2)$ coefficients on this prefix. For a nontrivial character the centered vector of its phases is a nonzero member of $`L_t^*`$, so its length is at least $1/m$. The modulus of its transform is therefore at most $e^{-2m}$, by $`|\cos(\pi u)|\le\exp(-2\|u\|_{\mathbb R/\mathbb Z}^2)`$. Fourier inversion bounds the largest atom by $p^{-1}+e^{-2m}$. Condition each digit to be within $\lceil m^{5/3}\rceil$ of its mean. Chebyshev's inequality with variance $m^3/4$ gives $q=1-O(m^{-1/3})$. The interval comparison costs $\exp(O(tm^{-1/3}))$ in total, including conditioning. The resulting negative log peak for uniform digits is at least $\ln p-O(m^{2/3})$.

**A proper low space.** Use the prefix and polynomial $P$ above. Some primitive irreducible factor $f$ vanishes at $x$. If $f$ were cyclotomic of index $j$, the order of $x$ would divide $j$ and hence $`\varphi(\mathop{\mathrm{ord}}_p x)\le\varphi(j)=\deg f\le b`$. For every order $q\ge m$ we have $\varphi(q)\gg m/\ln\ln m>b$ for large $m$, by the classical totient estimate and eventual monotonicity of $u/\ln\ln u$. Also $f\ne T$. Write $h=\ln M(f)$. Its two extreme coefficients have modulus at most $M(f)$, so either $f$ defines a unit or $h\ge\ln2$. In particular $`h\ge H_*`$. The degree-ten example gives $`H_*<(\ln2)/2`$. [Rosser and Schoenfeld, Theorem 15](https://doi.org/10.1215/ijm/1255631807) · [The degree-ten measure in Smyth's survey](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf)

Use integer Gaussian digits of mass $e^{-a j^2}/\vartheta(a)$ at $j$, where $a=m^{-1/4}$ and $\vartheta(a)=\sum_{j\in\mathbb Z}e^{-a j^2}$. Condition on $|j|\le R=\lfloor m^{1/4}\rfloor$. The lost mass per digit is $O(e^{-c m^{1/4}})$ by the Gaussian tail. In this box the difference of any two prefix words has Euclidean norm at most $2R\sqrt t<m$. If it vanishes at $x$ it belongs to $L_t$, so the projected-vector bound puts it in $V_t$. Thus each modular fiber on the box is contained in a translate of the integral lattice $\Lambda$ of multiples of $f$ of degree below $t$.

The Gaussian mass of a translate is bounded by its centered mass, by orthogonal projection and Poisson summation on the span. With $d=\deg f$, the unnormalized centered mass is at most $\vartheta(a e^{2h})^{t-d}$. To see this, write every element as $fQ$ with $Q$ integral by primitivity. Reflect factors $T-\alpha$ with $|\alpha|<1$ to $1-\bar\alpha T$, retaining the leading scalar of the factorization. The new polynomial $B$ has the same absolute value as $f$ on the circle and $|B(0)|=e^h$. Parseval gives $`\|fQ\|_2=\|BQ\|_2`$. Keep the first $t-d$ coefficients of $BQ$, which have triangular dependence on the integer coefficients of $Q$. Sum those integers from last to first. Each shifted one-dimensional Gaussian sum is at most $\vartheta(a e^{2h})$, since its spacing is $|B(0)|$. [Outer-factor estimate for relation lattices](../../research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md#transferring-digit-tests-at-every-prime)

For any $0\le h_0\le\min(h,(\ln2)/2)$ the ratio of the resulting mass bound to $\vartheta(a)^t$ is at most $(\vartheta(a e^{2h_0})/\vartheta(a))^t$. The identity $`\vartheta(z)=\sqrt{\pi/z}\,\vartheta(\pi^2/z)`$ bounds this ratio by $\exp[-t(h_0-O(e^{-c/a}))]$, uniformly in $h_0$. The interval comparison for the conditioned digits has $s=2R$. The truncation and interval enlargement together cost $\exp(o(t m^{-1}))$. In particular the negative log peak for uniform digits on the full word is at least $(m-b)h_0-o(1)$.

Take $`h_0=H_*`$. The full prefix bound also exceeds $`mH_*`$ eventually. This gives $`U\ge (m-b)H_*-o(1)`$ uniformly in the eligible mark, and (3) gives the lower side of (1). For (2), Louboutin's bound gives $h\ge(9/4-o(1))F_m$ uniformly for all possible marked factors of degree at most $m$. For degrees tending to infinity use eventual decrease of $\ln\ln d/\ln d$. At bounded degrees the unit polynomials of bounded measure form a finite set by the coefficient bounds, and nonunits have $h\ge\ln2$. Use this lower bound as $h_0$ in the very same estimates. Since $k/m,t/m\to1$ and $\ln m/m=o(F_m)$, equation (3) gives (2). [Louboutin's asymptotic constant in Smyth's survey](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## A lower bound on failure probability at the same prime

For a fixed eligible $x$, let $A$ be the cardinality of the set of all $\sum_i e_i x^i$ with $|e_i|<D$. There is a nonzero scalar $u$ carrying every nonzero such sum to circle distance greater than $1/(8A)$ from zero, after division by $p$. Indeed for uniform $u\ne0$ a fixed nonzero sum has a uniform nonzero image, and the union bound excludes less than all possible scalars. Put $Q=8mDA$, and round $Q[ux^i]_p/p$ to the nearest integer $b_i$. If $\sum_i e_i b_i=0\bmod Q$, the scaled true sum is within $mD/(2Q)$ of an integer and must vanish. Here brackets use representatives from zero through $p-1$.

When $p\ge4mDQ$, require each public label representative to lie in $[0,p/(mD))$ and to be $b_i\bmod Q$. The event has probability at least $(2mDQ)^{-m}$. All digit sums of those labels lie in $[0,p)$, so an equal pair has ordinary integer difference zero. Reducing modulo $Q$ gives equality of its readings at $x$. Every triple in every group therefore fails. For all $p$, the single list $v_i=x^i$ also forces failure. Combining the two bounds gives

```math
 -m^{-2}\ln P_D(p)\le
 \min\left(\frac{\ln p}{m},\ \frac{\ln A+\ln(32m^2D^2)}m\right).       \tag{4}
```

Fix a nontorsion unit $\alpha$ with $H=\ln M(\alpha)<(\ln2)/2$ and degree $d$. At each eligible reduction $x$ of its minimal polynomial the signed sums giving $A$ are images of algebraic integers of coefficient cost at most $mD$. In the conjugate coordinates divide coordinate $\sigma$ by $\max(1,|\sigma\alpha|^{m-1})$. Their scaled maximum norm is at most $mD$, and distinct algebraic integers in this set have scaled distance at least $e^{-(m-1)H/d}$ by their nonzero integral norm. Disjoint balls of half that radius in real dimension $d$ give

```math
 A\le (1+2mD e^{(m-1)H/d})^d,\qquad
 -m^{-2}\ln P_D(p)\le (1-1/m)H+O((d+1)\ln m/m).                       \tag{5}
```

Inequality (5) holds at each such prime, also for a moving unit with its indicated degree cost. For the limit keep $\alpha$ fixed. Completely split primes have positive asymptotic proportion in every sufficiently large dyadic interval by Chebotarev. Remove the primes dividing the product of the norms of $\alpha^j-1$ for $1\le j\le\lceil 2\log_2(2X)\rceil$. The logarithm of this nonzero product in absolute value is $O_\alpha((\ln X)^2)$, so the deletion has negligible relative size. At every remaining prime the reductions are eligible. Since $m=m_X+O(1)$, (5) implies that the limsup of the normalized negative log mean is at most $H$. It also bounds the liminf over individual primes by $H$. Taking the infimum over fixed $\alpha$ proves (1). No uniform estimate for the density as the unit varies is needed. [Conjugate-coordinate packing and reduction at split primes](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

## Counting hyperplanes for one prescribed multiplier

There is a version with just one inclusion of finite sets. Put $`\mathcal B=\{-(D-1),\ldots,D-1\}^m`$, and write $g_x=(1,x,\ldots,x^{m-1})$. For every nonzero $x$, let $R_x(p)$ be the fraction of rows $v$ with

```math
       \mathcal B\cap v^\perp\ \subseteq\ \mathcal B\cap g_x^\perp
                 \quad\text{over }\mathbb F_p.                         \tag{6}
```

Every row in (6) preserves at $x$ every equality of its digit sums. Put $R(p)=\max_x R_x(p)$ over the eligible $x$. Both (1) and (2) hold with $P_D$ replaced by $R$. Indeed $R\le P_D$ and the whole lower-probability construction (4) already satisfies (6) at the chosen mark. One can equivalently count projective hyperplanes: the zero row fails (6), and each hyperplane has $p-1$ scalar representatives. For the fraction of rows satisfying (6) for *at least one* eligible $x$, the same two conclusions follow by the same sandwich.

There is a pointwise evaluation that needs no average over primes. Fix a nontorsion unit $\alpha$ of log measure $H$ and minimal polynomial $f$. Along all primes where $f$ has a reduction $x$ in the prime field, uniformly over the choice of that root,

```math
              \lim_{p\to\infty}-m^{-2}\ln R_x(p)
                          =\min\big(H,(\ln2)/2\big).                    \tag{7}
```

For $H<(\ln2)/2$ every reduction is eventually eligible: $x^j=1$ would imply $p\le |N(\alpha^j-1)|\le2^d e^{jH}$, which is impossible for $j<m$ and large $p$.

Here is a direct proof of (7). Let $\rho_x$ be the largest uniform $D$-digit atom at this one mark. If (6) holds, some fiber of at least $S=D^m/p$ words has a single geometric value $y$. Choose $k+1$ affinely independent words in the fiber, with $k=\lfloor\log_D(S/2)\rfloor$. The same pivot bound as in (3) gives at least $(S/2)^{k+1}$ ordered choices. At each $y$ there are at most $(D^m\rho_x)^{k+1}$ candidate tuples, and a fixed independent tuple lies in one public fiber with probability $p^{-k}$. Summing over $y$ gives $R_x(p)\le p^2(2\rho_x)^{k+1}$.

Take the prefix length
```math
 t=\min\left(m,\left\lfloor
        \frac{\ln p-(d+2)\ln(3mD)}{H}\right\rfloor\right).
```
It is positive eventually for this fixed unit. On this prefix any integer polynomial difference $G$ with coefficients of modulus below $D$ that vanishes at $x$ also vanishes at $\alpha$. Otherwise the nonzero norm of $G(\alpha)$ would be divisible by $p$ and bounded by $(mD)^d e^{(t-1)H}<p$. Thus the truncated-Gaussian proof applies directly with $f$ on this prefix. For fixed $H$ the theta ratio is $\exp(-H+o_\alpha(1))$ per site even when $H>(\ln2)/2$, by the same Poisson identity. It follows that $-\ln\rho_x\ge t(H-o_\alpha(1))$. Since $tH/m\to\min(H,(\ln2)/2)$ and $k/m\to1$, the tuple bound gives the lower limit in (7). For the upper limit the single row $v=g_x$ and the construction (4)–(5) both satisfy (6). The one-mark count and both constructions apply at every nonzero root, regardless of its order. This proves (7).

For a fixed source of small positive log measure, (7) gives a strictly positive rate at every one of its large prime reductions. A uniform positive rate would have to hold as the source and its degree vary.
