# Full binary partition lifting at twice the elementary degree threshold

Let $\alpha$ be an algebraic unit of degree $2\le d\le n$ with logarithmic Mahler measure $H\le H_0$. Write $N$ for the norm from $\mathbf Q(\alpha)$. For every nonzero signed word $F(T)=\sum_{j<n}a_jT^j$ with $k$ nonzero coefficients and $F(\alpha)\ne0$,

```math
 \ln|N(F(\alpha))|\le(n-1)H+
       \frac d2\ln(nk/d)+O_{H_0}\big(d\ln\ln(3n)\big).                 \tag{1}
```

In particular take $n=\lceil C\ln p\rceil$, fix $H_0,C,\kappa>0$, and suppose $CH_0+\kappa/2<1$. For all sufficiently large $p$, if $H\le H_0$ and $d\le\kappa\ln p/\ln\ln p$, **every** residue root of the minimal polynomial gives the entire characteristic-zero binary partition through width $n$. This includes signed returns of every shorter width. The elementary coefficientwise norm bound gives the condition $CH_0+\kappa<1$. The new estimate allows degrees on the order of $n/\ln n$. The earlier weighted evaluation estimate has a sharper error for $d\le\ln n$. [Earlier low-degree norm estimate](../2026-12-12/the-largest-norm-of-a-signed-witness-between-two-prime-cycles.md)

## Angular occupancies for all signatures

List the distinct conjugates $z_i$, and put $w_i=z_i/\max(1,|z_i|^2)$ in the closed disk. For every pair,

```math
 \frac{|z_i-z_j|}{\max(1,|z_i|)\max(1,|z_j|)}\le |1-w_i\overline w_j|.
```

For two interior points this follows by squaring, with difference $(1-|w_i|^2)(1-|w_j|^2)\ge0$. Inversion in the circle gives the same inequality for two exterior points. For an interior and exterior point there is equality. The nonzero integral discriminant therefore gives

```math
 \sum_{i\ne j}\ln|1-w_i\overline w_j|\ge -2(d-1)H.                     \tag{2}
```

Set $B=\ln(2d)$, $s=B/d$, and $t=e^{-s}$. Expanding the logarithm and summing squares gives $\sum_{i,j}-\ln|1-tw_i\overline w_j|=\sum_{m\ge1}t^m|\sum_i w_i^m|^2/m\ge0$. Removing the diagonal bounds the off-diagonal sum of $\ln|1-tw_i\overline w_j|$ above by $d\ln(1/(1-t))$. For $|v|\le1$ use

```math
 |1-tv|^2=t|1-v|^2+(1-t)(1-t|v|^2)\ge t|1-v|^2+(1-t)^2.
```

Together with (2), this bounds

```math
 \sum_{i\ne j}\frac12\ln\!\left(1+
       \frac{(1-t)^2}{t|1-w_i\overline w_j|^2}\right)
 \le d\ln(1/(1-t))+2(d-1)H+\tfrac12d(d-1)s
 \ll_{H_0}d\ln(2d).                                                      \tag{3}
```

Call a root near when $-\ln|w_i|\le s$. There are at most $f\le 2H d/B$ other roots because $\sum_i-\ln|w_i|=2H$ for a unit. Partition the unit circle into $n$ equal half-open arcs. For two near roots in the same arc, $|1-w_i\overline w_j|\le2s+2\pi/n\ll s$, since $n\ge d$. Each such ordered pair contributes at least an absolute positive constant in (3). If $h_I$ counts the near roots of arc $I$, then

```math
             \sum_I h_I^2\ll_{H_0}d\ln(2d).                              \tag{4}
```

This controls the number of crowded arcs even for conjugates off the unit circle. [Related neutral-root spacing estimate](neutral-conjugate-spacing-controls-the-length-of-a-salem-boundary-path.md)

## Evaluation on the occupied arcs

At a conjugate $z_i$ write $E_i=|F(z_i)|/\max(1,|z_i|)^{n-1}$. From each occupied arc choose one near root maximizing $E_i$ and denote its value by $E_I$. Form the matrix on these representatives with row $(z_i^j/\max(1,|z_i|)^{n-1})_{j<n}$. Every scalar product of two rows is a Fourier sum of a real monotone geometric sequence taking values in $[0,1]$. Partial summation bounds its absolute value by $\min(n,4/|1-e^{i(\arg z_i-\arg z_j)}|)$, with the value $n$ allowed at equal angles. There is at most one selected point per arc. At cyclic arc-index distance $r\ge2$, the bound is $O(n/(r-1))$ and there are at most two arcs per distance. The absolute row sums of the Gram matrix are consequently $O(n\ln(2n))$. The spectral norm bound gives

```math
                \sum_I E_I^2\ll n\ln(2n)\sum_{j\lt n}|a_j|^2.               \tag{5}
```

Write $g=d-f$ and $A=\sum_j|a_j|^2$. AM–GM on the $g$ near values $E_i^2/h_{I(i)}$, using (5), gives

```math
 \sum_{i\ {\rm near}}\ln E_i
 \le \tfrac g2\ln(CnA\ln(2n)/g)+\tfrac12\sum_I h_I\ln h_I.
```

For $g>0$, concavity and (4) bound the final sum before its factor $1/2$ by $g\ln(C_{H_0}d\ln(2d)/g)=O_{H_0}(d\ln\ln(3d))$. Empty sums contribute zero. The other roots have $E_i\le\sqrt{nA}$ by Cauchy–Schwarz. Combining the bounds costs at most $\tfrac12(g\ln(d/g)+f\ln d)=O_{H_0}(d)$ beyond $\tfrac d2\ln(nA/d)$ and the displayed logarithmic errors. Restoring the radial factors multiplies the product by $e^{(n-1)H}$, proving (1) with $A=k$.

## Consequence for reductions

At a residue root $x$ modulo $p$, any new signed return $F(x)=0$ forces $p\mid N(F(\alpha))$ by the resultant identity. Put $k\le n$ in (1). At the indicated degree ceiling the bound is at most $(CH_0+\kappa/2+o(1))\ln p$, since $d\ln(n/\sqrt d)$ increases up to that ceiling. The error is $o(\ln p)$ uniformly. Thus every modular equality lifts, and reduction gives the converse. The bound on $d$ covers only part of the moving-degree range allowed by small ordinary supports. It leaves open the uniform exponential lower bound for high-order multipliers.

There is also a simultaneous sieve for one word. With $P$ the minimal polynomial, multiplication by $F$ on $\mathbf Z[T]/(P)$ has nonzero determinant of absolute value $|N(F(\alpha))|$. Its cokernel modulo $p$ has dimension $\deg\gcd(P\bmod p,F\bmod p)$, by the Euclidean algorithm in $\mathbf F_p[T]$. Smith normal form therefore gives

```math
 \sum_p\deg\gcd(P\bmod p,F\bmod p)\,\ln p\le\ln|N(F(\alpha))|.         \tag{5a}
```

For $n=\lceil C\ln X\rceil$, $d\le\kappa\ln X/\ln\ln X$ and any fixed positive integer $h$ with $CH_0+\kappa/2<h$, a single foreign signed return can occur at at most $h-1$ distinct marks $(p,x)$ in the entire dyad $X<p\le2X$ for all sufficiently large $X$. The same budget counts common factors of higher residue degree with their degrees and common multiplicities.

### Two readings at a reciprocal source

Suppose $P$ is reciprocal and $x\ne x^{-1}$ is a nonzero residue root of $P$ in $\mathbf F_p$. Then $x^{-1}$ is another root of $P$. Write $S_n(z)$ for the endpoints of width-$`n`$ ordinary binary words evaluated at $z$. The map $A(\alpha)\mapsto(A(x),A(x^{-1}))$ from $S_n(\alpha)$ is well-defined since equality at $\alpha$ makes the word difference a multiple of $P$. It is injective whenever every nonzero signed resultant at this width is smaller than $p^2$. Indeed, a word difference vanishing at the two distinct roots would have $\deg\gcd(P,F)\ge2$ modulo $p$, forcing divisibility by $p^2$ in (5a). At $n=\lceil C\ln p\rceil$ and $d\le\kappa\ln p/\ln\ln p$ the injection holds for every such pair once $p$ is sufficiently large if $CH_0+\kappa/2<2$.

Thus two words agree at $\alpha$ exactly when they agree at both marks. Their native and joint collision probabilities are equal under any word-pair law. Reversal of digits gives $S_n(x^{-1})=x^{1-n}S_n(x)$, and reduction is onto the first coordinate. Consequently

```math
          \sqrt{|S_n(\alpha)|}\le |S_n(x)|\le |S_n(\alpha)|.
```

For example take $P=T^2-3T+1$, $p=11$, $x=5$, $x^{-1}=9$ and $n=4$. Its positive real roots $\alpha>2$ and $\alpha^{-1}$ give $|S_4(\alpha)|=16$ by dominance of the last differing digit. Each signed norm is at most $(\sum_{j<4}\alpha^j)(\sum_{j<4}\alpha^{-j})=45<121$. The map into both coordinates therefore has 16 distinct values. Reading at 5 alone gives all 11 residues with six singleton fibers and five doubletons, by enumerating the four-bit sums. For instance $T+T^2+T^3$ and $1$ both read as 1 at 5 but read as 5 and 1 at 9. For independent fair four-bit words the single-reading collision probability is $26/256$ and the joint and native probabilities are both $16/256$.

## Sharpness for nontorsion sources in the critical degree range

Fix any nontorsion algebraic unit $\beta$ of degree $e$. For primes $q\to\infty$ take $\alpha_q^q=\beta$. There are widths $n\asymp_\beta q\ln q$ and signed words $F$ with

```math
 \ln|N(F(\alpha_q))|\ge(n-1)H(\beta)+
          \tfrac d2\ln q-O_\beta(d\ln\ln q),\qquad d=eq.                 \tag{6}
```

Here $H(\alpha_q)=H(\beta)$, so (6) attains the leading terms of (1) for full-width words. In particular one can take $\beta$ to be Lehmer's degree-ten number, in which case the minimal polynomials in this construction are reciprocal. The example concerns the size of a single norm. Proving it has a prime divisor of a prescribed size and residue degree would require a further argument.

First, $\beta$ can be a $`q`$th power in $K=\mathbf Q(\beta)$ for only finitely many primes $q$. A candidate $`q`$th root in $K$ is integral, has degree at most $e$, and has every conjugate bounded by $\max_\sigma\max(1,|\sigma\beta|)$. Its integral minimal polynomial therefore belongs to a finite list. One such root could occur at two different powers only if it were torsion. For every remaining $q$, the binomial $T^q-\beta$ is irreducible over $K$. Indeed, the product $u$ of the roots of any proper monic factor of degree $s$ belongs to $K$, satisfies $u^q=\beta^s$, and $\gcd(s,q)=1$ would make $\beta$ a $`q`$th power in $K$. Thus $d=eq$, each conjugate of $\beta$ contributes all its $`q`$th roots, and multiplication of the exterior moduli gives the stated equality of Mahler measures.

Choose a conjugate of $\beta$ of modulus $b>1$. Such a conjugate exists because a unit with every conjugate on the unit circle has only finitely many distinct powers of degree at most $e$ and bounded coefficients. Fix $r$ with $b^r\ge3$. Put $m=\lceil3\log_2(d+1)\rceil$, $L=rm$ and $n=(L+2)q$. Use independent fair signs for two width-$`q`$ polynomials $G_0,G_1$, and put

```math
      V(T)=G_0(T)+T^{(L+1)q}G_1(T).
```

At a conjugate $z$ of $\alpha_q$, normalize evaluations by $D_z=\max(1,|z|)^{n-1}$. When $|z|\le1$ each coefficient multiplier in the low random block after normalization has modulus between $c_\beta>0$ and one. For $|z|\ge1$ the high block has this property, since its smallest normalized modulus is $|z|^{-(q-1)}$. In the chosen block a real or imaginary projection has at least $c'_\beta q$ coefficient multipliers of absolute projected value at least $c'_\beta$. This follows by summing their squares in both projections. Condition on all other bits, and absorb the signs of these real multipliers into the fair signs. Inside an interval of length less than $2c'_\beta$, the contributing sign patterns give an antichain of subsets since changing from a subset to a strict superset raises the projected sum by at least $2c'_\beta$. The antichain bound follows by averaging its intersection with a uniformly random maximal chain and gives probability $O_\beta(q^{-1/2})$ in each such interval. Covering the projection of a disk of radius $\sqrt q/\ln q$ by these intervals gives

```math
          \Pr\{|V(z)|/D_z\le\sqrt q/\ln q\}\ll_\beta 1/\ln q.
```

By expectation there is one choice of the two blocks for which at most $O_\beta(d/\ln q)$ conjugates violate this threshold.

Keep those blocks fixed and vary the middle word $U(T)=\sum_{j=1}^m\epsilon_jT^{rjq}$, with bits $`\epsilon_j\in\{0,1\}`$. It occupies positions disjoint from both outer blocks. Its $2^m$ values $u=\sum_j\epsilon_j\beta^{rj}$ in $K$ are distinct by dominance of the final differing digit at the conjugate with modulus $b$. The differences $u-u'$ are algebraic integers whose conjugates all have modulus at most $m\max_\sigma\max(1,|\sigma\beta|)^L=q^{O_\beta(1)}$. Their nonzero integral norms show $|\sigma(u-u')|\ge q^{-O_\beta(1)}$ for every embedding. Also $D_z\le\max_\sigma\max(1,|\sigma\beta|)^{L+2}=q^{O_\beta(1)}$. Hence the normalized translates $U(z)/D_z$ are separated by at least $q^{-A}$ at every conjugate, for a fixed $A=A(\beta)$. Each conjugate rules out at most one middle word when we require $|V(z)+U(z)|/D_z\ge q^{-A}/3$. Since $2^m>d$, one choice works at every conjugate. Moreover $|U(z)|/D_z\le m$ as each normalized monomial has modulus at most one. All the originally good rows therefore retain normalized size at least $\sqrt q/(2\ln q)$ for large $q$. Multiplying over these rows and the $O_\beta(d/\ln q)$ others yields (6).
