# Pooling rotated gcds across characteristics and recording the signs at two

Let $F$ be a nonconstant polynomial with coefficients in $`\{-1,0,1\}`$, nonzero leading coefficient and $F(0)=1$. Fix an integer $k\ge0$ and a real $\delta>0$. For a test at a prime $\ell$ choose $v\ne0$ in the algebraic closure of the residue field, and write
```math
   m=\mathop{\mathrm{ord}}(v),\qquad
   k_v(P)=\deg P-\deg\gcd(P(T),P(vT)).
```
The loss counts multiplicities. Either of the following hypotheses gives a uniform positive lower bound on $\log M(\alpha)$ for every nontorsion root $\alpha$ of $F$.

1. Test $F$ at any finite list of **odd** primes and rotations. Every loss is at most $k$, and the least common multiple of the orders is at least $\delta\deg F$.
2. Form a single binary polynomial $H$ by placing every positive coefficient $f_i$ at exponent $2i$ and every negative coefficient at exponent $2i+1$. Test $H$ at **arbitrary** primes, including two. Every loss is at most $k$, and the least common multiple of the orders is at least $\delta\deg H$.

In each condition the orders can be pooled over arbitrarily many primes. The resulting constant depends only on $k,\delta$. In particular, when $F$ is a signed collision at a marked prime and the marked factor vanishes at the original multiplier, these hypotheses preserve a positive fraction of the original powers with all subset sums distinct. Eligibility, the definition of the original width and the quantitative transfer from the measure bound are given in the [selection theorem](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers).

## One correction at all the tested primes

Use $P=F$ and $b=3$ in the signed case, or take any binary input $P$ with $P(0)=1$ and $b=2$. Write $D=\deg P$. In either case use all tests at primes $\ell\ge b$. The bounded-loss rotation argument supplies integers $q,J$ depending only on $k$ such that for every tested order $m>J$
```math
     G=(1-T^q)P,\qquad \bar G=\bar E(T)W_m(T^m),\qquad W_m(0)=1,
     \qquad E=\sum_{i=0}^J [T^i]G\,T^i.
     \tag{1}
```
The argument up to this modular identity uses only the coefficient alphabet and the nonzero endpoints. One can take $q$ even. Indeed replace the original correction exponent $q_0$ by $2q_0$, multiply the prefix by $1+T^{q_0}$ and increase $J$ by $q_0$. The identity at orders exceeding the new $J$ gives exactly the displayed prefix. [Coefficient windows, orbit multiplicities and the recurrence for the prefix](when-rotating-the-residue-roots-recovers-an-exact-factor-of-the-power-word.md#recovering-the-same-integer-prefix-at-every-prime)

For a signed input the cited argument lifts (1) over the integers at all $\ell\ge5$. For a binary input it lifts at every odd prime. Indeed the coefficients $G_i=[T^i]G$ are in $`\{-1,0,1\}`$ and $E(0)=1$. Thus $G_{jm+i}\equiv G_{jm}G_i$ for $0\le i<m$. Both sides are in the same three-element integer alphabet, which injects into every odd prime field. In both cases we obtain $G/E\in\mathbb Z[T^m]$ at all primes $\ell>b$ and sufficiently large orders. The same integer prefix works at every test.

Put $J_1=k+q+J$. Suppose at least one test at $\ell>b$ has order exceeding $J_1$. Let $s$ be the least common multiple of all such orders. Intersecting the corresponding integer polynomial subrings gives
```math
    G=E(T)V(T^s),\qquad V(0)=1,\qquad |[T^j]V|=|G_{sj}|\lt b.
    \tag{2}
```
At any test in characteristic $b$ of order $m$, the loss satisfies
```math
   s k_{v^s}(\bar V)= k_v(\bar V(T^s))
        \le k_v(\bar G)+k_v(\bar E)\le k+q+J\lt s.
    \tag{3}
```
For the inequalities, the loss is half the sum over nonzero roots of the absolute differences between their original and rotated multiplicities. The triangle inequality applies in both directions under multiplication. The first equality also holds when $b\mid s$. Substitution $T\mapsto T^s$ preserves coprimality by substituting into a Bézout identity, so the gcd degree and the original degree are both multiplied by $s$.

Consequently $\bar V(v^sT)=\bar V(T)$, using the constant term one. All coefficients of $V$ outside multiples of $m/\gcd(m,s)$ vanish modulo $b$, and (2) makes them zero over the integers. For all such $m$ together, (2) therefore holds with $s$ replaced by the least common multiple $S$ of $s$ and the orders at $b$.

Let $`L=\mathop{\mathrm{lcm}}(1,\ldots,J_1)`$. The discarded orders divide $L$, so $S\ge\delta D/L$. In this case $G=E(T)V_1(T^S)$ with $E,V_1$ from finite lists, since $S>J_1$, $\deg V_1\le (D+q)/S$, and both coefficient alphabets are bounded. For $P$ itself, even the set of possible measures of nontorsion factors is finite. Indeed for a root $\alpha$ with $\alpha^S=\beta$ a root of $V_1$, put $t=[\mathbb Q(\alpha):\mathbb Q(\beta)]$ and $u=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}\alpha$. Then $u^S=\beta^t$ and $t\le S$. There are finitely many possibilities for $u$ by Northcott, since its degree is bounded and $h(u)\le h(\beta)$. The identity $\log M(\alpha)=[\mathbb Q(\beta):\mathbb Q]h(u)$ finishes the argument. Roots from $E$ already belong to a finite list.

## A finite family of curves at the remaining prime

Suppose every order at $\ell>b$ is at most $J_1$. The orders exceeding $J_1$ are then all at $b$. Let $S$ be their least common multiple, or one for the empty list. As before $S\ge\delta D/L$. An empty list makes $D\le L/\delta$, giving only finitely many $P$. Otherwise intersecting (1) at the single characteristic $b$ gives $\bar G/\bar E\in\mathbb F_b[T^S]$. Every row with index $J<i<S$ is zero modulo $b$. Its entries are integers of absolute value at most $b-1$, hence every such row vanishes exactly. Thus in this case, as also follows from (2) in the preceding case,
```math
    G=A(T,T^S),\qquad \deg_T A\le J,\qquad
       \deg_Y A\le (D+q)/S\le L/\delta+q,\qquad
       |[T^iY^j]A|\le b-1 .
    \tag{4}
```
Only finitely many curves occur. Every nonzero section of a fixed integer bivariate polynomial at $(T,T^S)$ has a uniform positive gap for its nontorsion root measures, by the [factorwise fixed-curve theorem](../../research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md). Taking the minimum over (4) proves the first assertion and its binary-polynomial counterpart.

## Recovering the original signed relation from its binary polynomial

For a polynomial $B$, put $\mathcal D(T^e)=(-1)^eT^{\lfloor e/2\rfloor}$ and extend by linearity. By construction $\mathcal D H=F$. Since $q$ is even,
```math
   \mathcal D((1-T^q)H)=(1-T^{q/2})F.
```
Apply (4) to $H$ and write $S=2n+\epsilon$ with $`\epsilon\in\{0,1\}`$. Each monomial $a_{ij}T^iY^j$ of its curve contributes to the decoded section the term
```math
        (-1)^{i+j\epsilon}a_{ij}T^{\lfloor(i+j\epsilon)/2\rfloor}(T^n)^j .
```
The decoded bivariate polynomials again form a finite list because the original list and the two parity choices are finite. Their sections equal $(1-T^{q/2})F$, which is nonzero. In the unbounded-degree case above $S>J_1\ge2$, so $n\ge1$. Applying the fixed-curve theorem to these sections proves the second assertion.

For example, take $M=2r+1\ge3$ and $F=1-T^r-T^{3r+1}$. At two its binary polynomial is $H=1+T^M+T^{3M}$. A rotation of order $M$ gives loss zero on $H$. On $\bar F=1+T^r(1+T^M)$ the same rotation gives **full** loss $3r+1$, since $v^r\ne1$ and a common zero would require both $T^r(1+T^M)=1$ and $v^rT^r(1+T^M)=1$. The real root of $F$ between zero and one is a nontorsion unit. Recording the signs therefore changes the actual outcome of the gcd test.

For fixed $k,\delta$, the number of normalized signed hosts **at any given degree** passing either test is bounded independently of that degree. For the raw test outside the bounded-degree case, (4) gives $D+q=i+jS$ at the leading coefficient, with $0\le i\le J$ and $1\le j\le L/\delta+q$ when $D+q>J$. Hence the finite list of pairs $(i,j)$ bounds the possible strides once $D$ is specified. Each template and stride fixes $P$. For the encoded test, the same proof applies at the two possible degrees $2D,2D+1$ of $H$, which determines $F$ uniquely. This counts the signed hosts themselves. A single multiplier can admit many different hosts.

## Changing a whole interval before testing

Fix also $r\ge1$. Suppose a nonzero signed collision is $F_0=P+T^u Q$, where $P(0)=1$ is a signed host passing either test above, $u\ge0$, and $Q$ has degree below $r$ and coefficients of absolute value at most two. The uniform positive fraction for $F_0$ still follows. The tested $P$ and the correction block can both take nonzero values at the input multiplier.

For a root $\alpha$ of a reciprocal irreducible factor of $F_0$, the inverse $\alpha^{-1}$ is also a root. Multiplying the two equations cancels the arbitrary location $u$:
```math
      P(\alpha)P(\alpha^{-1})=Q(\alpha)Q(\alpha^{-1}).
```
Outside the bounded-degree cases we proved $(1-T^e)P=A(T,T^n)$ for a bounded correction exponent $e$ and a fixed finite list of curves $A$. Write $`A^*(X,Y)=A(X^{-1},Y^{-1})`$. The following Laurent polynomial then vanishes at $(\alpha,\alpha^n)$:
```math
 A(X,Y)A^*(X,Y)-(1-X^e)(1-X^{-e})Q(X)Q(X^{-1}).
```
The section is nonzero as a Laurent polynomial when $\deg P\ge r$. Indeed after removing the two correction factors, its highest exponent is $\deg P$, with coefficient $P(0)[T^{\deg P}]P\ne0$. The highest exponent contributed by $Q(T)Q(T^{-1})$ is below $r$. Finitely many choices of $A,e,Q$ now give a gap by the same fixed-curve theorem. Whenever the possible degrees of $P$ are bounded, $P(T)+YQ(T)$ itself is from a finite family, and the theorem applies directly with the variable stride $u$. For $u=0$ these bounded inputs are finite. Nonreciprocal irreducible factors satisfy Smyth's positive bound at all degrees. [Selection for nonreciprocal factors](selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md)

A bounded list of templates follows once one of the two order conditions holds with fixed $k,\delta$. Whether every slow input admits a collision meeting one of them with uniform parameters remains open.
