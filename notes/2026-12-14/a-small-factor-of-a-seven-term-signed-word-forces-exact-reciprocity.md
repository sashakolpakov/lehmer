# A small factor of a seven-term signed word forces exact reciprocity

There is an absolute $\delta>0$ such that every nontorsion irreducible factor of a **nonreciprocal seven-term signed polynomial** has logarithmic Mahler measure at least $\delta$. A signed polynomial has all nonzero coefficients equal to $1$ or $-1$. Remove its initial monomial before testing reciprocity.

More precisely, split its seven sites into the lowest three, the middle site and the highest three. Write the resulting polynomial as

```math
 W(T)=A(T)+\sigma T^s+T^m B(T),
 \qquad D_1=\deg A\lt s\lt m,\qquad D_2=\deg B,                         \tag{1}
```

where $A,B$ are signed trinomials with nonzero constants and $\sigma=\pm1$. A nontorsion factor below the threshold forces

```math
                D_1=D_2,qquad B(T)=T^{D_1}A(T^{-1}),
                    \qquad 2s=m+D_1.                                 \tag{2}
```

Thus every coefficient must match its reflected coefficient, including the exact position of the middle site. The theorem gives a uniform binary growth bound at a multiplier admitting any seven-term word which fails this test. The constant is qualitative. A single reciprocal word satisfying (2) remains an open case.

## Two equations for the long powers

Suppose, towards a contradiction, that (2) fails along a sequence with nontorsion factors $f$ of degree $d$ and $H=\ln M(f)\to0$. Their roots $x$ are algebraic units. By Smyth's nonreciprocal bound, $x^{-1}$ is a conjugate of $x$ eventually. The end-triple theorem gives $D_1+D_2=o(d)$. Dobrowolski's bounded-term inequality gives $M(f)-1\ge0.31d/(7!(m+D_2))$, so $m/d\to\infty$. None of $A(x),A(x^{-1}),B(x),B(x^{-1})$ vanishes once $D_i<d$. [End-triple theorem](../../research/lehmer-mahler-measure/short-end-triples-and-exact-resultants-in-the-six-term-residual.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

Put $U=x^s$, $V=x^m$ and use $A^-(T)=A(T^{-1})$, $B^-(T)=B(T^{-1})$. At $T=x$, the equations from $W(x)$ and $W(x^{-1})$ give

```math
   A+\sigma U+B V=0,qquad A^-+\sigma U^{-1}+B^- V^{-1}=0.
```

Eliminating $U$ gives a quadratic with nonzero leading and constant coefficients at the marked point:

```math
 G(V)=A^- B V^2+(AA^-+BB^--1)V+A B^-=0.                            \tag{3}
```

We first show that there are bounded relatively prime integers $P,Q$, with $Q>0$, such that

```math
                        r=Qs-Pm=O(D_1+D_2).                           \tag{4}
```

For the two nonconstant terms in each of $A,B$ use a separate low torus coordinate in place of its power of $x$. The functions $A^-,B^-$ then use the inverse coordinates. Adjoin two high coordinates for $U,V$. On the open set where $A,A^-,B,B^-$ are nonzero, the two equations have finite fibers over the low torus by (3) and $U=-\sigma(A+BV)$. Each irreducible component of the closure therefore has codimension at least two, including after the low torus is restricted to a subtorus on which this open set remains nonempty.

The rank-one intersection theorem of Bombieri, Masser and Zannier supplies a nonzero integral relation of bounded coefficients on the exponent vector of a nontorsion power point on any one such component. The bound depends only on the component. If this relation uses only low exponents, divide its coefficients by their gcd. Restrict the low coordinates to the connected kernel of the resulting primitive character, since the marked coordinates are pure powers of the same $x$ and the dot product of the primitive vector with their exponents is zero. In monomial coordinates for that kernel the new low exponents are fixed integral combinations of the original ones. Keep both high coordinates free and repeat with the finitely many new components. At each node there are finitely many choices for the bounded vector and the component, including all sign choices at the initial nodes. Each low-only step lowers the low dimension. The original positive low exponents are recovered from the surviving low coordinates, so at low dimension one there can be no low-only relation. The resulting bounded relation involves a high exponent. The coefficient of $s$ must be nonzero eventually since $D_1+D_2=o(m)$. Dividing its high coefficients by their gcd proves (4). Passing to a subsequence fixes $P,Q$. [Amoroso, Leroux and Sombra, Theorem 3.1 and Remark 3.2](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11) · [Finite descent on low coordinates for two rational graphs](when-two-six-term-collisions-force-exponential-growth.md#a-bounded-integer-relation-between-the-two-shifts)

Since $0<s<m$ and $r=o(m)$, we have $0\le P\le Q$. At $P=0$ the four-term block $C=A+\sigma T^s$ has degree $O(D_1+D_2)$. The identities $C(x)=-x^m B(x)$ and $C(x^{-1})=-x^{-m}B(x^{-1})$ give $CC^--BB^-=0$ at $x$. Its constant coefficient is $4-3=1$, by the distinct signed sites. Its span is $O(D_1+D_2)<d$ eventually, an impossibility. At $P=Q$, put $C=\sigma+T^{m-s}B$. The same argument uses $AA^--CC^-$ with constant coefficient $3-4$. Thus $0<P<Q$.

## The quadratic field of the two equations

Return to the actual trinomials as polynomials in the indeterminate $T$ and let $K=\mathbb Q(T)$. The discriminant of $G$ is

```math
             (AA^-+BB^--1)^2-4AA^-BB^- .
```

At $T=1$, each of $A(1)^2,B(1)^2$ is either one or nine. The three possible discriminants are $-3,45,-35$, none a rational square. A square in $K$ that is regular and nonzero at one has rational square value there. Hence (3) is irreducible over $K$.

Besides (3), at $T=x$ the marked $V$ satisfies $[-\sigma(A+BV)]^Q-T^r V^P=0$ by (4). The resultant in $V$ of this polynomial and $G$ vanishes at $x$. Its Laurent coefficients involve only the short degrees and $r$. More explicitly, each input coefficient has Laurent exponents of size $O_Q(D_1+D_2+|r|)$ and the Sylvester determinant has size $Q+2$. The resultant therefore has span $O_Q(D_1+D_2)=o(d)$. After clearing a monomial it must vanish identically. Irreducibility of $G$ now gives the entire relation in the quadratic field $K(V)$:

```math
                  U=-\sigma(A+BV),\qquad U^Q=T^rV^P.                 \tag{5}
```

The elements $U,V$ both have degree two. Write $N$ for the quadratic norm. Multiplying the two conjugates in (3) and substituting into $N(U)$ gives

```math
 N(V)=\frac{A B^-}{A^- B},\qquad N(U)=\frac{A}{A^-},\qquad
 \left(\frac{A}{A^-}\right)^{Q-P}
 \left(\frac{B}{B^-}\right)^P=T^{2r}.                               \tag{6}
```

Every signed trinomial with unit ends has simple roots. After normalizing its constant write it as $1+cT^j+eT^D$. A repeated root $z$ would satisfy $|z|^{D-j}=j/D<1$ and $|z|^j=D/(D-j)>1$. Hence any zero or pole of $A/A^-$ or $B/B^-$ at a finite nonzero point has order $1$ or $-1$ after cancellation. If either function has such a zero or pole, (6) forces a contribution of the opposite sign from the other, giving $Q-P=P$. Coprimality yields $(P,Q)=(1,2)$.

## When both end trinomials are reciprocal

It remains to treat the possibility that both ratios in (6) are monomials. Each trinomial is then reciprocal up to sign, and its unique middle coefficient excludes an antisymmetric sign. Write $A=T^a C$ and $B=T^b E$, where $D_1=2a$, $D_2=2b$ and $C,E$ are nonconstant Laurent polynomials invariant under $T\mapsto T^{-1}$. Each has poles only at zero and infinity. By (6),

```math
                       r=(Q-P)a+Pb.
```

Let $u=T^{-a}U$ and $v=T^{b-a}V$. Equations (5) and (6) give $u^Q=v^P$ and $N(u)=N(v)=1$. Choose integers $j,k$ with $Pj+Qk=1$ and set $Z=u^jv^k$. Then $u=Z^P$, $v=Z^Q$, and $N(Z)=1$. Conjugation takes $Z$ to $1/Z$, so $t=Z+1/Z$ belongs to $K$. Dividing the first equation in (5) by $T^a$ and conjugating gives

```math
                  C+\sigma Z^{\pm P}+E Z^{\pm Q}=0 .
```

Here $t$ is nonconstant. Otherwise $Z$ would be algebraic over $\mathbb Q$. Subtracting these two equations and using that $E$ is nonconstant would force $Z^{2Q}=Z^{2P}=1$, hence $Z=\pm1$, incompatible with $V$ having degree two over $K$.

Define $S_j(t)=(Z^j-Z^{-j})/(Z-Z^{-1})$ for $j\ge1$. These are polynomials by the recurrence $S_1=1$, $S_2=t$, $S_{j+1}=tS_j-S_{j-1}$. Subtract the two equations, then substitute back to obtain

```math
             E=-\sigma\frac{S_P(t)}{S_Q(t)},\qquad
             C=-\sigma\frac{S_{Q-P}(t)}{S_Q(t)} .                     \tag{7}
```

The $Q-1$ roots $2\cos(\pi j/Q)$ of $S_Q$ for $1\le j<Q$ are distinct and none is a root of $S_P$, since $(P,Q)=1$. The nonconstant rational function $t(T)$ takes each of these values on the complex projective line. Each preimage is a pole of $E$ by (7), hence belongs to $`\{0,\infty\}`$. It follows that $Q\le3$. For $Q=3$, use $S_3=t^2-1$. If $P=1$, (7) gives $C^2=E^2-\sigma E$. The identity

```math
                 (2E-\sigma-2C)(2E-\sigma+2C)=1
```

makes each factor a unit in $\mathbb Q[T^{\pm1}]$. Such a unit is a monomial, and an inversion-invariant monomial is constant. This would make $C,E$ constant. For $P=2$, interchange $C,E$ to obtain the same contradiction. Therefore $(P,Q)=(1,2)$ in this last case as well.

## Recovering the seven coefficients

Now $r=2s-m$ and $V=T^{-r}U^2$. The original two equations in the quadratic field become

```math
       A+\sigma U+T^{-r}B U^2=0,\qquad
       T^r B^-+\sigma U+A^- U^2=0 .
```

The second equation follows also directly from (3), since $U,V$ are nonzero. As $U$ has degree two, both polynomials are scalar multiples of its minimal polynomial. Their linear coefficients are the same nonzero sign, so the polynomials coincide. Thus $B=T^r A^-$, which forces $r=D_1=D_2$ by the unit ends. This proves (2) for every sufficiently late input, the required contradiction.

For example, if the middle site stays a fixed positive fraction of the width away from its midpoint, every nontorsion factor has the asserted gap. More generally any failure of (2) suffices, even a one-position displacement or a single mismatched sign. At a prime $p$ let $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and take a multiplier of order at least $\lceil\log_2p\rceil$ with a qualifying seven-term word of degree less than $a$. At every sufficiently large prime a monic factor giving the mark is a nontorsion unit, has degree below $a$ and has measure at most $\sqrt7$. The norm bound $a^a(\sqrt7)^a<p$ transfers all binary equalities at this width. The ordinary support of the subset sums is at least $\exp(a(1-e^{-2\delta})/2)$, by the binary Gram bound, also valid at every native width. [Prime transfer at the natural width](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies) · [Binary Gram bound](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial)

## Common values of three-site and four-site sums

Write $S_a(y)$ for the ordinary subset sums of the first $a$ powers of $y$ in $\mathbb F_p$. For an integer $w\ge1$, let $R_j(w,y)$ be the residues represented by sums using exactly $j$ distinct positions in $0,\ldots,w-1$. Fix a physical span budget $B\ge\max(1,w-1)$. There is an absolute $c>0$ such that at every sufficiently large prime and every eligible multiplier as above, the bound

```math
        \frac{\ln|S_a(y)|}{a}\le c\min(1,\ln p/B)                    \tag{8}
```

forces every three-site and four-site representation of a common value to have disjoint supports. The triple sites form an arithmetic progression, and the four sites form two pairs reflected about the middle site of the triple. In particular,

```math
             |R_3(w,y)\cap R_4(w,y)|
                       \le \left\lfloor\frac{(w-1)^2}{4}\right\rfloor . \tag{9}
```

Thus a single common value with a pair of representations violating this description, or an intersection larger than (9), certifies growth at the original width with exponent $c\min(1,\ln p/B)$. For $B\le\ln p$ the exponent is absolute. When the two sets have no common value the intersection count is zero and supplies no such witness.

To prove the transfer even when the longer word is the first seven-term witness, take $c<1/8$. Under (8) there is an ordinary collision at the original width since $|S_a(y)|<2^a$. Select a monic irreducible factor of its trimmed signed difference which vanishes at $y$ modulo $p$, and lift $y$ to a root $x$ of this factor. The unit endpoints give an algebraic unit, its degree $d$ is less than $a$, and Jensen and Parseval give $M(x)\le\sqrt a$. A cyclotomic factor of degree below $a$ would give order at most $2a^2<\lceil\log_2p\rceil$. At the original width the norm cutoff $a^a(\sqrt a)^a<p$ identifies every binary equality with its native equality. Writing $\rho=\ln|S_a(y)|/a$, the binary Gram inequality gives $H=\ln M(x)\le-\tfrac12\ln(1-2\rho)\le2\rho$. Choose $2c<\min(\delta,1/520)$. Each trimmed signed difference of cost at most seven and span at most $B$ has norm bounded by $7^d e^{BH}<p$ under (8), since $7^a<p^{1/2}$ and $BH\le2c\ln p$. A modular zero therefore gives a native zero at this same $x$. [Natural-width lifting](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies) · [Five-term measure floor](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#five-and-six-terms)

Any overlap in the two representations would cancel and leave a nonzero signed relation of cost at most five, excluded by the five-term floor. The seven disjoint sites consequently give a reciprocal signed word by (2). Its three positive sites and four negative sites, up to reversing the overall sign, are each preserved by reflection about the midpoint of the full support. Only the odd side can contain that midpoint. The number of triples of positions forming an arithmetic progression is $\sum_{j=1}^{\lfloor(w-1)/2\rfloor}(w-2j)=\lfloor(w-1)^2/4\rfloor$. Each such triple gives just one residue, which proves (9).

## A finite degree bound from each rational approximation

For a nonreciprocal seven-term word (1) there is also an explicit bound. Put $D=\max(D_1,D_2)$. For **every** reduced fraction $0\le P/Q\le1$ with $Q\ge1$, every reciprocal irreducible factor has degree
```math
                d\le 4QD+2|Qs-Pm|.                                    \tag{10}
```
This can be used without finding any of the bounded relations in the intersection theorem. For example, if $m\ge2D$ it gives $d<4\sqrt{2mD}$. For the sharper bound at a particular word, the right side of (10) need only be minimized over finitely many $Q$: any bound already obtained discards larger $Q$ as soon as $4QD$ exceeds it.

Indeed set $r=Qs-Pm$. Take the Laurent resultant in $V$ of (3) and $[-\sigma(A+BV)]^Q-T^rV^P$. Every reciprocal factor divides that resultant after a monomial shift, by evaluating at a root and its inverse. The resultant is nonzero. Otherwise irreducibility of (3) gives (5) as a rational-function identity. For the interior fractions the deductions (6) and (7) and the comparison of the two quadratics force the whole word to be reciprocal. At either endpoint $Q=1$ and the second polynomial is nonzero of degree at most one, so it cannot contain (3). The coefficients of (3) have exponents between $-D$ and $D$. Those of the other polynomial lie between $\min(0,r)$ and $\max(QD,r)$. Each nonzero Sylvester determinant term uses $Q$ coefficients from (3) and two from the other polynomial. Its exponent span across all these terms is at most $2QD+2(QD+|r|)$, proving (10).

For the square-root bound choose $K=\lfloor\sqrt{m/(2D)}\rfloor\ge1$. Among the $K+1$ multiples of $s/m$ from zero through $K$ on the unit circle, two have circular distance at most $1/(K+1)$. Thus there exist $1\le Q\le K$, $0\le P\le Q$ with $|Qs-Pm|\le m/(K+1)$. Reducing the fraction only improves (10). The claimed bound follows from $4KD+2m/(K+1)<4\sqrt{2mD}$.

In particular the threshold is **numerical** throughout the class $|2s-m|\le2D$ of nonreciprocal signed words. Taking $P/Q=1/2$ gives $d\le12D$. For a nontorsion reciprocal factor with $H=\log M(f)\le1/10$, take the end of width $D$ in the radial Jensen bound for seven terms. Combining it with the disk-and-slit inequality gives
```math
        (1-3H)^2\le \frac{40d}D H\log(2e\sqrt5/H)
                    \le480 H\log(2e\sqrt5/H).
```
For $H\le1/6000$ the left side exceeds $0.99$, while the increasing right side is less than $480\cdot12/6000=0.96$. Here $\log(12000e\sqrt5)<12$, for example by $(8/3)^{11}>12000\sqrt5$. Nonreciprocal factors satisfy the larger bound of Smyth. Thus every nontorsion factor has $H>1/6000$ in this class. [Radial Jensen bound (3) and disk-and-slit inequality](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#a-bound-from-the-three-highest-terms)

At every sufficiently large eligible prime this gives $\log|S_a(x)|>a/6002$ if the qualifying relation has physical span at most $\log p$. Indeed a binary rate at most $1/6002$ supplies the natural-width lift as above, with $1-e^{-2H}\le2/6002$. This implies $H<1/6000$ since $e^{1/3000}>1+1/3000$. The seven-term relation lifts because $7^d\exp(H\log p)<p$. This contradicts the numerical bound for its factor.

For a concrete instance, the word $1-T^2-T^3-T^5+T^9+T^{10}-T^{11}$ gives equal sums on the nonarithmetic triple $`\{0,9,10\}`$ and the four sites $`\{2,3,5,11\}`$. It has the nontorsion reciprocal factor $f=T^6-T^4-T^3-T^2+1$. The following exact check constructs the resultants for all 29 reduced fractions in $[0,1]$ with denominator at most nine. Each is nonzero, contains $f$, and satisfies the span bound.

```gp
{
A=1-x^2-x^3; B=1+x-x^2; s=5; m=9; sig=-1;
W=A+sig*x^s+x^m*B; f=x^6-x^4-x^3-x^2+1;
if(W%f||!polisirreducible(f)||poliscyclo(f)||W==polrecip(W),error("example"));
D=max(poldegree(A),poldegree(B)); Ar=polrecip(A)/x^poldegree(A); Br=polrecip(B)/x^poldegree(B);
G=x^D*(Ar*B*y^2+(A*Ar+B*Br-1)*y+A*Br);
count=0;
for(Q=1,9,for(P=0,Q,if(gcd(P,Q)!=1,next);r=Q*s-P*m;
  V=x^max(0,-r)*((-sig*(A+B*y))^Q-x^r*y^P); R=polresultant(G,V,y);
  if(R==0||R%f||poldegree(R)-valuation(R,x)>4*Q*D+2*abs(r),error("resultant"));
  count++));
if(count!=29,error("fraction count"));
}
```
