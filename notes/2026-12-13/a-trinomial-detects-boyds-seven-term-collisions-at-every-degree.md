# A trinomial detects collisions throughout Boyd’s seven-term family

Let $B(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y$. For $s\ge3$, the seven terms of $P_s(T)=B(T,T^s)$ give an ordinary subset summing to zero at every root. For all sufficiently large $s$ there is a nontorsion irreducible factor. Every such monic factor $f$ is reciprocal of even degree $d\ge s/35$ and satisfies $1<M(f)<1.256$. The degree bound is uniform in the choice of factor. [Boyd and Mossinghoff's curve](https://doi.org/10.1080/10586458.2005.10128936) · [Degree bound for each factor](../../research/lehmer-mahler-measure/a-uniform-mahler-gap-for-boyds-primitive-specializations.md) · [Measure ceiling and reciprocity](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md)

Write $f(T)=T^{d/2}F(T+T^{-1})$ and $C_m(z+z^{-1})=z^m+z^{-m}$. For every fixed auxiliary prime $\ell$ and $C>0$ the following two estimates hold as $s$ tends to infinity:

```math
 \max_{1\le m\le Cd}
 \frac{\deg\gcd(\overline F,\overline C_m^\ell-\overline C_m)}{d/2}
 \ \ll_{\ell,C} d^{-1/2},
 \qquad
 \deg\gcd(f\bmod 2,1+T+T^{s+1})\ge d/2.
```

Thus the trinomial modulo two guarantees a positive fraction of the original positions with distinct subset sums on all eligible short lists marked by these factors. Its span is at most $36d$. Every fixed finite collection of scalar tests at times through $Cd$ detects a vanishing fraction, uniformly even if all those times are tested. [Positive fraction from a sparse modular polynomial](a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

For each fixed $s,f$ these collisions occur at actual admissible primes. Take completely split primes $q$ of the splitting field of $f$, which have positive density. In a dyadic interval, those with a reducing root of order below $\lceil\log_2 q\rceil$ divide the norms of $\alpha^j-1$ for $j=O(\ln q)$, where $\alpha$ is one root of $f$. The total log of those nonzero norms is $O_f((\ln q)^2)$, so omitting such primes preserves the positive density. Eventually the double-logarithmic list includes every site of $P_s$. [Short-list transfer and order estimate](when-one-prime-certifies-a-failure-of-the-three-doubling-rate.md#prime-witnesses-from-one-fixed-unit)

## The scalar gcd bound with multiplicity

For any $t\ge1$ let $D=\gcd(B(T,T^s),T^t-1)$ in $\mathbb F_\ell[T]$. Set $b=\lceil\sqrt t\rceil$. Among the $b+1$ residues $0,s,\ldots,bs$ modulo $t$, two have circular distance at most $b$, by dividing the representatives in $[0,t)$ into $b$ equal intervals. Thus there are integers $1\le i\le b$, $|k|\le b$ such that $si\equiv k\bmod t$. Over the ring $\mathbb F_\ell[T]/D$ the element $T$ is a unit. At $X=T$, $Y=T^s$, both $B$ and

```math
 L(X,Y)=X^{\max(-k,0)}Y^i-X^{\max(k,0)}
```

vanish. Hence $D$ divides their resultant in $Y$, by the polynomial Bézout identity for the resultant. This argument retains every multiplicity in $D$.

The resultant is nonzero in every characteristic. A common component over the torus would give an identity $B(U^a,cU^b)=0$ with $a>0$, $b$ integral and $c\ne0$ in the algebraic closure: these monomial parametrizations describe the components of $Y^i=X^k$, also after taking out any inseparable multiplicity. For $b>0$, $-a<b<0$, and $b<-a$, the smallest exponent after substitution is uniquely $0$, $b$, and $a+2b$, respectively. For $b=0$ or $b=-a$ the extreme coefficients force $c=-1$, whereas $B(X,-1)=X$ and $B(X,-1/X)=1$. The bidegree of $B$ is $(2,2)$, so the nonzero resultant has degree at most $2i+2|k|\le4\lceil\sqrt t\rceil$.

For the trace gcd use the identity in characteristic $\ell$

```math
 T^{\ell m}\big((T^m+T^{-m})^\ell-(T^m+T^{-m})\big)
       =(T^{(\ell-1)m}-1)(T^{(\ell+1)m}-1).
```

A trace gcd of degree $r$ lifts under $T+T^{-1}$ to a common divisor of degree $2r$ of $f\bmod\ell$ and the product on the right, after clearing the monomial. Since $f\mid P_s$, the bound just proved at $t=(\ell-1)m$ and $t=(\ell+1)m$ gives the first estimate.

## The three-term test

In characteristic two, $B(X,Y)=(1+X+XY)(1+Y+XY)$. At $X=T$, $Y=T^s$ these two factors are $A=1+T+T^{s+1}$ and its reciprocal $`A^*`$. Since $`\bar f\mid AA^*`$, the product $`\gcd(\bar f,A)\gcd(\bar f,A^*)`$ is divisible by $\bar f$. This follows by comparing the multiplicities of each irreducible factor. Reciprocity of $\bar f$ makes the two gcd degrees equal, proving the lower bound $d/2$.
