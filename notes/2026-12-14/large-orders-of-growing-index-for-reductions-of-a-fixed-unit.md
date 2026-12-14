# Large orders of growing index for reductions of a fixed unit

Fix an algebraic unit $\alpha$ of infinite multiplicative order, with monic minimal polynomial $P$ of degree $d$. For every $t>0$ there is a constant $c_P>0$ such that infinitely many primes $p$ have a root $x$ of $P$ in $\mathbb F_p$ whose order $r$ satisfies

```math
 \ln r>c_P(\ln p)^{t/(t+2)},\qquad
 \frac{p-1}{r}\ge c_P(\ln p)^{1/(t+2)}.                    \tag{1}
```

The threshold for the proof can depend on $P,t$. In particular every fixed source occurs at arbitrarily large primes in the prescribed interval

```math
 \exp((\ln p)^{1/4})\lt r\le\frac{p-1}{(\ln p)^{1/4}}.          \tag{2}
```

## Prime divisors of polynomial values

Let $m$ tend through positive integers, choose $\beta^m=\alpha$ and a primitive $`m`$th root of unity $\zeta$. The field $E=\mathbb Q(\beta,\zeta)$ has degree $D\le dm\varphi(m)\le dm^2$. Some integer $1\le k\le D^2+1$ makes $\theta=\beta+k\zeta$ a primitive integral element of $E$. Each pair of distinct embeddings of $E$ can agree on $\theta$ for at most one $k$, since they disagree on at least one generator. Thus a choice avoiding all these coincidences has $D$ distinct conjugates. Every conjugate of $\theta$ has modulus at most $R=D^2+1+\max(1,\max_{P(z)=0}|z|)$. Write $F$ for the monic minimal polynomial of $\theta$. The product of pairwise root differences gives $`\ln|\mathop{\mathrm{disc}} F|\le D(D-1)\ln(2R)`$. For large $m$, the inclusion of $\mathbb Q(\zeta)$ gives $D>1$, so $F(j)\ne0$ for integers $j$.

Set $Y=\lceil\exp(m^t)\rceil$, which eventually exceeds every fixed power of $m$. With $U=\max_{1\le j\le Y}\ln|F(j)|$,

```math
 U\le D\ln(2Y),\qquad
 \sum_{j=1}^{Y}\ln|F(j)|\ge D Y\ln Y-O(DY).                 \tag{3}
```

Indeed $|F(j)|\ge(j/2)^D$ for $j\ge2R$, and the omitted initial terms in $\ln(Y!)$ total $O(R\ln(2R))=o(Y)$. Every omitted polynomial value is a nonzero integer.

For each prime $p$ dividing one of the values, its **total** logarithmic contribution to the product in (3) is at most

```math
        D Y\frac{\ln p}{p-1}+D U.                             \tag{4}
```

To prove this even at primes dividing the discriminant, factor $F$ over $\overline{\mathbb Q}_p$ and normalize $v_p(p)=1$. For a root $\eta$, choose $`j_*`$ maximizing $v_p(j-\eta)$ on the interval. For $`j\ne j_*`$, the ultrametric inequality gives $`v_p(j-\eta)\le v_p(j-j_*)`$. Their sum is at most $`v_p((j_*-1)!(Y-j_*)!)\le Y/(p-1)`$. At $`j_*`$, all conjugate contributions are nonnegative by integrality, so $`v_p(j_*-\eta)\ln p\le U`$. Summation over the $D$ roots proves (4).

The product has more than $Y^{1/4}$ distinct prime divisors for large $m$. Otherwise split their sum of $\ln p/(p-1)$ at $\sqrt Y$. The smaller primes contribute at most $\tfrac12\ln Y+O(1)$, using $\sum_{p\le u}\ln p/(p-1)\le\ln u+O(1)$. This elementary bound follows from $\sum_{p\le u}\lfloor u/p\rfloor\ln p\le\ln(\lfloor u\rfloor!)$, Chebyshev's estimate $\sum_{p\le u}\ln p=O(u)$, and convergence of $\sum_{j\ge2}\ln j/(j(j-1))$. The larger primes contribute $O(Y^{-1/4}\ln Y)$ since $\ln v/(v-1)$ decreases for $v>1$. Summing the error $DU$ in (4) costs $O(D^2Y^{1/4}\ln Y)=o(DY)$. The resulting bound contradicts (3).

## Selecting the order

Discard the primes dividing $`m\mathop{\mathrm{disc}}F`$. There are $O_P(m^4\ln(2m))$ of them. Each remaining prime divisor of a value $F(j)$ yields a degree-one prime of $E$. Indeed $p$ does not divide the index of $\mathbb Z[\theta]$ in its ring of integers, so the map $\theta\mapsto j\bmod p$ gives a residue map there. The image of $\zeta$ has order $m$ because the cyclotomic factors of $T^m-1$ are relatively prime modulo $p$. Thus $p\equiv1\bmod m$ and $x=\beta^m\bmod p$ is a nonzero $`m`$th power with $P(x)=0$ and $r\mid(p-1)/m$.

Also discard every prime where any root of $P$ has order at most $T=\lfloor Y^{1/12}\rfloor$. Each such prime divides at least one of the nonzero integers $`\mathop{\mathrm{Res}}(P,X^j-1)`$ for $1\le j\le T$. Writing $H=\sum_{P(z)=0}\ln\max(1,|z|)$ gives $`\ln|\mathop{\mathrm{Res}}(P,X^j-1)|\le d\ln2+jH`$. Hence only $O_P(T^2)=O_P(Y^{1/6})$ further primes are discarded. Together the two discarded sets have size $o(Y^{1/4})$.

Every surviving $p$ has $r>Y^{1/12}$ and $(p-1)/r\ge m$, while $`\ln p\le D\ln(2Y)\le 3d\,m^{t+2}`$ eventually. In particular these primes are unbounded as $m$ grows. Substitution proves (1), for instance with $c_P=1/(36d)$ independently of $t$. Taking $t=1$ proves (2). This counting argument gives infinitely many primes for each fixed $P$.

## Consequence for near-maximal exponential sums

Put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and let $N(p,x)$ count $\xi\in\mathbb F_p$ with $|\sum_{j=0}^{a-1}\exp(2\pi i\xi x^j/p)|\ge a-1$. Let $L$ be the infimum of $M(P)$ over noncyclotomic primitive irreducible integer polynomials with nonzero constant term. **The optimal exponent in a uniform bound $N(p,x)\le p\exp(-ca)$ on (2) is $\ln L$.** Here uniform means every sufficiently large prime and every $x$ in the displayed interval.

The full-order upper bound of the supplied manuscript already gives the exponent $\ln L$ since (2) implies $r\ge\lceil\log_2p\rceil$ eventually. In the opposite direction choose any fixed polynomial in the infimum with $1<M(P)<2$. Its leading and constant coefficients have absolute value one, so its roots are units and (2) applies. At every sufficiently large prime in the resulting sequence, the fixed-polynomial estimate gives $N(p,x)/p\ge C_P a^{-s/2}M(P)^{-a}$, where $s$ counts the unit-circle roots. It follows by taking $p\to\infty$ first that $c\le\ln M(P)$. Such polynomials approach $L$ since $L<2$ (for example $X^2-X-1$ has measure $(1+\sqrt5)/2$). Thus $c\le\ln L$. Positivity of this common exponent remains open. [Fixed-polynomial lower estimate (1) and the full-order comparison](one-order-interval-for-near-maximal-exponential-sums.md#how-a-failed-exponent-gives-a-fixed-polynomial)
