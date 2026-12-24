# A four-site relation with a nonintegral middle ratio

## Growth from one relation

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $n$. Fix $A>0$ and coprime integers $P>Q>1$. Suppose that

~~~math
     Q+sP x^{u}+\epsilon sP x^{w}+\epsilon Q x^{u+w}=0,\qquad
     0\lt u\lt w,\qquad u+w\le An,\qquad s,\epsilon\in\{-1,1\}.
~~~

Put $a=u/\gcd(u,w)$, $b=w/\gcd(u,w)$ and $L=\ln(P/Q)$. For independent fair bits let

~~~math
   g=-\frac1n\ln\max_{y\in\mathbb F_p}
           \Pr\left(\sum_{i=0}^{n-1}\xi_i x^i=y\right).
~~~

**Theorem.** Along any sequence with $g\to0$ one must have $a,b\to\infty$ and

~~~math
           \boxed{\displaystyle
           \limsup \frac{a(\ln\ln b)^3}{(\ln b)^4}
                         \le \frac{2L}{9\ln Q}.}                       \tag{1}
~~~

Consequently for each $\delta>0$ there is $c=c(A,P,Q,\delta)>0$ such that for $b\ge3$

~~~math
       a\ \ge\ \left(\frac{2L}{9\ln Q}+\delta\right)
                 \frac{(\ln b)^4}{(\ln\ln b)^3}
       \Longrightarrow
       \left|\sum_{i=0}^{n-1}\{0,x^i\}\right|\ \ge\ e^{cn}.
~~~

In fact $g\ge c$. In particular any lower bound $a\ge b^\eta$ for fixed $\eta>0$ suffices. The earlier [two-relation theorem](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#the-shape-forced-by-four-sites) allows arbitrary spacings. Here just one relation suffices under the displayed spacing condition.

## A fixed polynomial in two separated groups of powers

Let $D\in\mathbb Z[T]$ be a fixed primitive polynomial of degree $r\ge1$ with nonzero constant term and leading coefficient of magnitude $Q\ge1$. Write $`D^*(T)=T^r D(1/T)`$ and assume $`D,D^*`$ are coprime in $\mathbb Q[T]$. Use

~~~math
    C=\ln M(D),\qquad L=C-\ln Q=\sum_i m_i L_i,\qquad
    L_i=\ln|q_i|,
~~~

where $`q_i`$ are the distinct roots outside the unit circle and $`m_i`$ their multiplicities. Consider the more general relation

~~~math
          x^w D(x^u)+\epsilon D^*(x^u)=0,\qquad
          0\lt u\lt w,\qquad w+ru\le An,\qquad \epsilon\in\{-1,1\}.
~~~

For $D(T)=QT+sP$ it gives the four-site relation above after multiplication by $\epsilon$.

**General form.** If $Q>1$ and $L>0$, the same theorem holds with this $L$ and constants depending on $D,A,\delta$. If $L=0$, the growth bound holds without the spacing condition. For $Q=1$ a restriction on the numbers of conjugates in each cluster is given in (4) below.

## Passing to primitive exponents

Suppose $g\to0$. Necessarily $n\to\infty$, since conditioning on all bits but the first gives largest probability at most $1/2$. By the [transfer at the original width](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#transfer-to-the-full-prime-field-word) there is a nontorsion algebraic unit $\xi$ at which the same integer polynomial vanishes, with $\ln M(\xi)\to0$. Indeed the lift has degree $`d_0=o(n)`$ and log Mahler measure $o(1)$, and any nonzero norm of the relation at the lift would be divisible by $p$ with log absolute value at most

~~~math
              d_0\ln(2\|D\|_1)+An\ln M(\xi)=o(n).
~~~

Write $\mathrm h$ for absolute logarithmic height. We first show $u\mathrm h(\xi)\to0$ and $w/u\to\infty$. At a conjugate of maximum modulus $R>1$, the gap of at least $u$ between the top exponent and all others gives $`R^u\le 2\|D\|_1`$. By [Dimitrov's house bound](https://arxiv.org/abs/1912.12545), $`d_0\ln R\ge(\ln2)/4`$, hence $`u=O_D(d_0)`$ and $u\mathrm h(\xi)\to0$. The relation has at most $2r+2$ terms, so [Dobrowolski's sparse-factor lemma](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) gives $`M(\xi)-1\gg_D d_0/(w+ru)`$. Thus $w/u\to\infty$.

Put $h=\gcd(u,w)$, $\alpha=\xi^h$, $d=\deg\alpha$, $H=\ln M(\alpha)=d\mathrm h(\alpha)$, $\beta=\alpha^a=\xi^u$ and $B=b/a$. We have

~~~math
    W(\alpha)=0,\qquad W(T)=T^bD(T^a)+\epsilon D^*(T^a),
    \qquad B\to\infty,\qquad bH/d\to C .                              \tag{2}
~~~

To prove the last limit note first that $`\alpha^b=-\epsilon D^*(\beta)/D(\beta)`$ and $D(\beta)\ne0$ by coprimality. Hence $\mathbb Q(\alpha)=\mathbb Q(\beta)=K$ since $\gcd(a,b)=1$. Also $\mathrm h(\beta)\to0$, so $d\to\infty$ by bounded-degree finiteness. Let $N$ denote the norm from $K$ to $\mathbb Q$. The projective height formula gives

~~~math
     bH/d=\frac1d\sum_{\sigma:K\to\mathbb C}
       \ln\max\big(|D^*(\sigma\beta)|,|D(\sigma\beta)|\big)
                                  -\frac1d\ln|N(D(\beta))|.
~~~

Indeed the two entries of the projective point generate the same ideal since their ratio is a unit. In the first term subtract $`r\ln^+|\sigma\beta|`$ inside the sum. The change after division by $d$ is $o(1)$, and the new integrand is bounded and continuous by coprimality and the degrees. By [Bilu equidistribution](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1), the limit is its circle average, equal to $C$ since the two moduli agree on the circle.

For the second term let $`R_0=|\mathop{\mathrm{Res}}(D,D^*)|>0`$. The common ideal divides $`(R_0)`$. Fix a prime $`\ell\mid R_0`$ and normalize each valuation $\nu$ over $\ell$ by $\nu(\ell)=1$. Then $`\nu(D(\beta))\le v_\ell(R_0)`$. Even if $\ell$ divides both extreme coefficients, the reduction of $D$ is nonzero by primitivity. Every nonzero root of the reduction belongs to $`\mathbb F_{\ell^{r!}}^\times`$. With $m=\ell^{r!}-1$ this gives

~~~math
       D(T)\mid T^r(T^m-1)^r\pmod\ell,\qquad
       \min(1,\nu(D(\beta)))\le r\,\nu(\beta^m-1).
~~~

For the second inequality lift the polynomial divisibility to an identity with error in $\ell\mathbb Z[T]$ and use that $\beta$ is a unit. Thus $`\nu(D(\beta))\le v_\ell(R_0)r\,\nu(\beta^m-1)`$. For any such fixed $m$ one has $`\ln|N(\beta^m-1)|=o(d)`$. Indeed subtract $`m\ln^+|z|`$ from $`\ln|z^m-1|`$, truncate from below, use equidistribution and lower the truncation level. The circle mean is zero and the norm is a nonzero integer. This is the [binomial norm estimate](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#a-single-relation-determines-two-scales). Summing the valuation bounds with their local degrees over the finitely many exceptional primes proves $`\ln|N(D(\beta))|=o(d)`$, as needed for (2).

In fact $H\to0$. Raising to a power alone need not preserve small log measure. Here $`M(\alpha)\le 2\|D\|_1`$ by the coefficient sum of $W$. If $H$ stayed bounded below on any subsequence, (2) would give $b+ra=O(d)$ there. The [gap on a sparse division line](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md) applied to $W$ at $\alpha$ would bound $\ln M(\xi)$ away from zero, a contradiction.

## The discriminant of every divisor power

Let $v$ count the exterior conjugates of $\alpha$. For each such conjugate $z$ set $y=z^a$. Its equation is $`|y|^B=|D^*(y)/D(y)|`$. There is a fixed $\eta>0$ such that $`|y|\ge 1+\eta`$ for all sufficiently late indices. Indeed $`D,D^*`$ have no roots on the unit circle since they are coprime and have real coefficients. In a sufficiently small annulus $`1\le |y|\le1+\eta`$, integrating the radial logarithmic derivative gives

~~~math
             \left|\ln|D^*(y)/D(y)|\right|\ll_D\ln|y|.
~~~

This excludes every $`|y|>1`$ there when $B$ is large. Also $y$ stays bounded since the rational function is bounded near infinity. The equation now forces $y$ to approach one of the exterior roots $`q_i`$. Such a root must exist since $v\ge1$, proving the unrestricted assertion for $L=0$.

Assign each exterior $z$ to the nearest $`q_i`$ to $z^a$. For large $B$ this is unambiguous. Near $`q_i`$, the denominator has a zero of order $`m_i`$ so $`|y-q_i|\ll_D |y|^{-B/m_i}`$. This is exponentially small in $B$, hence $`B(\ln|y|-L_i)=o(1)`$. Write $`v_i`$ for the number assigned to $`q_i`$ and $`V=\sum_i v_iL_i`$. We obtain

~~~math
         |y-q_i|\ll_D e^{-BL_i/m_i},\qquad
         aH=(1+o(1))V,\qquad v\asymp_D V=o(d).                       \tag{3}
~~~

Here $aH/d=\mathrm h(\beta)\to0$. Also $a\to\infty$ since $V$ is bounded away from zero and $H\to0$.

Let $k$ be any positive divisor of $a$. The power $\gamma=\alpha^{a/k}$ has degree $d$ since $\gamma^k=\beta$ generates $K$. For each $i$ there are $k$ roots $`\rho_{ij}`$ of $`Z^k=q_i`$. Assign each corresponding exterior $z$ to the root given by

~~~math
      z^{a/k}=\rho_{ij}\exp\left(\frac1k\mathop{\mathrm{Log}}
                                       \frac{z^a}{q_i}\right)
~~~

using the principal logarithm near one. Let $`v_{ij}`$ count the assignments. Each exterior cluster has diameter $`O_D(e^{-BL_i/m_i}/k)`$. The minimal polynomial of $\alpha$ is reciprocal for all sufficiently late indices by [Smyth's gap](../2026-12-18/two-distinct-four-term-relations-force-exponential-binary-growth.md#the-shape-forced-by-four-sites), so inversion gives interior clusters of the same sizes and at most the same diameters.

Write $\Delta(\gamma)$ for the absolute discriminant of the minimal polynomial. We will prove uniformly over $k\mid a$ that

~~~math
 \boxed{\displaystyle
       \frac{\ln\Delta(\gamma)}d+\frac{2V\ln Q}{kL}
         +\frac{2C}{V}\sum_{i,j}\frac{L_i}{m_i}
                   \left(v_{ij}-\frac{Vm_i}{kL}\right)^2
                         \ \le\ \ln d+2C+o(V) .}                    \tag{4}
~~~

Compute the logarithm of the squared absolute Vandermonde on the $d$ conjugates of $\gamma$. Separate the $d-2v$ points on the unit circle from the $2v$ points off it.

* The pairs both on the circle contribute at most $(d-2v)\ln(d-2v)\le d\ln d$ by Hadamard's determinant bound.
* The pairs both off the circle contribute at most
  $`-2B\sum_{i,j}(L_i/m_i)v_{ij}(v_{ij}-1)+O_D(v^2)`$.
  Indeed for each $i,j$ there are $`v_{ij}(v_{ij}-1)`$ unordered pairs inside its exterior cluster and inside its interior cluster together. Every other distance is bounded by a constant.
* The cross pairs contribute at most $2dV/k+o(dV)$. For this we need the angular distribution of the points on the circle.

Here are details for the last estimate. Since $\mathrm h(\gamma)\le aH/d\to0$, Bilu equidistribution gives convergence of the conjugate measures to uniform measure on the circle. By (3) the same holds after deleting the points off the circle. Call the remaining points $`y_j`$. For $z$ in any fixed compact disk,

~~~math
       \frac1{d-2v}\sum_j\ln|y_j-z|\le \ln^+|z|+o(1)
~~~

uniformly. Otherwise pass to a subsequence with $z$ convergent, truncate the logarithm from below at a fixed negative level and use continuity of the truncated kernel. Lowering the truncation level to minus infinity gives the asserted upper bound by Jensen's formula. This also proves uniformity as $k$ varies, since every sequence of choices satisfies the same height bound. Apply this at each of the $2v$ points, whose positive log radii sum to $aH/k=(1+o(1))V/k$, and double for the squared determinant.

Combining the estimates and dividing by $d$ gives

~~~math
   \frac{\ln\Delta(\gamma)}d
      \le \ln d+\frac{2V}k
                 -\frac{2B}{d}\sum_{i,j}\frac{L_i}{m_i}
                                  v_{ij}(v_{ij}-1)+o(V).
~~~

By (2) and (3), $B/d=(C+o(1))/V$. Since $`\sum_{i,j}v_{ij}^2\le v^2`$, the substitution costs $o(V)$. Also $`\sum_{i,j}(L_i/m_i)v_{ij}\le V`$, and

~~~math
        \sum_{i,j}\frac{L_i}{m_i}v_{ij}^2
           =\frac{V^2}{kL}+
             \sum_{i,j}\frac{L_i}{m_i}
                         \left(v_{ij}-\frac{Vm_i}{kL}\right)^2 .
~~~

This proves (4) since $C-L=\ln Q$.

## The two coefficient regimes

For $Q>1$, take $k=1$. Since $\Delta(\alpha^a)$ is a positive integer, (4) implies

~~~math
         V\le\left(\frac{L}{2\ln Q}+o(1)\right)\ln d.
~~~

By (3) and [the general degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution),

~~~math
  a=\frac{(1+o(1))V}{H}
      \le\left(\frac{2L}{9\ln Q}+o(1)\right)
                              \frac{(\ln d)^4}{(\ln\ln d)^3}.
~~~

Since $d/b\to0$ by (2) and the last scale is eventually increasing, this gives (1). Existence of $c$ follows by contradiction along a sequence with $g\to0$, using the fact that support size is at least the reciprocal largest atom.

For $Q=1$ the term linear in $V$ at $k=1$ vanishes. Still, if $V/\ln d\to\infty$, then (4) gives

~~~math
     \max_{k\mid a}\ \sum_{i,j}\frac{L_i}{m_i}
                  \left(\frac{v_{ij}}{V}-\frac{m_i}{kL}\right)^2
                                                      \ \to\ 0 .
~~~

For fixed $k$ along the indices where it divides $a$, this forces equal limiting proportions among the $k$ phases at each pole, with total counts asymptotically proportional to pole multiplicities. The argument leaves open uniform exponential growth at integral middle ratios, at smaller reduced gaps for $Q>1$, and without a prescribed relation.
