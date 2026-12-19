# Finding the period of a slow word from its residue classes

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ of order at least $n$. For $`I\subseteq\{0,\ldots,n-1\}`$ let $Y(I)$ be the number of different sums of subsets of the indicated powers of $x$, with $Y(\varnothing)=1$. Put

~~~math
  S=\ln Y(\{0,\ldots,n-1\}),\qquad a=S/n,\qquad
  Z_q=\prod_{j=0}^{q-1}Y(\{0\le i\lt n:i\equiv j\bmod q\}).
~~~

Thus $Z_q$ counts the different vectors seen by adding separately in the residue classes. This uses only the original $n$ powers, for every $q$. The number $H_n$ is the smallest positive log Mahler measure of an algebraic unit of degree at most $n$.

**Theorem.** Suppose

~~~math
                     a\le 5H_n/4,\qquad a\text{ sufficiently small}.   \tag{1}
~~~

Then the following set of integers is the **complete set of divisors of one integer** $m<n$ given by the equality

~~~math
              \boxed{\displaystyle
                 \{1\le q\le n: Z_q^4\le e^{5S}\}
                         =\{q:q\mid m\}.}                             \tag{2}
~~~

In particular its largest element gives $m$ by an integer comparison. Put $y=x^m$ in the same prime field, and let $a'$ be the log number of ordinary subset sums of the first $n$ powers of $y$, divided by $n$. Then $y$ has order at least $n$ and

~~~math
             (1-o(1))H_n\le a'\le a+\epsilon(a),
        \qquad \epsilon(a)=C\exp(-c\ln(1/a)/a).                       \tag{3}
~~~

At $y$ the only divisor passing the same test is one. Here and below the positive absolute constants in $\epsilon$ can be adjusted. The power $m$ may be much larger than $1/a$. For the growth obtained from a single word at this multiplier see the [simultaneous count](how-many-readings-of-one-binary-word-give-exponential-growth.md).

### A restriction at every prime before imposing (1)

For any sufficiently small $a$ there exists an integer $m<n$ with the following property. Given $0<\eta<\ln2$ and $a$ sufficiently small in terms of $\eta$, with $T=C_\eta/H_n$,

~~~math
       \ln Z_q< n(\ln2-\eta)
          \quad\Longrightarrow\quad
       q/\gcd(q,m)\in\mathcal D(T),                                   \tag{4}
~~~

where $\mathcal D$ is the [explicit divisor list](a-divisor-list-for-all-powers-of-small-log-measure.md). In fact it suffices that **one nonempty subset** $I$ of the positions in one residue class has $\ln Y(I)<|I|(\ln2-\eta)$. Thus the number of exceptional strides in all of $\mathbb N$ is at most $\tau(m)|\mathcal D(T)|$. For a fixed $\eta$ this is at most $\tau(m)(\ln n)^{3+o(1)}$ by the [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) and the divisor estimate. Under (1) the same $m$ works in (2) and (4), and at $y$ one may take $m=1$ in (4).

## Passing from every mask to one unit

For a position set $I$, let $\Lambda_I(x)$ be the lattice of integer relations at $x$ supported on $I$. At threshold $v$ minimize

~~~math
       \ln\det M+(|I|-\mathrm{rank}\,M)v,\qquad M\subseteq\Lambda_I(x),
~~~

using Euclidean covolume in the span and $\det0=1$. At the full word and $v=\ln\sqrt2$ write $B$ for the minimum and $b=B/n$. We have $b\ll a$ by [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and $b\le(1+o(1))a$ by the [peak comparison (3)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support). Indeed the negative log peak is at most $S$.

The [exact mask theorem (2)–(4)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives an algebraic unit $\alpha$ reducing to $x$, of degree $d<n$, with

~~~math
       H_n\le H=H(\alpha)\le b\le(1+o(1))a,\qquad d=o(n).
~~~

Here $H(\cdot)$ is log Mahler measure and $H>0$. We will use **all** masks in $[0,c_0 n/a)$ with $c_0$ sufficiently small. At threshold $v=c_0\ln(1/a)/a$ on each such mask, the greatest-rank minimizing lattice at $x$ is also the one at $\alpha$.

In particular, at every such mask $I$, each modular class of binary words on $I$ takes at most

~~~math
                             \exp(|I|\epsilon(a))                     \tag{5}
~~~

different values at $\alpha$. Indeed project the modular kernel off the minimizing span and scale by $e^{-v}$. All sublattices of the resulting lattice have covolume at least one by testing a lift together with the minimizer. Subtract a representative in the class. The projected and scaled differences have norm at most $e^{-v}\sqrt{|I|}$. The [Gaussian lattice point estimate](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md#counting-points-in-the-projection) bounds the log point count by

~~~math
           |I|\big(-2\ln(1-e^{-2v})+4\pi\mathrm e\,v e^{-2v}\big).
~~~

Equal projections give equal values at $\alpha$ by primitivity of the minimizer in the modular kernel. This proves (5). Notice that the error is proportional to the size of the mask, so summing over residue classes costs just $n\epsilon(a)$.

Take $m$ to be the exponent gcd of the minimal polynomial of $\alpha$. For a mask in a single class modulo $q$, native differences vanishing at $\alpha$ correspond, after removing a nonzero factor, to polynomials vanishing at $\alpha^q$. Every rank-$`r`$ lattice of these relations has log covolume at least $rH(\alpha^q)$. Indeed use a lattice basis in echelon form ordered by strictly increasing degree in the powers of $\alpha^q$. Orthogonalizing each row leaves a nonzero integer leading coefficient and divisibility over the reals by the same minimal polynomial, so Jensen and Parseval give norm at least $\exp H(\alpha^q)$. Inserting zero coordinates does not change norms. Applying the same scaled lattice point estimate, now to all native differences in a class with $v=H(\alpha^q)$, shows that sufficiently large $H(\alpha^q)$ gives log support at least $|I|(\ln2-\eta/2)$. Equation (5) and the divisor list prove (4).

## Determining the divisors

We prove (2) under the slightly wider assumption $a\le 7H_n/5$ with $a$ sufficiently small. Since $H<2H_n\le2H_d$, the [integer ratio (5)](a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives for every positive $q$

~~~math
             H(\alpha^q)=t_q H,\qquad
          t_q=\frac q{[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]}
                                  \in\mathbb Z_{\ge1}.
~~~

If $q\mid m$, then $t_q=1$. The sets of native binary values on the $q$ residue classes add directly, since $1,\ldots,\alpha^{q-1}$ are independent over $\mathbb Q(\alpha^q)$. Modular support on each class is no larger than native support. Thus

~~~math
                   S\le\ln Z_q\le S+n\epsilon(a)
~~~

by (5) on the full word.

If $q\nmid m$, then $t_q\ge2$. For $h=H(\alpha^q)$ the [native peak bounds (4)–(5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) give in any positive width a log support per position at least $h(1-Ce^{-c/h})$ for small $h$, and at least an absolute positive constant when $h$ is bounded away from zero. The latter follows by taking $r=1$ in the cited (4), since its first term is increasing in $h$. Uniformly over $h\ge2H$ this gives at least $(2-o(1))H$, by separating $h\le\sqrt H$ from larger $h$ and using the same increasing first term for the latter. Apply this to each residue class, which is a complete prefix at $\alpha^q$ up to a nonzero scalar. By (5),

~~~math
                   \ln Z_q\ge n((2-o(1))H-\epsilon(a))>5S/4 ,
~~~

since $H\ge H_n\ge5a/7$. This proves (2). In fact, whenever $t_qH$ is sufficiently small,

~~~math
  t_qH(1-Ce^{-c/(t_qH)})-\epsilon(a)
              \le n^{-1}\ln Z_q\le t_q(a+\epsilon(a)).                 \tag{6}
~~~

For the upper bound, any $e=q/t_q$ cyclically consecutive classes add directly at $\alpha$. After dividing by a common power of $\alpha$, their coefficient directions are $1,\ldots,\alpha^{e-1}$ up to factors in $\mathbb Q(\alpha^q)$, including across the wrap. Summing the upper bound $S+n\epsilon(a)$ for each of the $q$ groups counts each class $e$ times.

## Removing the common exponent factor at the same prime

Return to (1). Put $\beta=\alpha^m$. Then its minimal polynomial has exponent gcd one, degree $d/m$ and log measure $H$. The $m$ classes add directly at $\alpha$. Consequently the log support at $\beta$ in width $n$ is at most $S+n\epsilon(a)$, by splitting a width-$`n`$ word into consecutive blocks with the $m$ class lengths and using (5). In particular this upper bound holds at $y=x^m$. If $y$ had order $r<n$, the nonzero norm of $\beta^r-1$ would be divisible by $p$, but its log absolute value is at most

~~~math
                   (d/m)\ln2+rH=o(n)<\ln p .
~~~

Thus $y$ is eligible. The mask theorem at $y$ gives another unit $\beta'$ of degree below $n$ with log measure at most $(1+o(1))a'$. In particular $H_n\le(1+o(1))a'$, proving (3).

We check that the mask theorem at $y$ can use $\beta$ itself. Take the greatest-rank minimizing lattice at $\beta$ in width $n$ and threshold $\ln\sqrt2$, of cost $B_\beta$. The same binary comparison and peak asymptotic apply to the native word since multiplication by a unit is an automorphism. Hence

~~~math
                 B_\beta\le(1+o(1))n(a+\epsilon(a)).
~~~

This minimizer is nonzero and is contained in the modular minimizer at $y$ by [isometric inclusion](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The latter minimizer also consists of relations at $\beta'$ by the mask theorem. If $\beta$ and $\beta'$ had different minimal polynomials, all rows of the former minimizer would be multiples of their product. The echelon argument above would give cost at least $2nH_n$, since the threshold exceeds $2H_n$ and each occupied rank costs at least $2H_n$. This contradicts (1). Thus $\beta'$ is conjugate to $\beta$ and has exactly the same native word partitions. By (3) the wider assumption holds at $y$ and (2) there returns $1$.

The argument identifies an exponent factor from the original subset counts even if reduction merges some different algebraic values. It does not yet exclude subexponential growth on the word with that factor removed.
