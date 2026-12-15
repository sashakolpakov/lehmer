# A degree cutoff from conjugates of small local degree

Let $P$ be a monic irreducible noncyclotomic reciprocal integer polynomial of even degree $d\ge8$. Write $R_k(P)$ for the ratio of the Gram determinants of the first $k$ and $k-1$ coefficient shifts. The following fixed margin holds at every shift index $k\ge1$.

~~~math
 \#\{\alpha\in\mathbb Q_2:P(\alpha)=0\}\ge d/2
 \qquad\Longrightarrow\qquad R_k(P)>36/25.
~~~

The discriminant argument cuts off all degrees from ten onwards. Only degree eight needs the published census for this argument. On the original admissible list there is a stronger conclusion requiring no census. Already $`h\ge\sqrt d\,(\ln d)^{1/4}`$ dyadic rational roots suffice in every degree. The degree generating function counting exceptions to this margin under that condition is zero.

## The dyadic cutoff

Write $`D=|\mathop{\mathrm{disc}}P|`$ and $M=\prod_{P(\alpha)=0}\max(1,|\alpha|)$ using the complex roots. Hadamard's inequality on the rows of the Vandermonde matrix gives

~~~math
                     D\le d^d M^{2d-2}.
~~~

This is the discriminant in the coefficient of the highest-order pole of the rational Gram series $G_P(z)=\sum_{k\ge0}\Delta_k(P)z^k$. That coefficient has absolute value $d!/D$ at $z=1$. The determinant bound $R_k(P)\ge M^2$ thus turns a sufficiently large divisor of this specific denominator $D$ into a uniform lower bound at every index. [Laurent coefficient and normalization](what-the-pole-at-one-and-the-ratio-poles-of-a-gram-series-determine.md#two-pole-orders-with-exact-coefficients) · [Gram bounds](what-is-finite-in-the-determinant-gap.md)

Let $h$ be the number of roots in $\mathbb Q_2$. They are distinct odd dyadic units, and all other roots are integral at two. Each ordered pair of distinct rational roots contributes one to $v_2(D)$ at every level $j\ge1$ for which the two entries agree modulo $2^j$. At level one this contributes $h(h-1)$. The two possible residue classes at level two contribute at least $h^2/2-h$ by Cauchy–Schwarz. If $h\ge d/2$, this gives $v_2(D)\ge 3d^2/8-d$. For $d\ge16$,

~~~math
       (3d/8-1)\ln2>\ln d+2\ln(6/5).
~~~

Indeed the difference increases there, and at $d=16$ the comparison is $2^5\cdot5^2>16\cdot6^2$. Thus $M>6/5$ throughout this tail.

The roots in $\mathbb Q_2$ occur in distinct inverse pairs. An odd unit and its inverse agree modulo eight because every odd square is one modulo eight. At $d=10,12$ select three inverse pairs. The six roots all coincide modulo two, give even class sizes modulo four, and contain three pairs coinciding modulo eight. The ordered contributions at the three levels are at least $30,14,6$, respectively. At $d=14$ there are at least eight rational roots, which contribute at least $56+24=80$ through level two. The exact checks are

~~~math
    2^{50}5^{22}>12^{12}6^{22},\qquad
    2^{80}5^{26}>14^{14}6^{26}.
~~~

The first comparison also covers degree ten by monotonicity of $d^d(6/5)^{2d-2}$. Finally the exhaustive measure census gives $M>6/5$ in degree eight for primitive irreducibles. On the original list primitivity follows from the exclusion of torsion quotients. Even an imprimitive irreducible octic $Q(X^j)$ would have $\deg Q\le4$ and $M(Q)=M(P)$, and those degrees also have no nontorsion entry through $6/5$. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Exact low-degree comparison](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

## A sparse threshold and higher local degrees

For arbitrary $h$ the complete dyadic congruence count gives

~~~math
 v_2(D)\ge 2h(h-1)-2\sum_{i=0}^{h-1}s_2(i),
~~~

where $s_2(i)$ counts the ones in the binary expansion of $i$. At every level balancing the residue class sizes minimizes the number of equal pairs. The first $h$ positive odd integers attain this minimum simultaneously at every level. The valuation of their squared Vandermonde product is $h(h-1)+2\sum_{i=0}^{h-1}v_2(i!)$, which gives the formula. In particular if a sequence of degrees tends to infinity and

~~~math
           \liminf\frac{h}{\sqrt{d\ln d}} > \frac{1}{\sqrt{2\ln2}},
~~~

then $\ln M\to\infty$. Indeed the lower estimate is $(2-o(1))h^2\ln2$ for $\ln D$, while the archimedean upper estimate is $d\ln d+(2d-2)\ln M$. The finite sum of binary digit counts gives an exact test at the borderline.

At any prime $p$ let $h_L$ be the total degree of the irreducible factors of $P$ over $\mathbb Q_p$ whose degrees are at most $L$. Put $Q_L=\sum_{j=1}^L(p^j-1)$. The following estimate allows each root to belong to a different extension:

~~~math
 (2d-2)\ln M \ \ge
   \ \frac{\ln p}{L^2}\left(\frac{h_L^2}{Q_L}-h_L\right)-d\ln d.
~~~

The $h_L$ roots reduce to at most $Q_L$ possible nonzero residue elements, because each belongs to some $\mathbb F_{p^j}$ for $j\le L$. There are at least $h_L^2/Q_L-h_L$ ordered pairs of distinct roots in the same residue class. Each difference then has valuation at least $1/L^2$ with $v_p(p)=1$, since the compositum of the two local fields has degree at most $L^2$. All other differences are integral. Summing these inequalities and applying the discriminant upper bound proves the estimate.

For fixed $p$, $\eta>0$ and $0<\delta<1$, this forces $\ln M\to\infty$ when $h_L\ge\eta d$ and $L\le(1-\delta)\log_p d$. Indeed $Q_L\le p^{L+1}/(p-1)$, so the positive quadratic term grows at least as a constant times $d^{1+\delta}/(\ln d)^2$. The displayed elementary bounds give an effective last degree at any fixed measure threshold for this class.

## A smaller threshold from the poles of the powered polynomials

Now assume no two distinct roots have a root-of-unity quotient, as on the original determinant list. For **every fixed prime $p$ and fixed $L\ge1$**, the sparse threshold improves to

~~~math
   \liminf_{d\to\infty}\frac{h_L}{\sqrt{d\ln d/\ln\ln d}}>1
       \qquad\Longrightarrow\qquad \ln M\to\infty.
~~~

Let $B$ be the least common multiple of $p^f-1$ for $1\le f\le L$ and let $s=\lceil\log_p L\rceil$. For $m\ge0$, put $k=Bp^{s+m}$. One has the finite bound

~~~math
 \left(m+\frac1{p-1}\right)h_L(h_L-1)\ln p
       \le d\ln d+(2d-2)k\ln M.
~~~

Indeed for each selected root $\alpha$, reduction and the local ramification index give $v_p(\alpha^B-1)\ge1/L$. The binomial theorem implies that raising a unit to the $`p`$th power sends its distance valuation $u$ from one to at least $\min(pu,u+1)$. Starting at $1/L$, within $s$ such steps this reaches $1/(p-1)$, since it multiplies by $p$ until reaching that threshold. Thereafter every step adds at least one. Each of the $h_L$ powered roots therefore satisfies $v_p(\alpha^k-1)\ge m+1/(p-1)$. The same lower bound applies to differences of any two of them. The polynomial of all the powered roots is a monic squarefree integer polynomial of the original degree by the torsion-quotient hypothesis. Its measure is $M^k$. Applying the discriminant bound to it proves the finite inequality. [Computing discriminants after powering](a-degree-cutoff-from-the-discriminant-of-the-thirty-first-powers.md)

If $h_L\ge c\sqrt{d\ln d/\ln\ln d}$ for a fixed $c>1$, choose $c^{-2}<\theta<1$ and $m=\lfloor\theta\ln\ln d/\ln p\rfloor$. Then $k\le Bp^s(\ln d)^\theta$, while the left side of the finite bound is at least $(c^2\theta-o(1))d\ln d$. Consequently $\ln M$ grows at least as a positive constant times $(\ln d)^{1-\theta}$.

## Combining several powers in one discriminant

Suppose $v_p(\alpha^b-1)\ge v>0$ for each of $h$ roots of $P$, for fixed $p,b,v$. Then

~~~math
 \liminf_{d\to\infty}\frac{h}{\sqrt d\,(\ln d)^{1/4}}\ge c>0
 \quad\Longrightarrow\quad
 \liminf_{d\to\infty}\ln M\ge\frac{c^4(v\ln p)^2}{4b}.
~~~

For the local factors of degrees at most $L$ one can take $b=B$, $v=1/L$ and $h=h_L$. For rational dyadic roots take $b=2$, $v=3$. Both parameters stay fixed as the degree varies.

For any $t\ge1$ form the product of the polynomials of the powers $\alpha^{bi}$ for $1\le i\le t$, using all conjugates at each $i$. Each factor is irreducible of degree $d$ by the torsion-quotient condition. Factors at different $i$ have different measures $M^{bi}$ since $M>1$. The product is therefore squarefree of degree $dt$, with measure $M^{bt(t+1)/2}$. All $th$ selected roots have distance valuation at least $v$ from one, including across different factors. Their ordered differences give the finite discriminant inequality

~~~math
     (v\ln p)th(th-1)\le dt\ln(dt)+(dt-1)bt(t+1)\ln M.
~~~

Write $a=v\ln p$. With $t\sim u\sqrt{\ln d}$ for fixed $u>0$, divide the resulting lower bound for $\ln M$ by its leading factors. It gives $\liminf\ln M\ge (ac^2u-1)/(bu^2)$. Indeed $h(th-1)$ is increasing in $h$, so the lower bound may be evaluated at $`(c-o(1))\sqrt d\,(\ln d)^{1/4}`$ even if the true count is much higher. Taking $u=2/(ac^2)$ proves the displayed claim. In particular every sequence with $\ln M\to0$ must have $`h_L=o(\sqrt d\,(\ln d)^{1/4})`$ for every fixed $p,L$.

For the all-degree dyadic result take $`h\ge\sqrt d\,(\ln d)^{1/4}`$, $a=3\ln2$, $b=2$. Suppose $\ln M\le H_0=\ln(6/5)$. Put $w=\sqrt{\ln d}$, $t=\lceil2w\rceil$. By monotonicity in $h$, the finite inequality gives

~~~math
 a w\le \frac{w^2}{t}+\frac{\ln t}{t}+2(t+1)H_0
             +\frac{a}{t}\sqrt{\frac{w}{d}}.
~~~

For $d\ge16$ we have $t\ge4$, $w>1.65$ and $\sqrt{w/d}<1/3$ since $w/d$ decreases in this range. Also $\ln t/t\le1/e<3/8$. The inequality would give

~~~math
      (a-1/2-4H_0)w\le 3/8+4H_0+a/12 .
~~~

The left side exceeds $1.38$ and the right side is below $1.29$, using $0.69<\ln2<0.70$ and $H_0<0.183$. The four smaller even degrees have the respective lower counts $4,4,6,6$ since the rational roots occur in inverse pairs. In each case $t=2$ already closes the comparison by integer arithmetic.

~~~python
for degree, roots in ((8, 4), (10, 4), (12, 6), (14, 6)):
    total = 2 * degree
    valuation = 3 * (2 * roots) * (2 * roots - 1)
    exponent = 12 * (total - 1)
    assert 2**valuation * 5**exponent > total**total * 6**exponent
~~~

This proves $M>6/5$ under the stated sparse dyadic condition in every admissible degree. An unconditional bound forcing enough local conjugates at a suitable prime to exhaust the full degree tail remains open. For local energy methods under splitting conditions see [Fili and Petsche](https://arxiv.org/abs/1306.3544).

## The square-root threshold at several primes

Let $h_p$ count the roots in $\mathbb Q_p$, let $c,\kappa>0$ be fixed and put $X=\exp(\kappa\sqrt{\ln d})$. Suppose $h_p\ge c\sqrt d$ for every prime $p\le X$. Then

~~~math
                    \liminf_{d\to\infty}\ln M\ge c^4\kappa^2/4
~~~

on the original admissible list subject to this condition. In the same product discriminant use the unmodified powers $1,\ldots,t$. At every prime $p$ the $th_p$ rational units occupy at most $p-1$ classes, giving at least $(th_p)^2/(p-1)-th_p$ to its valuation. Uniformly for $p\le X$ the subtracted term is at most $X/(tc\sqrt d)=o(1)$ times the quadratic term. Contributions at distinct primes add to the logarithm of the discriminant. Thus, using $\sum_{p\le X}(\ln p)/(p-1)\sim\ln X$, we obtain

~~~math
 (1-o(1))t^2c^2 d\kappa\sqrt{\ln d}
 \le dt\ln(dt)+(dt-1)t(t+1)\ln M .
~~~

Take $t\sim 2\sqrt{\ln d}/(c^2\kappa)$ to get the claimed bound. The prime sum follows by partial summation from the prime number theorem. More generally only the indicated logarithmic weight of the selected primes enters the proof. This removes the factor $(\ln d)^{1/4}$ from the required count at each prime when enough primes contribute.

## How much can finitely many prescribed primes cover?

Fix a finite nonempty set of primes with product $q$. In every sufficiently large even degree $2n$ there is an admissible Salem polynomial irreducible over every one of these local fields. Thus the number of local roots of degree less than $2n$ can be zero simultaneously. The examples have measure greater than two.

For each prescribed prime $p$, a generator of the subgroup of order $p^n+1$ in the multiplicative group of the field of size $p^{2n}$ has degree $2n$. Every proper divisor of $2n$ is at most $n$, and $p^j-1<p^n+1$ for $j\le n$. Its monic minimal polynomial is reciprocal with constant term one since the $p^n$ power sends the generator to its inverse. Use the Chinese remainder theorem to lift the interior coefficients of all the prescribed polynomials to a reciprocal coefficient list between zero and $q-1$. Denote by $E$ the polynomial with these interior coefficients and zero coefficients at both endpoints. Set

~~~math
 P(X)=X^{2n}+1-4nq(X+X^3+\cdots+X^{2n-1})+E(X).
~~~

It has the required reductions and is irreducible over each local field and over the rationals. Its coefficient magnitudes are at most $4nq+q$, within the admissible bound for all sufficiently large $n$.

After multiplication by $e^{-in\theta}$, the odd-power sum on the unit circle equals $\sin(n\theta)/\sin\theta$. At the $n$ angles $(2j+1)\pi/(2n)$, $0\le j<n$, it alternates sign with absolute value at least one. Here the two endpoints cancel, and the centered error has absolute value at most $(2n-1)(q-1)$. The centered polynomial is real, so it has at least $n-1$ distinct zeros on the upper open semicircle and their conjugates below. Moreover $P(2)<0$ since the highest odd power alone contributes $`-4nq\,2^{2n-1}`$ and $`E(2)<q\,2^{2n}`$. A real root above two and its reciprocal account for the remaining two roots. The exterior root is unique. A torsion quotient of distinct conjugates would yield two exterior conjugates of the same modulus after sending its numerator to that root. This verifies admissibility. For comparison the degree-ten Lehmer polynomial has measure below $6/5$ and reduces to two irreducibles of degree five at two. Local splitting at that prime already fails to detect this individual small measure.
