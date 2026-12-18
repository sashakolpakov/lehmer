# The exact stride profile and its Abel sum in a prime cycle

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x$ of multiplicative order $r\ge n$ modulo $p$. Write $S_n(y)$ for the ordinary subset sums of $1,y,\ldots,y^{n-1}$ in the prime field. For each integer $q\ge1$ form the integer
~~~math
       K_q=|n^2 S_n(x^q)|
          =\#\left\{\sum_{i=0}^{n-1} c_i x^{qi}\bmod p:
                              c_i\in\{0,\ldots,n^2\}\right\}.
~~~
Here $n^2 S$ is the sum of $n^2$ copies of $S$, with repetitions allowed. The width stays at $n$. The power $x^q$ need not have order at least $n$.

**A two-count problem.** Prove that some fixed integer $q\ge2$ satisfies
~~~math
                      \boxed{K_q\le K_1^{\,q-1}}                       \tag{1}
~~~
at every eligible pair. This is equivalent to a uniform positive exponential rate for the **ordinary binary sums** $|S_n(x)|$. The immediate estimate from cutting a long word into $q$ blocks has exponent $q$. The question asks to save one whole copy.

In fact let $`H_*`$ be the infimum of log Mahler measures of nontorsion algebraic units and put $`B=(\ln2)/H_*`$ with $B=+\infty$ if $`H_*=0`$. We prove
~~~math
    \boxed{\displaystyle
       \sup_{p,x}\frac{\ln K_q}{\ln K_1}
       =\lim_{n\to\infty}\max_{\substack{2^{n-1}\lt p<2^n\\ \mathrm{ord}_p(x)\ge n}}
                            \frac{\ln K_q}{\ln K_1}
       =\min(q,B).}                                                    \tag{2}
~~~
The upper bound in (2) holds at **each odd prime**, and one choice of pair at each sufficiently large bit length approaches the bounds for every fixed $q$ simultaneously.

Thus for a specified $q$, (1) is equivalent to $`H_*\ge(\ln2)/(q-1)`$, including equality. A single violation certifies an algebraic unit of measure strictly between one and $2^{1/(q-1)}$. If $B$ is finite, the first integer $q$ at which the extremal ratio is strictly below $q$ is $\lfloor B\rfloor+1$, and the first $q$ giving (1) is $\lceil B\rceil+1$. The equivalence between $`H_*>0`$ and ordinary binary growth is recalled in the [Tauberian test and its bounds (7)](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#sharp-bounds-at-each-bit-length). We prove no uniform saving in (1) here.

## An exact lower bound for a finite sumset

Suppose $\Lambda$ is any lattice in $\mathbb R^N$, possibly of lower rank. Suppose every rank-$`j`$ sublattice has Euclidean covolume at least $t^j$, where $t>0$. Give the quotient by $\Lambda$ the measure induced by ordinary volume on a fundamental region. We claim that the ball of radius $tN^{3/2}/2$ projects to a set of measure at least $t^N$.

Induct on dimension, with dimension zero immediate. First suppose the lattice has full rank and the shortest nonzero dual vector has length at least $1/t$. Its covering radius is at most $tN^{3/2}/2$. Indeed in dimension $a$, Minkowski's first theorem on a cube gives
~~~math
        \lambda_1(D)\le\sqrt a(\det D)^{1/a},\qquad
        \lambda_1(D^*)\le\sqrt a(\det D)^{-1/a}
~~~
for a full lattice $D$. Thus the shortest primal vector has length at most $at$ when $`\lambda_1(D^*)\ge1/t`$. Project off that vector. The projection is a lattice since a shortest vector is primitive, and its dual is the intersection of the original dual with the perpendicular space. So the same assumption holds in the next dimension. At each step, after approximating the projected point, choose a lift and add a multiple of the shortest vector to make the residual in that direction at most $at/2$. The squared distance is at most $\sum_{a=1}^N(at/2)^2\le t^2N^3/4$. Thus the ball covers the quotient, whose measure is at least $t^N$.

In the other full-rank case take the direction of a nonzero dual vector of length less than $1/t$. Heights of lattice vectors along that unit direction are integer multiples of a number greater than $t$. For a lattice of lower rank take any direction perpendicular to its span. In either case, slices at distinct heights in $[-t/2,t/2)$ have disjoint images. Each slice contains a ball of radius at least $t(N-1)^{3/2}/2$, since $N^3-1\ge(N-1)^3$. Identifications within the slice use precisely the lattice in the perpendicular hyperplane. Every sublattice of this lattice satisfies the original bound. Integrating the inductive lower bound $t^{N-1}$ over the interval of length $t$ proves the claim. For a full lattice one may use a fundamental region formed by a height interval of one period and a fundamental region of the hyperplane lattice.

If $\Lambda\subseteq\mathbb Z^N$ and $M$ is a positive integer, the image of $[0,M+1)^N$ has measure exactly the number of distinct classes of $`\{0,\ldots,M\}^N`$ modulo $\Lambda$. Indeed its half-open unit cubes project identically or disjointly according to their integer corners. Translating the ball into that box proves
~~~math
      M+1>tN^{3/2}\quad\Longrightarrow\quad
           \#\big(\{0,\ldots,M\}^N\bmod\Lambda\big)\ge t^N .            \tag{3}
~~~
In fact the lower bound on the right of (3) can always be replaced by
~~~math
          \min_{M'\subseteq\Lambda} t^{N-\mathrm{rank}\, M'}\det M',     \tag{3a}
~~~
without a hypothesis on sublattice covolumes. Use $\det 0=1$. In the covering case the volume is $\det\Lambda$, at least the displayed minimum. In the slicing case multiply the corresponding minimum for the hyperplane lattice by $t$. Each candidate there gives a candidate here of exactly that multiplied value. Thus the same induction proves (3a). This argument needs no limit in the alphabet and incurs no error in the exponent.

## The upper bounds at every prime

Take $\Lambda$ to be the integer relations at $x$ in width $n$. By the [all-order determinant theorem](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-sharp-threshold-for-the-first-reading-alone), every rank-$`j`$ sublattice has covolume at least $`\exp(jH_*)`$. The theorem applies since the [degree-ten example](one-reversible-pair-for-the-exact-binary-growth-threshold.md) gives $`H_*<(\ln2)/3`$. At $`H_*=0`$ integrality suffices. Now $n\ge2$ and $`e^{H_*}<\sqrt2`$, so (3) gives
~~~math
                         \ln K_1\ge nH_* .                             \tag{4}
~~~
This is an exact finite version of a [growing-alphabet lower bound](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md) at the present width, extending the order range down to $n$.

Every output at stride $q$ is an output at stride one in width $qn$, by padding with zeros. Splitting the latter into $q$ consecutive blocks gives $K_q\le K_1^q$. Also $\ln K_q\le\ln p<n\ln2$. Together with (4) this proves the upper part of (2).

## Simultaneous sharpness

Take a fixed nontorsion unit $\alpha$ of degree $d$ and log measure $0<H<(\ln2)/3$. We can require that no quotient of distinct conjugates be torsion, without changing $H$. Indeed group conjugates according to whether their quotient is a root of unity, and replace each group by its product. The groups have the same size by Galois transitivity. Products of distinct groups have nontorsion quotient and form a single orbit. The sum of positive log moduli is unchanged. Use one of these products as $\alpha$, updating $d$. In particular for **every** $q\ge1$,
~~~math
                    \deg(\alpha^q)=d,\qquad H(\alpha^q)=qH .
~~~

For every sufficiently large bit length take a prime and a root $x$ of the minimal polynomial modulo $p$ with order at least $n$. Such pairs exist by [fixed-polynomial recovery](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial). Equivalently take a completely split prime in the dyadic interval by Chebotarev. For $1\le j<n$ the nonzero norm of $\alpha^j-1$ has log magnitude at most $d\ln2+jH<\ln p$ for large $n$, excluding smaller orders.

We claim that on these same pairs, for every fixed $q$,
~~~math
                  \frac{\ln K_q}n\longrightarrow \min(qH,\ln2).        \tag{5}
~~~
For the upper bound, distinct values in the number field have vectors of conjugates at sup distance at least one, since a nonzero difference has nonzero integral norm. Each coordinate at $\alpha_i$ has modulus at most $n^3\max(1,|\alpha_i|)^{qn}$ for digits through $n^2$. Cover these disks and real intervals by boxes of diameter below one in each coordinate, counting one disk per complex pair. The product of the box counts is at most $\exp(nqH+O_d(\ln n))$. Reduction cannot increase the count. Also $K_q\le p$.

For the lower bound let
~~~math
        w=\min\left(n,\left\lfloor
                    \frac{\ln p-(3d+1)\ln n}{qH}\right\rfloor\right).
~~~
In this prefix reduction preserves every equality test. Indeed a difference polynomial $Z$ has coefficient sum in absolute values at most $n^3$. If $Z(\alpha^q)\ne0$, its norm has log magnitude at most $3d\ln n+wqH<\ln p$, so $Z(x^q)$ cannot vanish.

For the lattice of integer relations at $\alpha^q$ in width $w$, every rank-$`j`$ sublattice has covolume at least $\exp(jqH)$. To see this, take a basis in increasing order of distinct top nonzero positions by integer row operations. Orthogonalization against earlier rows preserves the nonzero integral leading coefficient. Each residual is a real polynomial divisible by the minimal polynomial of $\alpha^q$, so its coefficient norm is at least $e^{qH}$ by Jensen and Parseval. Multiply the norms. Apply (3) with $M=n^2$, $N=w$, $t=e^{qH}$, which is fixed as $n$ grows. This gives $\ln K_q\ge wqH$ and proves (5).

Divide by (5) at $q=1$ and send $H$ to $`H_*`$ to obtain (2). For simultaneous attainment take successively closer units and, for the $j$-th choice, a bit-length threshold beyond which the first $j$ ratios are within $1/j$ of their limits for that unit. Taking these thresholds strictly increasing and using the latest available choice gives the asserted sequence.

## One Abel value and the location of the first drop

For $0<z<1$ put
~~~math
    F_{p,x}(z)=(1-z)^2\sum_{q\ge1}z^{q-1}\frac{\ln K_q}{\ln K_1}
       =\frac{(1-z)^2\sum_{q=1}^r z^{q-1}\ln K_q}
                      {(1-z^r)\ln K_1}.
~~~
The second expression is finite by periodicity. Define $F(z)=\sup_{p,x} F_{p,x}(z)$. By simultaneous sharpness and the summable majorant $qz^{q-1}$, the maximum at bit length $n$ converges to $F(z)$ and
~~~math
   F(z)=(1-z)^2\sum_{q\ge1}\min(q,B)z^{q-1}
     =\begin{cases}
          1,& B=+\infty,
          \\ 1-z^m\big(1-\theta(1-z)\big),&
                     B=m+\theta,\quad m=\lfloor B\rfloor,\quad 0\le\theta<1 .
       \end{cases}                                                      \tag{6}
~~~
For the last equality take first differences of the coefficients. They are one up to $m$, then $\theta$, then zero.

At the single point $z=1/2$ the unknown is whether
~~~math
         \inf_{p,x}\left(1-
           \frac{\sum_{q=1}^r 2^{r-q}\ln K_q}
                         {2(2^r-1)\ln K_1}\right)>0 .                  \tag{7}
~~~
Each bracket is positive since $K_q\le p$ while $K_1^q$ grows without bound. A positive infimum would determine the location of the drop. In fact if the infimum is $D>0$, then $2^{-m-1}<D\le2^{-m}$ and $\theta=2(1-2^mD)$. This recovers $B$ and hence $`H_*`$.

The order of limits matters. For every fixed pair, $F_{p,x}(z)\to0$ as $z\uparrow1$ by periodicity. In the other order, (6) shows that $\lim_{z\uparrow1}F(z)$ is zero exactly when the ordinary exponential bound holds, and otherwise is one. A uniform gap in (7), or equivalently a single stride satisfying (1) at every prime, is still open.

## A quantitative saving before the open threshold

There is a positive saving in the block bound that grows with the number of missing independent relations. Take $q\ge32$. If $K_1^{q-1}\ge p$ then (1) already holds. In the remaining case set
~~~math
         g=\frac{\ln K_1}{n}<\frac{\ln p}{n(q-1)},\qquad
         u=\tfrac12\ln n .
~~~
For the relations at $x$ take $k$ to be the codimension of a greatest-rank lattice attaining (3a) at $t=\sqrt n$. We prove
~~~math
       \boxed{\displaystyle
         \ln\frac{K_1^q}{K_q}\ge(q-9)k(u-g)
                            \ge\tfrac13(q-9)k\ln n .}                 \tag{8}
~~~
In particular (1) holds whenever $(q-9)k(u-g)\ge\ln K_1$. A violation requires a nontorsion unit $\alpha$ reducing to $x$ with
~~~math
 \begin{gathered}
  d=\deg\alpha\le k,\qquad k\ln n<\frac{3ng}{q-9},\qquad
               \deg(\alpha^q)=d,
       \\ \left(1-\frac1{q-9}\right)g\lt H(\alpha)\le g .
 \end{gathered}                                                       \tag{9}
~~~
For every $1\le s<q$ the *entire partition* of the digit words at $x^s$ then equals the partition at $\alpha^s$, including all multiplicities.

### Extracting a common factor

We have $n\ge q$ since $K_1\ge2$ and $K_1^{q-1}<p<2^n$. Write $C$ for the log of (3a). Thus $ku\le C\le ng$ by (3a), so $k<n$. In fact $k>0$ since a full-rank relation lattice costs at least $\ln p$. The following argument uses the [padding and consecutive-width properties](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md). At each width $n$ through $n+k$ the corresponding minimum log cost is at most $C+ku\le2ng<\ln p$ by padding. Hence each minimizing lattice is saturated in the ambient integer coordinates. Its index in its saturation divides $p$ by primitivity inside the modular kernel, and its determinant is less than $p$.

The greatest-rank minimizer contains both paddings of the preceding one, so its rank grows by at least one. All codimensions are positive, so there are two adjacent equal codimensions. At the smaller width the [consecutive shifts lemma](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) identifies the minimizing span with multiples of a primitive integer polynomial of degree at most $k$. By saturation the polynomial vanishes at $x$. Choose an irreducible factor $P$ vanishing there. Every row of the original minimizer is divisible by $P$.

The orthogonalization argument for (5), using Gauss's lemma if $P$ is not yet known to be monic, gives
~~~math
           ng\ge C\ge ku+(n-k)H,\qquad H=\ln M(P).
~~~
Since $u>g$, this implies $H\le g$, so both end coefficients have absolute value one. The factor cannot be cyclotomic. Its order would be at least $n$ by reduction, and the [complex cycle inequality (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would force $C\ge n(\ln2)/3$. Take $\alpha$ to be a root of $P$. We have
~~~math
                      n(g-H)\ge k(u-H)\ge k(u-g).                      \tag{10}
~~~

### Counting the powered word

For $s\ge1$ put $e_s=d/\deg(\alpha^s)$, so $H(\alpha^s)=sH/e_s$. The packing proof of (5) gives
~~~math
         \ln K_s\le\frac{nsH}{e_s}+\frac{d}{e_s}\ln(1+2n^3)
                    \le\frac{nsH+9k(u-g)}{e_s}.                       \tag{11}
~~~
Indeed in the product of real intervals and complex disks use disjoint open balls of radius $1/2$ in the maximum of the archimedean absolute values. Enlarging each original radius by $1/2$ gives the first bound by volumes. The second uses $n\ge32$, $g<(\ln2)/31$ and $\ln(1+2n^3)\le4\ln n\le9(u-g)$.

At $s=q$, (10)–(11) give
~~~math
            \ln K_q\le \frac{qng-(q-9)n(g-H)}{e_q}.
~~~
This proves (8). A violation of (1) requires $e_q=1$ since $q/2\le q-1$. It also requires $(q-9)(g-H)<g$, giving (9).

Finally for $1\le s\le q-1$,
~~~math
          nsH+3d\ln n\le(q-1)nH+9k(u-g)
                         \le(q-1)ng<\ln p .
~~~
The nonzero norm test in (5) therefore transfers the full partition at every earlier stride. This last conclusion uses only $K_1^{q-1}<p$. The unresolved case of (1) has both low codimension relative to $\ln K_1/\ln n$ and no degree loss at the tested power.

## Returning to ordinary binary sums

Now use only $Y_q=|S_n(x^q)|$, so every digit is zero or one. Write
~~~math
          f(z)=(1-z)^2\sum_{q\ge1} z^{q-1}
                             \frac{\ln Y_q}{\ln Y_1} .
~~~
Again $Y_q\le Y_1^q$. At every fixed $0<z<1$,
~~~math
        H_*=0\quad\Longleftrightarrow\quad
                          \sup_{p,x} f(z)=1.                           \tag{12}
~~~
Also $`H_*>0`$ if and only if some fixed $q\ge2$ satisfies $Y_q\le Y_1^{q-1}$ at every eligible pair. These two assertions require no added copies of the ordinary support.

Integrating the deficit over $z$ detects the size of the gap up to absolute factors. The weight is explicit, and $n$ terms suffice. Put
~~~math
       D_n(p,x)=1-\sum_{q=1}^n
               \frac{2\ln Y_q}{q(q+1)(q+2)\ln Y_1}.
~~~
Let $H_j$ denote the least positive log measure of a unit of degree at most $j$, and let $m_n=\lfloor n/(\ln n)^{10}\rfloor$. For every sufficiently large bit length,
~~~math
       \boxed{\displaystyle
            H_{n-1}\ll\min_{p,x\ \mathrm{at}\ n}D_n(p,x)
                      \ll H_{m_n}.}                                   \tag{13}
~~~
In particular the lower and upper limits of the minimum are both comparable to $`H_*`$, including the case of zero. This is a finite weighted sum of ordinary log counts.

To prove the lower bound let $a=(\ln Y_1)/n$ and $B_0=(\ln p)/\ln Y_1\ge1$. Termwise integration, justified by nonnegativity, gives
~~~math
   \int_0^1(1-f(z))\,dz
      =\sum_{q\ge1}\frac{2}{(q+1)(q+2)}
                       \left(1-\frac{\ln Y_q}{q\ln Y_1}\right).
~~~
The weights sum to one by telescoping. Replacing the parentheses by one for $q>n$ gives $D_n(p,x)$ and costs at most $2/(n+2)$. At $q\ge\lceil2B_0\rceil$ the parentheses are at least $1/2$. Thus
~~~math
      D_n(p,x)\ge\frac1{\lceil2B_0\rceil+1}
                \ge\frac{a}{4\ln2}\gg H_{n-1},
~~~
using the [ordinary estimate (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and $H_{n-1}<(\ln2)/3$ for large $n$. If $`H_*>0`$ then $B_0$ is uniformly bounded, including the finitely many smaller primes. This proves the required binary saving for any integer $q\ge1+\sup B_0$, and its single term bounds $f(z)$ strictly below one uniformly at fixed $z$.

For the upper bound take $H=H_{m_n}$ and a unit attaining it with no torsion quotient of distinct conjugates, as in (5). By [moving-degree recovery](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial) there is an eligible pair at bit length $n$ with this reduction. For a sufficiently small absolute $c_0>0$ the norm test transfers all ordinary words simultaneously for $qH\le c_0$, because $d\ln n+nqH<\ln p$. The [native peak bound (5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at multiplicity one, followed by the packing bound at the original multiplier, gives
~~~math
      \frac{\ln Y_q}{n}\ge qH(1-Ce^{-c/(qH)}),
         \qquad \frac{\ln Y_1}n\le H+O((\ln n)^{-9}).
~~~
Thus the parentheses in the integral are at most
~~~math
              C e^{-c/(qH)}+O((\ln n)^{-9}/H)
                       \qquad(qH\le c_0).
~~~
The second term is $O(H)$ by the [degree bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing). For the first use $e^{-c/(qH)}\ll(qH)^2$. After multiplication by the weights the sum in this range is $O(H)$, as is the tail with $qH>c_0$. This proves (13).

If $`H_*=0`$, the same pairs satisfy $\ln Y_q/\ln Y_1\to q$ for every fixed $q$ simultaneously. This rules out the proposed saving for each fixed $q$ and gives (12) by the summable majorant. It also illustrates the remaining difficulty. Positivity of each finite weighted deficit follows even from its omitted tail. A positive lower bound independent of bit length is unproved.
