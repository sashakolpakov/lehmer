# A window for the transition in growing collision moments

## The window

Write $C(I)$ for the collision probability of two independent fair binary readings on $I$ and

~~~math
     G(z,k)=\sum_{I\subseteq[0,n)} z^{|I|}C(I)^k,\qquad
     P(w)=\frac1n\ln G(e^w-1,k).
~~~

Thus there are $k$ independent pairs on the same set of sites. Suppose the binary equality partition of the whole list agrees with that of $n$ distinct powers of a nontorsion algebraic unit $\beta$ of log Mahler measure $H$. Put $h$ equal to the log count for the whole list divided by $n$.

Take integers $k\to\infty$, $`0<kH\le1`$, and an integer $q$ with

~~~math
    [\mathbb Q(\beta):\mathbb Q(\beta^q)]=1,\qquad
    c_0\ln k\le B=qH\le c_1\ln k,\qquad 0\lt c_0\lt c_1<1/2 .
~~~

**Theorem.** For some $\gamma>0$ depending only on $`c_0,c_1`$, put $\delta=\exp(-k^\gamma)$. Uniformly for $`0<z\le3kH`$ with $w=\ln(1+z)$,

~~~math
 \boxed{\begin{aligned}
     P(w)&\ge\max\{\ln(1+z2^{-k}),w-kh\},
     \\ P(w)&\le \frac1q\ln\left(1+(1+\delta)
               \left(qz2^{-k}+\exp(q(w-kH))\right)\right).
 \end{aligned}}                                                       \tag{1}
~~~

The proof uses the [mixed moment bound (3)](../2026-12-22/high-moments-of-rows-at-the-binary-collision-transition.md#comparing-unequal-fourier-moments) for a single character. The [earlier relative bound](a-relative-error-for-growing-collision-moments-on-one-set.md#a-generating-function-at-a-growing-power) does not require the degree assumption. Here the upper bound applies even at $w=kH$ and includes arbitrarily small $kH$. The factor $q$ can be much larger than any fixed power of $k$.

When $`qk|H-h|=o(1)`$, for each bounded real $u$ we get, uniformly on compact intervals,

~~~math
      \boxed{\displaystyle
     u_+-o(1)\le qP(kh+u/q)\le\ln(1+e^u)+o(1).}                      \tag{2}
~~~

Thus the width in $w$ needed to interpolate between the two linear bounds is at most order $H/\ln k$, or a relative width of order $1/(k\ln k)$. This is an upper bound on the width. The two bounds in (2) do not determine the limiting curve inside it.

## The comparison for independent pairs

Lift the binary partition before taking moments and let $`\chi_1,\ldots,\chi_k`$ be independent Haar characters of the additive group $\mathbb Z[\beta]$. For the $n$ distinct powers $`y_i`$ put

~~~math
       Y_i=\prod_{a=1}^k\frac{1+\Re\chi_a(y_i)}2 .
~~~

Fourier inversion gives $`G(z,k)=\mathbb E\prod_i(1+zY_i)`$. Split sites by their exponents modulo $q$ and use Hölder with exponent $q$, including empty classes. Within each class the powers are a common multiple of powers of $\beta^q$. By the [echelon and Jensen estimate (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) their relation lattice in every subset has each rank-$`j`$ subdeterminant at least $e^{Bj}$, since the degree is preserved.

Expand $`(1+zY_i)^q`$ inside each class. At each site having positive moment order $`l_i`$, one character contributes a cosine square to that power. By the mixed bound cited above, each character costs at most $`\prod_i M_B(l_i)`$ on those sites. The $k$ characters are independent. Multiplying over classes and taking the $q$-th root yields

~~~math
       G(z,k)\le
          \left(1+\sum_{l=1}^q\binom ql z^l M_B(l)^k\right)^{n/q}.    \tag{3}
~~~

Use the estimates for $`M_B`$ in [the row calculation](../2026-12-22/high-moments-of-rows-at-the-binary-collision-transition.md#bounding-the-row-polynomial), now with $qz\le3kB$. The splitting points depend on $k$ and $B$ alone. Set $`J_0=\lfloor e^B\rfloor`$ and $`J_1=\lceil k\sqrt{\ln k}\rceil`$.

* For $`1\le l\le J_0`$ one has $`M_B(l)\le4^{-l}\binom{2l}l\exp(O(\exp(-c e^B)))`$. The first term contributes at most $qz2^{-k}(1+O(k\exp(-c e^B)))$. The rest contribute at most $qz(3/8)^k\exp(o(k))$, by $\binom ql z^l\le(qz)^l/l!$ and $`J_0\ln(kB)=o(k)`$.
* For $`J_0<l<J_1`$ use $`M_B(l)\ll e^{-B/2}`$. The total of the binomial weights in this range is at most $qz\exp(o(kB))$. Indeed $(qz)^l/l!\le qz(3kB)^{l-1}/(l-1)!$ and $`J_1\ln(3e kB/J_1)=o(kB)`$. This part contributes $qz\exp(-\Omega(kB))$ at most.
* For $`l\ge J_1`$ one has $`M_B(l)\le e^{-B}\exp(O(\exp(-c J_1 e^{-2B})))`$. Use $`J_1 e^{-2B}\ge k^{1-2c_1}\sqrt{\ln k}`$ and sum all the binomial weights to get at most $`\exp(qw-kB)(1+O(k\exp(-c J_1 e^{-2B})))`$.

Taking $`0<\gamma<\min(c_0,1-2c_1)`$ proves the upper bound. The lower bounds follow respectively from identical pairs and Cauchy–Schwarz on the full binary support. Since $qz2^{-k}=O(kB2^{-k})$, (2) follows by substitution.

## An available prime at every retained stride

Suppose uniform exponential growth fails. At any minimizing input $(p,x)$ in the [retained bands](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride) write $s$ for the minimum log count divided by $n$, $W=\tfrac12\ln(1/s)$, $T=\sqrt W\ln W$. Take any retained $r$ there, and use the first $n$ powers of $x^r$. The [lifting argument (6)–(8)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted) gives a unit $\alpha$ reducing to $x$ such that $\beta=\alpha^r$ gives the same binary partition as $x^r$. By the [band degree estimate (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) and embedding boxes, with $f=\deg\beta$,

~~~math
       r\le 2/\sqrt s,\quad
       \sqrt s\,e^{-T/4}\ll H\le h\le 2\sqrt s,\qquad
       0\le n(h-H)\le f\ln(4n)\ll n s^{13/12}.                       \tag{4}
~~~

For each $k\to\infty$ with $kH\le1$ we can choose a prime $q$ satisfying the degree and size hypotheses of (1) with fixed absolute $`c_0,c_1`$. In fact at most $`3\log_2 r`$ primes $q>r$ can lower the degree of $\beta$.

To verify this, put $`e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]`$. The same lifting argument gives the hypotheses for the [abelian group of the power subfields](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged) at $\alpha$. Thus there is an abelian group $G$ of automorphisms of $\mathbb Q(\alpha)$ such that the subgroup $`G_j`$ fixing $\alpha^j$ has order $`e_j\mid j`$. A subgroup $V$ is contained in $`G_j`$ exactly when its period $`b_V`$, the lcm of the orders of $\sigma(\alpha)/\alpha$ for $\sigma\in V$, divides $j$. For a prime $q>r$ and $q>2$, (8) there excludes $`q\mid e_{rq}`$, since a prime larger than $q$ would then divide $rq$. Thus $`e_{rq}\mid r`$. If $`G_{rq}`$ strictly contains $`G_r`$, it has a cyclic subgroup $V$ of prime-power order not contained in $`G_r`$. This follows by decomposing an element outside $`G_r`$ into its primary components. Its order divides $r$, and $`b_V\mid rq`$ but $`b_V\nmid r`$, which singles out at most one such prime $q$ per subgroup. There are [at most three cyclic subgroups of each prime-power order](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#one-prime-preserving-almost-every-index). Summing over the prime powers dividing $r$ proves the assertion for the retained strides, which have $r>2$.

Take $`c_1=1/4`$ and $`c_0>0`$ sufficiently small. By the elementary prime counts in the last reference the interval $`[c_0\ln k/H,c_1\ln k/H]`$ contains $\gg (\ln k/H)/\ln(\ln k/H)$ primes. Since $rH\le4$, all are above $r$ eventually, and their number exceeds $`3\log_2 r`$. Any remaining prime after these exclusions works. Moreover, uniformly for the choices above,

~~~math
       q k f\ln(4n)/n\ll H^{-2}\ln(1/H)s^{13/12}=o(1).
~~~

Thus $`qk|H-h|=o(1)`$ as required for (2).

## Counting with an error below the budget

For the same retained inputs, let $d$ be a log budget and $m=d/h$. Take integer $b$ and assume

~~~math
         0\lt d\le nh,\qquad b\le m/2,\qquad
         R=b/d\longrightarrow\infty .
~~~

Let $`N_b(d)`$ count $b$-sets with $U(I)\le d$, where $U$ is any statistic between $-\ln C(I)$ and the log number of binary sums on $I$. Then

~~~math
          \boxed{\displaystyle
           N_b(d)\le\binom{\lfloor m\rfloor}{b}
                     \exp\left(O\left(\frac{nh}{\ln R}\right)\right).} \tag{5}
~~~

Whenever $d\ln R/(nh)\to\infty$, we have the matching estimate

~~~math
          \boxed{\displaystyle
               \ln N_b(d)=\ln\binom{\lfloor m\rfloor}{b}+o(d).}        \tag{6}
~~~

For example, at $d=\rho nh$ with fixed $`0<\rho<1`$ we have absolute log error $O(nh/\ln R)$ as soon as $b/(nh)\to\infty$ and $b\le\rho n/2$. The [fixed budget fraction estimate (3)](../2026-12-19/counting-and-covering-masks-with-small-subset-sums.md#the-number-at-a-fixed-size) controls the error on the larger scale $b$.

Indeed set $`w_*=-\ln(1-b/m)`$ and choose $k$ nearest to $`w_*/h`$. Thus $k\asymp R\to\infty$ and $kH\le\ln2+o(1)$. Apply (2) at $w=kh$. Then $`N_b(d)(e^w-1)^b e^{-kd}\le G(e^w-1,k)`$ gives

~~~math
     \ln N_b(d)\le m w-b\ln(e^w-1)+(\ln2+o(1))n/q.
~~~

At $`w_*`$ the first two terms have zero derivative and value $m\mathcal H(b/m)$, with $\mathcal H$ the binary entropy in nats. Between $`w_*`$ and $w$ their second derivative is $`O(b/w_*^2)`$, so the rounding costs $O(b/R^2)=O(nh/R)$. Stirling's estimate and rounding $m$ down change $m\mathcal H(b/m)$ by $O(\ln(2n))=o(n/q)$ by (4) and the bound on $qkf\ln(4n)/n$. This proves (5).

For the other direction take the first $m'=\lfloor m-f\ln(4n)/h\rfloor$ positions. When $d\ln R/(nh)\to\infty$, we have $m'\sim m$. The embedding box bound gives log count at most $m'H+f\ln(4n)\le d$. Relative to $\binom{\lfloor m\rfloor}{b}$ the resulting loss in the log count is $O((1+f\ln(4n)/h)b/m)=O(kf\ln(4n))=o(n/q)$. This proves (6) and the stated error at fixed $\rho$.

## A large variance forced on a short interval

For the law on subsets proportional to $`z^{|I|} C(I)^k`$ put $`\mathcal V(w)=\mathrm{Var}(|I|)`$, where $z=e^w-1$. Under the hypotheses of (2), set $`w_0=kh`$, $`p_0=1-e^{-w_0}`$. Then

~~~math
   \boxed{\displaystyle
    \max_{|w-w_0|\le4\ln2/q}\mathcal V(w)
          \ \ge\ \left(\frac1{8\ln2}-o(1)\right)n q p_0^2 .}          \tag{7}
~~~

Indeed, put $a=4\ln2$. By (2) the second difference of $P$ about $`w_0`$ with step $a/q$ is at least $(a-2\ln2-o(1))/q$. Integrating $P''$ against the triangular kernel of mass $(a/q)^2$ gives $\max P''\ge (1/(8\ln2)-o(1))q$. Direct differentiation yields

~~~math
      n(1-e^{-w})^2 P''(w)=\mathcal V(w)-e^{-w}\mathbb E|I|.
~~~

Throughout this interval $`1-e^{-w}\sim p_0`$ because $qkh\to\infty$. This proves (7). Thus the variance divided by $`n p_0`$ grows at least as fast as a constant times $k\ln k$ somewhere in the interval.

In (7) for the retained inputs we can replace $4\ln2/q$ by $C h/\ln k$ and the lower bound by $c n k^2 h\ln k$ with absolute constants. This gives a test without the auxiliary prime $q$. Use, for example, $k=\lfloor\ln(1/h)\rfloor$. On a set of dyadic indices with divergent sum of reciprocals, it would suffice at $n=2^j$ to prove either that $s$ is bounded below by some fixed positive constant or that a minimizing pair and a retained stride give

~~~math
             \max_{|w-kh|\le C h/\ln k}\mathcal V(w)
                                  =o(n k^2 h\ln k)
~~~

for every fixed $C>0$ as $s\to0$. Indeed failure forces the opposite bound on all sufficiently large retained indices, and the omitted indices have finite reciprocal sum. The variance here is conditional on all $k$ collisions, with the site set shared among them. The required upper bound remains open.

## Zeros throughout the window

Under (2) put $F(w)=G(e^w-1,k)$ and let $N(R)$ count zeros with multiplicities in $`|w-kh|\le R`$. There are absolute positive constants $`C_1,C_2`$ such that

~~~math
       \boxed{\displaystyle
               C_2 nR\le N(R)\le 2nR/\ln 2
                         \qquad(C_1/q\le R\le1).}                    \tag{8}
~~~

For the retained inputs this forces order $nH/\ln k$ zeros within a fixed multiple of $H/\ln k$ of $kh$. The corresponding polynomial zeros $z=e^w-1$ are distinct as locations for distinct $w$ in each of these disks by injectivity of the exponential there, with multiplicities preserved.

Write $`U(v)=\ln|F(kh+v)|`$ and $m(R)$ for its circular mean at radius $R$. The Fourier representation gives $`F(w)=\mathbb E\prod_i(1-Y_i+Y_i e^w)`$, a polynomial in $e^w$ with nonnegative coefficients of degree at most $n$. Thus $`U(v)\le U(0)+n|v|`$. Also $0\le U(0)\le n/q$ by (2) eventually. Jensen's formula gives

~~~math
       0\le m(R)-U(0)=\int_0^R N(t)\,\frac{dt}{t}\le nR .
~~~

The estimate at $2R$ proves the upper bound.

Take $a=1/32$. At $aR$ we have $U(aR)\ge naR$ by the full support lower bound in (1). At $-aR$, the product representation and Jensen give $U(-aR)\ge -naR2^{-k}$, since $`1-Y_i+Y_i e^w\ge e^{wY_i}`$ for real $w$ and $`\mathbb E Y_i=2^{-k}`$.

Apply the Poisson upper bound for the subharmonic function $U$ at these two points. The average of the kernels at $a$ and $-a$ is at least $1-3a^2$ everywhere, by the Fourier expansion of the Poisson kernel since only even powers survive. Subtract the constant upper bound $U(0)+nR$ before applying this estimate. It gives

~~~math
       naR(1-2^{-k})/2
           \le (1-3a^2)m(R)+3a^2(U(0)+nR).
~~~

Hence $m(R)-U(0)\ge naR/4$ for $R\ge16/(aq)$ and large $k$. By Jensen's formula again,

~~~math
      N(R)\ln(8/a)\ge m(R)-m(aR/8)\ge naR/8 .
~~~

These estimates also hold when zeros lie on a boundary circle by continuity of the circular means. This proves (8).
