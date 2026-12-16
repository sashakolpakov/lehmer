# A prescribed power of two for the worst ordinary subset sums

Let $m$ be a positive integer, $y\ge m$ a real number, and set

~~~math
 k=\lceil m^4 y^2\rceil,\qquad B=2^k.
~~~

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d\le m$ and absolute logarithmic height $h(\alpha)\le1$. With an absolute implied constant, uniformly in $P$ and $y$, as $m\to\infty$,

~~~math
 \frac{\displaystyle\sum_{p\le y} v_p(P(B))\ln p}{\ln|P(B)|}
     =O(1/m),
~~~

where the sum runs over rational primes and $v_p(p)=1$. In particular every such $P(B)$ has a prime divisor above $y$ for all sufficiently large $m$. The exponent $k$ is fixed before choosing any polynomial or prime.

## One local linear form per rational prime

Write $\Delta=|\mathop{\mathrm{disc}} P|$. For an odd prime $p$, view all roots $a_1,\ldots,a_d$ in an algebraic closure of $\mathbb Q_p$. Write $w_i=v_p(B-a_i)$, picking $a_1$ so that $w_1$ is largest. All roots are integral, and for $i>1$ we have $v_p(a_i-a_1)\ge w_i$. Hence

~~~math
 \sum_{i>1}w_i\le \tfrac12 v_p(\Delta).
~~~

If $a_1$ has local degree at least two, another of its local conjugates has valuation of $B-a_i$ equal to $w_1$. Their difference contributes at least $w_1$ to the sum over unordered pairs in the discriminant. Thus $v_p(P(B))\le v_p(\Delta)$ in this case. This argument also covers ramified primes and primes dividing the index of the power basis.

It remains to bound $w_1$ when $a_1\in\mathbb Q_p$. The two numbers $2,a_1$ are $p$-adic units and multiplicatively independent. Indeed the global norm of a relation $2^u a_1^v=1$ gives $2^{du}=1$ after taking absolute values, and $a_1$ is nontorsion. Apply Bugeaud and Laurent's Theorem 3, Corollary 1, to $2^k-a_1$. The local residue degree is $f=1$, the local ramification index is $1$, and their parameter $D=[\mathbb Q(2,a_1):\mathbb Q]/f$ equals $d$. Take $\ln A_1=\ln A_2=\ln p$, permissible because $h(2)=\ln2$, $h(a_1)\le1$, and $p\ge3$. Their parameter $b'$ is $(k+1)/(d\ln p)$. The corollary gives

~~~math
 w_1\le \frac{24p d^4}{(\ln p)^2}
 \left(\max\left\{\ln b'+\ln\ln p+0.4,
                 \frac{10\ln p}{d},10\right\}\right)^2.
~~~

For $p\le y$ the maximum is $O(\ln(2ky))$. Also $P(B)$ is odd because $P(0)=\pm1$. Summing the two local cases therefore gives an absolute bound. [Bugeaud and Laurent, *Minoration effective de la distance p-adique entre puissances de nombres algébriques*, p. 4](https://irma.math.unistra.fr/~bugeaud/travaux/logpadicdef.pdf#page=4)

~~~math
 \sum_{p\le y} v_p(P(B))\ln p
 \le \ln\Delta + O\!\left(d^4 (\ln(2ky))^2
                                  \sum_{3\le p\le y}\frac{p}{\ln p}\right).
~~~

The prime sum is $O(y^2/(\ln y)^2)$ by Chebyshev's upper bound $\pi(y)\ll y/\ln y$. Indeed the part up to $\sqrt y$ is $O(y)$, and above $\sqrt y$ each summand is at most $2y/\ln y$. Since $m\le y$ and $k=\lceil m^4y^2\rceil$, we have $\ln(2ky)=O(\ln y)$. For the archimedean estimates each root has modulus at most $M(P)=e^{d h(\alpha)}\le e^d$. Consequently $\ln\Delta\le d(d-1)\ln(2e^d)=O(d^3)$, while $B\ge2e^d$ for large $m$ and $\ln|P(B)|\ge d(k-1)\ln2$. The asserted ratio follows from $d^3 y^2/k\le1/m$.

## An exact minimum at the prescribed base

Let $Y_j(B;p)$ count distinct residues of $\sum_{i<j} e_i B^i$ for $`e_i\in\{0,1\}`$ and let $b_m$ be the minimum analogous width-$`m`$ count over nontorsion algebraic units in characteristic zero. Take $y=m^{2m}$ and $U=(B+2)^m$. Put $n_p=\lceil\log_2p\rceil$. For all sufficiently large $m$,

~~~math
 \min_{\substack{y\lt p\le U\\ \mathop{\mathrm{ord}}_p(B)\ge n_p}}
                 Y_m(B;p)=b_m.
~~~

For the lower bound put $r=\mathop{\mathrm{ord}}_p(B)$. We have $\varphi(r)\ge r/(1+\log_2 r)$ because the $i$-th smallest distinct prime divisor of $r$ is at least $i+1$ and their number is at most $\log_2 r$. The function $r/(1+\log_2r)$ increases for $r\ge2$, and at $r=\log_2 y=2m\log_2m$ it exceeds $m$ for large $m$. Thus $\varphi(r)>m$ throughout the minimum. Since $p>m^{m-1}$, the coefficient-matrix transfer theorem gives $Y_m(B;p)\ge b_m$. [Transfer with the totient condition](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

For the upper bound, a minimizing unit $\alpha$ has $b_m\le e^{m/5}$ for all large $m$, by the degree-ten benchmark. Hence two distinct words agree there, and its minimal polynomial $P$ divides a nonzero signed polynomial of degree below $m$ after discarding initial monomials. Every archimedean root of this signed polynomial has modulus at most two, so $d<m$, $h(\alpha)\le\ln2$, and $|P(B)|\le U$. The preceding proposition supplies $p>y$ dividing $P(B)$. The homomorphism from $\mathbb Z[\alpha]$ to $\mathbb F_p$ with $\alpha\mapsto B$ preserves every native equality. The native support bound gives $H=\ln M(P)\le\tfrac12\ln(5/3)$ from $b_m\le e^{m/5}$. If $r=\mathop{\mathrm{ord}}_p(B)$, the integer $N(\alpha^r-1)$ is nonzero and divisible by $p$. Therefore $\ln p\le d\ln2+rH$. If $r<n_p$, then $r<\log_2 p$, whence $(1-H/\ln2)\ln p\le d\ln2$, impossible for $p>m^{2m}$. Thus this prime is in the displayed minimum and gives equality. [Benchmark, support bound and norm transfer](one-integer-base-for-the-worst-ordinary-subset-sums-in-prime-cycles.md#high-orders-and-exact-binary-partitions-at-the-sampled-primes)

Let $\mathcal P_m$ be the primes in the displayed size and order range which additionally satisfy $Y_m(B;p)\le e^{m/5}$. This set contains a prime attaining $b_m$ for every sufficiently large $m$. The full-width transfer and block estimate give

~~~math
 h_*\le \min_{p\in\mathcal P_m}\frac{\ln Y_{n_p}(B;p)}{n_p}
 \le \left(1+\frac{\ln2}{2\ln m}\right)\frac{\ln b_m}{m},
 \qquad h_*=\lim_{m\to\infty}\frac{\ln b_m}{m}.
~~~

Indeed at width $m$ the transfer just used provides a nontorsion unit for each retained prime. The degree and measure bounds $d\le m/(5\ln2)$ and $H\le\tfrac12\ln(5/3)$ then protect its partition at width $n_p$ by norms, exactly as in the linked proof. For the upper estimate use a prime attaining $b_m$ and split the $n_p$ positions into blocks of width at most $m$. The order guaranteed at this prescribed power of two is $r\ge n_p$. The larger order filter $r>\lfloor y^{1/3}\rfloor$ is available for the typical integer bases in the companion theorem. [Full-width comparison at integer bases](one-integer-base-for-the-worst-ordinary-subset-sums-in-prime-cycles.md)

## A single row of Pascal's triangle

The finite-width condition can be stated entirely in terms of the odd entries of one specified row of Pascal's triangle. With $k=m^4y^2$ and $y=m^{2m}$ as above, let
~~~math
              N_{m,k}=\sum_{i=0}^{m-1}2^{ik}.
~~~
For a prime $p$ in the displayed finite minimum, count the residue classes modulo $p$ containing at least one column $j$ in row $N_{m,k}$ for which $\binom{N_{m,k}}j$ is odd. The minimum of these counts is exactly $b_m$ for every sufficiently large $m$. The same statement at a single prime and any width $s$ uses row $N_{s,k}$, retaining the same $k$ when $s=n_p$. Indeed in $\mathbb F_2[Z]$ one has
~~~math
             (1+Z)^{N_{s,k}}=\prod_{i=0}^{s-1}(1+Z^{2^{ik}}).
~~~
Uniqueness of ordinary binary expansion makes every exponent on the right distinct. Reduce their indices modulo $p$ after selecting the odd columns. This order of operations counts occupied classes even when the class contains an even number of selected columns.

In particular an exponential lower bound for the number of occupied classes at every tested prime for arbitrarily large powers of two $m$ proves the positive gap, because $m^{-1}\ln b_m\to h_*$. For these widths $k=m^{4(m+1)}$ is itself a power of two. The construction fixes the bit spacing and the Pascal row before any prime is inspected.

There is also a direct lower bound that uses only the positions of the bits. Let $f=\mathop{\mathrm{ord}}_p(2)$ and take $s\le\mathop{\mathrm{ord}}_p(2^k)$. Among the $s$ distinct positions $0,k,\ldots,(s-1)k$ modulo $f$, let $a$ be the largest number contained in a cyclic interval of $\lfloor\log_2p\rfloor$ consecutive positions. Then at least $2^a$ residue classes are occupied. Multiplication by a power of two moves such an interval to the initial bit positions. Subsets of those positions give different nonnegative integers below $p$. A bound $a\ge c m$ at all candidate primes would suffice at width $m$. The formula does not establish that concentration of bit positions.
