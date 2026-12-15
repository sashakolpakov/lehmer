# A shrinking arithmetic window for perfect-power subset counts

For a prime $p$ set $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and let $k=2^{v_2(a)}$ be the largest power of two dividing $a$. Let $Y_j(x)$ count the distinct ordinary subset sums of $1,x,\ldots,x^{j-1}$ in the additive prime field, with $Y_0=1$. Fix $1<b<2$ with $b^h$ irrational for every positive integer $h$. For example one can take $b=1+\sqrt2/N$ for any integer $N\ge2$. Fix $\eta,\sigma>0$ with $2\eta+\sigma<1$.

Consider primes admitting an $x$ satisfying all of the following conditions.

~~~math
\begin{gathered}
\mathop{\rm ord}_p(x)\ge n,\qquad \mathop{\rm ord}_p(x)\ \text{odd},\qquad
a^\eta\le k<2a^\eta,
\\ Y_a(x)=Y_{a/k}(x^k)^k,\qquad
                 \left|Y_a(x)/b^a-1\right|\lt a^{-\sigma}.
\end{gathered}
~~~

Let $`s_*`$ be the infimum of the asymptotic ordinary binary growth rates over nontorsion algebraic units. If $`s_*<\ln b`$, these primes have **positive upper density** among rational primes. If $`s_*\ge\ln b`$, the set is finite and every eligible $x$ at every sufficiently large prime satisfies $Y_a(x)\ge b^a$. Thus showing that the displayed test has density zero for **one** integer $N$ would give an absolute growth exponent for all eligible multipliers. At $\eta=1/3$ and $\sigma=1/4$ every tested count is an exact power with exponent at least $a^{1/3}$, in a window of relative width $2a^{-1/4}$. For rational $\eta,\sigma$ and the displayed $b$ the test uses only integer counts and real algebraic comparisons. Establishing zero density for any such $N$ remains open.

The equality of cardinalities says precisely that all $k$ interleaved rows at $x^k$ add independently: sums with two different tuples of row values are distinct. It implies the same equality at every preceding split into $2^i$ rows, $0\le i\le v_2(a)$, by grouping the independent coordinates. The test uses at most $O_\eta(A^{1-\eta})$ widths up to $A$: in each dyadic interval $V<a\le2V$, every tested width is divisible by $2^{\lceil\eta\log_2 V\rceil}$.

## An irrational crossing of two successive word counts

Take a nontorsion unit $\alpha$ with $s(\alpha)<\ln b$, where $s(\alpha)=\lim_j\ln Y_j(\alpha)/j$. If $\alpha=\pm u^2$ for a $u\in\mathbb Q(\alpha)$, replace $\alpha$ by $u$. One has $s(u)\le s(u^2)=s(\alpha)$: the even and odd positions give $Y_{2j}(u)\le Y_j(u^2)^2$, and changing sign complements alternate bits up to a translation. The iteration stops. All iterates are units in the initial number field and their absolute logarithmic heights halve; only finitely many elements of this fixed field have height at most the initial height. Use $\alpha$ for the final unit, and $K=\mathbb Q(\alpha)$ and $P$ for its field and minimal polynomial. Neither sign of $\alpha$ is a square in $K$. Write $D$ for the product of the odd primes $q$ for which $\alpha$ is a $q$-th power in $K$. The free part of the unit group shows that $D$ is finite. Vahlen–Capelli now makes $P(T^e)$ irreducible for every $e$ coprime to $D$, including even $e$: the exceptional case $\alpha=-4u^4$ would make $-\alpha$ a square. [Binomial criterion and the native binary rate](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents)

Put $b_j=\ln Y_j(\alpha)$. The initial rate is $\ln2$, and $b_j/j$ eventually falls below $\ln b$. An equality at any $j\ge1$ would make $b^j$ an integer. Choose $j$ at a strict downward crossing from $b_j/j$ to $b_{j+1}/(j+1)$. Take $j<\tau<j+1$ such that

~~~math
        C+V\tau=\tau\ln b,\qquad
        C=(j+1)b_j-jb_{j+1},\quad V=b_{j+1}-b_j.
~~~

Here $C>0$. The crossing exists by linear interpolation in the reciprocal variable $1/\tau$. If $\tau=H/E$ were rational, the crossing equation would give $b^H=Y_j^{(j+1)E-H}Y_{j+1}^{H-jE}$, an integer. Hence $\tau$ is irrational. The requirement on $b$ holds for $1+\sqrt2/N$ because its positive conjugate $1-\sqrt2/N$ has strictly smaller absolute value.

## Many different widths at one approximation scale

Choose any $\xi$ with $0<\xi<(1-2\eta-\sigma)/(1+\sigma)$. Let $A/Q,B/R$ be consecutive continued-fraction convergents to $\tau$, with $R<Q$. Their integer vectors have determinant $\pm1$ and errors $|A-\tau Q|,|B-\tau R|\le1/Q$. Put $I=\lfloor Q^\xi\rfloor$ and take

~~~math
       (H,E)=h(A,Q)+i(B,R),\qquad I/2\le h\le I,\quad 1\le i\le I .
~~~

Then $E\asymp IQ$, $H\asymp_\tau IQ$ and $|H-\tau E|\le2I/Q$. These $H$ are distinct for sufficiently large $Q$: $\gcd(A,B)=1$ and $A>I$ force $i=i'$ in any equality, then $h=h'$. The matrix of the two vectors is invertible modulo two, so one pair of parities for $h,i$ makes $H,E$ both odd.

Fix any $\epsilon>0$. At least $c_{\epsilon,D} I^2$ pairs make $H,E$ odd, $\gcd(E,D)=1$ and $\sum_{q\mid E}1/(q-1)<\epsilon$, where the sum is over prime divisors. To see this, take $Z$ fixed and large enough to exceed every prime divisor of $D$. For each odd prime $q\le Z$, the linear form $hQ+iR$ is nonzero as a form modulo $q$, so exactly a proportion $1/q$ of pairs have $q\mid E$. Counting complete periods by the Chinese remainder theorem along with the chosen parities leaves $\gg I^2/\ln Z$ pairs for sufficiently large $Q$ at fixed $Z$, by Mertens' product estimate. For any prime $q>Z$, at least one coefficient of the linear form is invertible modulo $q$. Fix the other variable and count in that coordinate to see that the proportion with $q\mid E$ is $O(1/q+1/I)$. Thus the mean contribution of all $q>Z$ before the small-prime sieve is at most

~~~math
       O\!\left(\sum_{q>Z}\frac1{q(q-1)}
         +\frac1I\sum_{q\le2IQ}\frac1{q-1}\right)
           =O(1/Z)+o_Z(1).
~~~

Choose $Z$ sufficiently large in terms of $\epsilon,D$, then apply Markov's inequality. At least half the surviving pairs have tail below $\epsilon$ for every sufficiently large convergent $Q$. [Mertens' estimate for reciprocal primes](https://dlmf.nist.gov/27.11.E8)

For each of these pairs choose

~~~math
  k=2^{\left\lceil\eta\log_2(H)/(1-\eta)\right\rceil},\qquad
                         a=kH,\quad e=kE.
~~~

Then $k=2^{v_2(a)}$ and $a^\eta\le k<2a^\eta$. These $a$ are distinct since $H$ is their odd part. They are of order $Q^{(1+\xi)/(1-\eta)}$, with constants depending on $\tau,\eta$. The errors satisfy

~~~math
 |a-\tau e|\ll_\tau kI/Q\ll_{\tau,\eta}
 a^{-(1-2\eta-\xi)/(1+\xi)}=o(a^{-\sigma}).
~~~

In particular $j<a/e<j+1$ eventually. At a root $\beta$ of $P(T^e)$ with $\beta^e=\alpha$, independence of the first $e$ powers over $K$ gives

~~~math
      Y_a(\beta)=Y_j(\alpha)^{(j+1)e-a}
                        Y_{j+1}(\alpha)^{a-je}.
~~~

It follows that $\ln Y_a(\beta)-a\ln b=(V-\ln b)(a-\tau e)$. Since $\beta^k$ has degree $E\deg P$, the $k$ interleaved rows over $\mathbb Q(\beta^k)$ are independent and have equal width $H$. Thus $Y_a(\beta)=Y_H(\beta^k)^k$. [Interpolation at radical preimages](counting-subset-sum-rates-in-one-interior-interval-at-a-common-order.md#moving-the-growth-rate-while-preserving-the-order)

## Realizing the dyadic split at positive upper prime density

For each width just constructed take $X=2^{2^a}$. Every prime in $(X,2X]$ has exactly the chosen width. In the fixed field $K(i)$, primes where $\alpha$ reduces to odd order have positive natural density by Perucca's Theorem 2 at $\ell=2$; the field contains a fourth root of unity and $\alpha$ is nontorsion. Primes of residue degree greater than one have density zero among its prime ideals. The prime ideal theorem now gives a positive proportion of rational primes in every sufficiently large dyadic interval for which some reduction $y\in\mathbb F_p$ has odd order. There are at most $[K(i):\mathbb Q]$ prime ideals over each rational prime. Those admitting a reduction of order below $n$ have density zero by the log norm bound on $\prod_{h\le\lceil\log_2(2X)\rceil}(\alpha^h-1)$. [Perucca, Theorem 2](https://arxiv.org/pdf/1107.4595#page=1) · [Short-order norm sieve](counting-subset-sum-rates-in-one-interior-interval-at-a-common-order.md#the-prime-mean-for-generators-of-the-same-subgroup)

Discard primes $p$ where $\gcd(E,p-1)>1$. Their proportion in the chosen dyad is $O(\sum_{q\mid E}1/(q-1))=O(\epsilon)$ with an absolute implied constant by Brun–Titchmarsh, since $E=O(a)\ll\log\log X$. Choose the fixed $\epsilon$ in the approximation step small enough to leave at least half the positive proportion supplied by the odd-order theorem. As $y$ has odd order, exponentiation by $kE$ is a permutation of $\langle y\rangle$. Let $x$ be its unique inverse image of $y$ in that subgroup. The order of $x$ equals that of $y$. Each nonzero signed native word at $\beta$ through width $a$ has integral norm bounded by $a^{e\deg P}M(P)^a<p$ for large $a$. Thus all finite word equalities and inequalities through this width transfer to $x$. The same argument applies to $\beta^k$ at $H$, or one can use the digits at stride $k$. Consequently the exact dyadic splitting transfers and $Y_a(x)/b^a=1+o(a^{-\sigma})$. This meets the required test in a fixed positive fraction of infinitely many prime dyads, giving positive upper density. [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36)

Conversely, if $`s_*\ge\ln b`$, the short-width lift and shared-digit inequality give $Y_a(x)\ge2b^{a-1}$ for every sufficiently large eligible input; on injective rows $Y_a(x)=2^a$. The fixed factor $2/b>1$ then excludes the shrinking window even when $`s_*=\ln b`$. Upper density is essential to this test of prescribed widths: along dyads whose width is odd and tends to infinity the condition $k\ge a^\eta$ fails identically. [Shared-digit lower bound and prime-field transfer](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

## The sum of reciprocals of the accepted primes

Let $S(X)$ be the sum of $1/p$ over the primes $p\le X$ in the test. Unconditionally $S(X)=O_\eta((\ln\ln X)^{1-\eta})$. Indeed every width contributes at most a bounded sum of prime reciprocals by Mertens' theorem, and at most $O_\eta(A^{1-\eta})$ widths qualify through $A$. Thus this test has logarithmic prime density zero on both sides of the proposed gap.

If $`s_*<\ln b`$, the growth is bounded below by

~~~math
     \limsup_{X\to\infty}
         \frac{\ln(1+S(X))}{\ln\ln\ln X}\ \ge\ 1-2\eta-\sigma .
~~~

To see this, the argument at a successful width works uniformly in every dyadic interval with starting point between $2^{2^a}$ and $2^{(3/2)2^a}/2$: all field primes there have the right width and the Brun–Titchmarsh estimate and norm comparisons hold uniformly. Summing the resulting lower bounds $\gg_\alpha 1/\ln V$ in the dyads $(V,2V]$ gives a positive constant per successful width. For every large convergent $Q$ we have at least $c_{\epsilon,D}Q^{2\xi}$ distinct such widths through $C_{\tau,\eta}Q^{(1+\xi)/(1-\eta)}$. Taking a limit superior gives the exponent $2\xi(1-\eta)/(1+\xi)$. Letting $\xi$ increase to $(1-2\eta-\sigma)/(1+\sigma)$ proves the claim.

For algebraic $b$ as in the statement, the corresponding **limit inferior is strictly positive** whenever $`s_*<\ln b`$. Indeed $\tau=C/(\ln b-V)$ is an irrational ratio of two logarithms of positive algebraic numbers. The lower bound for nonzero linear forms in two logarithms gives $|Q\tau-A|\gg_{\alpha,b} Q^{-B}$ for some finite $B$ when $A/Q$ is a convergent. Hence each next denominator is at most a fixed power of its predecessor. With $\xi$ fixed, set $w=(1+\xi)/(1-\eta)$ and take the largest convergent denominator $Q$ satisfying $2C_{\tau,\eta} Q^w\le\log_2\log_2 X$. The power bound on the next denominator gives $\ln Q\gg_{\alpha,b,\xi}\ln\ln\ln X$. All corresponding widths have contributed their reciprocal sums by $X$, so $\ln(1+S(X))\ge 2\xi\ln Q+O_{\alpha,b,\xi}(1)$. [Matveev, linear forms in logarithms](https://www.mathnet.ru/eng/im314)

Consequently finiteness of $S(\infty)$, or even subpower growth of $1+S(X)$ in $\ln\ln X$ on an unbounded sequence of $X$ for algebraic $b$, would imply $Y_a(x)\ge b^a$ at every sufficiently large eligible input. At all algebraic $b$ covered by the theorem, the remaining analytic question is to obtain such an upper bound for one $b>1$. For the Abel sum $\sum_p\mathbf1_{\rm test}(p)p^{-1-t}$ one may replace $S(X)$ by this sum with $X=\exp(1/t)$ in the exponent tests: the terms through $X$ are weighted by factors between $e^{-1}$ and one, and the tail beyond $X$ is $O(1)$ even over all primes by partial summation and the prime number theorem.

## A finite cyclic example

At $p=9223372036854775931$, take $x=760462187531827607$. Then $n=64$, $a=6$, $k=2$ and $x$ has odd order $4611686018427387965$. Its square satisfies $y^2-y-1=0$. Counting all words gives $Y_3(x^2)=7$ and $Y_6(x)=49$. At $b=1+\sqrt{14}/4$ the ratio $Y_6(x)/b^6$ lies between $0.93$ and $0.94$, satisfying the test with $\eta=1/3$, $\sigma=1/4$. The following PARI/GP calculation checks the prime, order, cardinalities and rational inequalities for this example.

~~~gp
p=9223372036854775931;x=Mod(760462187531827607,p);
if(!isprime(p) || znorder(x)!=4611686018427387965,error("prime or order"));
if(x^4-x^2-1!=0,error("quadratic relation"));
words(z,t)=Set(vector(2^t,i,lift(sum(j=0,t-1,bittest(i-1,j)*z^j))));
if(#words(x^2,3)!=7 || #words(x,6)!=49,error("subset counts"));
if(19354^6*94<=4900*10000^6 || 19355^6*93>=4900*10000^6,error("ratio"));
if((4*(19354-10000))^2>=14*10000^2 || (4*(19355-10000))^2<=14*10000^2,error("root"));
~~~
