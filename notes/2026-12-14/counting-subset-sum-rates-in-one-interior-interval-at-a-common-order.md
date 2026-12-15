# Counting ordinary subset-sum rates in one interior interval at a common order

For a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and let $Y_j(x)$ be the number of distinct subset sums of $1,x,\ldots,x^{j-1}$ in the additive group of the prime field. Write $Y_0=1$. Fix any $0<u<v<\ln2$, put $J=(u,v)$ and count

~~~math
 K_p(J)=\max_{\substack{r\mid p-1\\r\ge n}}\#
 \left\{x:\ \mathop{\rm ord}_p(x)=r,\quad
             e^{ua}\lt Y_a(x)\lt e^{va}\right\}.
~~~

Let $`s_*`$ be the infimum, over nontorsion algebraic units $\alpha$, of the ordinary binary rate $s(\alpha)=\lim_j j^{-1}\ln Y_j(\alpha)$. The following dichotomy holds for the **unweighted** count.

* If $`s_*\ge v`$, then $K_p(J)=0$ at every sufficiently large prime.
* If $`s_*<v`$, there is a constant $c_J>0$ for which $K_p(J)\ge c_J a$ on a set of primes of positive lower density. The multipliers counted in the proof are generators of the same cyclic subgroup. The result holds even when $`u>s_*`$.

Thus it suffices to find **one** open interval strictly inside $(0,\ln2)$ on which $K_p(J)=o(a)$ on a density-one set of primes. That estimate would prove $Y_a(x)\ge e^{va}$ for every eligible multiplier at every sufficiently large prime, even though the count omits all support sizes below the interval. There is also a test along a subsequence of dyadic prime samples. Namely, $`s_*\ge v`$ if and only if

~~~math
        \liminf_{X\to\infty}
        \frac{1}{\pi(2X)-\pi(X)}
        \sum_{X\lt p\le2X}\min\!\left(1,\frac{K_p(J)}{a(p)}\right)=0 .
~~~

The converse uses the positive proportion in every sufficiently large dyadic interval established below. No interval with this vanishing mean has been proved. [Native rate and transfer of finite word partitions](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#transfer-and-optimality-in-the-prime-field)

## Moving the growth rate while preserving the order

For a fixed nontorsion unit $\alpha$ with minimal polynomial $P$ and $K=\mathbb Q(\alpha)$, set $b_j=\ln Y_j(\alpha)$. Let $D$ be twice the product of the odd primes $q$ for which $\alpha$ is a $q$-th power in $K$. This is finite by writing the unit modulo torsion in a basis of the free part of the unit group. For every $e$ coprime to $D$, the binomial $T^e-\alpha$ is irreducible over $K$ by the binomial irreducibility criterion. In particular $P(T^e)$ is the minimal polynomial of an $e$-th root of $\alpha$ and has Mahler measure $M(P)$. If every substitution is irreducible, take $D=1$ throughout. [Vahlen–Capelli criterion and ordinary binary block formula](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents)

Let $y$ be any root of $P$ modulo $p$. For $\gcd(e,p-1)=1$, let $x_e$ be the unique solution of $x_e^e=y$. Then $x_e$ and $y$ have exactly the same multiplicative order. Uniformly for $e\le Ba$ at any fixed $B$, whenever $\gcd(e,D)=1$ one has

~~~math
 \frac{\ln Y_a(x_e)}{a}=g_\alpha(a/e),\qquad
 g_\alpha(t)=\frac{(1-\{t\})b_{\lfloor t\rfloor}+\{t\}b_{\lfloor t\rfloor+1}}{t}
 \quad(t>0).
~~~

Indeed take a root $\beta$ of $P(T^e)$ with $\beta^e=\alpha$. Specializing $\mathbb Z[\beta]$ at $x_e$ preserves the full equality partition of these words. A nonzero signed word value at $\beta$ has nonzero integral norm of absolute value at most $a^{e\deg P}M(P)^a<p$ for large $p$. It therefore cannot reduce to zero. Grouping word positions by their exponents modulo $e$ gives the formula because $1,\ldots,\beta^{e-1}$ are independent over $K$. Distinct exponents $e,f\le Ba$ cannot give the same $x$ even at different marked roots: the distinct monic irreducibles $P(T^e),P(T^f)$ have nonzero resultant of absolute value at most the coefficient one-norm of $P$ raised to $(e+f)\deg P$, which is below $p$. At the same exponent uniqueness follows from the power map.

The function $g_\alpha$ is continuous, equals $\ln2$ for $0<t\le1$, and tends to $s(\alpha)$ as $t\to\infty$ by subadditivity. Thus if $s(\alpha)<v$, there are constants $0<L<U$ such that $g_\alpha(1/z)\in J$ throughout $L\le z\le U$. It remains to count admissible exponents in that window.

## The prime mean for generators of the same subgroup

Write $R_p$ for the number of roots of $P$ modulo $p$. The mean below is uniform over rational primes in $(X,2X]$. The expected number of the constructed multipliers, divided by $a$, tends to

~~~math
 (U-L)\mathcal A_{K,D},\qquad
 \mathcal A_{K,D}=\frac{\varphi(D)}{D}
       \sum_{(k,D)=1}\frac{\mu(k)}{k[K(\zeta_k):K]}>0 .                 \tag{1}
~~~

Indeed their number before the order cutoff is exactly $R_p$ times the count of integers $La\le e\le Ua$ coprime to $D(p-1)$. Impose first only primes dividing $D$ and primes at most $Z$ dividing $p-1$. Counting in complete residue classes gives, after division by $a$, the interval length $U-L$ times the product of the corresponding $(1-1/q)$, with error $O_{Z,D}(1/a)$. For squarefree $k$, Chebotarev gives

~~~math
       \lim_{X\to\infty}\mathbb E_X\!\left[R_p\,\mathbf1_{k\mid p-1}\right]
                =\frac{1}{[K(\zeta_k):K]} .
~~~

To see this, average over the Galois group of the compositum of the splitting field of $P$ and $\mathbb Q(\zeta_k)$. For each conjugate of $\alpha$, the proportion fixing both it and $\zeta_k$ is $1/[K(\zeta_k):\mathbb Q]$. There are $[K:\mathbb Q]$ conjugates. Expanding the finite product gives the truncated version of (1).

For the discarded congruences, all $a=a(p)$ in this dyadic prime interval differ by at most one. With $A=\max_{X<p\le2X}a(p)$, at most $UA/q$ candidate exponents are multiples of a prime $q$. Uniformly for $q\le UA$ the proportion of primes $p$ in the interval with $q\mid p-1$ is $O(1/(q-1))$ by Brun–Titchmarsh and the prime number theorem. Since $R_p\le\deg P$, the mean loss after normalization is $O_{P,U}(\sum_{q>Z}1/(q(q-1)))$. This tends to zero. The sum in (1) is absolutely convergent since $[K(\zeta_k):K]\ge\varphi(k)/[K:\mathbb Q]$. The elementary sieve $\prod_{j\le n}\mathop{\rm Res}(P,T^j-1)$ removes a density-zero set of primes to ensure every marked root is eligible: on a dyadic interval its log absolute value is $O_P((\log X)^2)$. Removing these primes preserves (1) because the normalized count is bounded. [Brun–Titchmarsh inequality, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) · [Prime averages for the unrestricted power preimages](../../research/lehmer-mahler-measure/the-exact-prime-mean-of-binary-power-preimages.md)

For positivity, weight the prime mean by $R_p$ and normalize it to a probability measure; its normalizing constant tends to one by the case $k=1$. Jensen's inequality for the finite Euler products and the displayed Chebotarev identity give

~~~math
 \mathcal A_{K,D}\ \ge\ \frac{\varphi(D)}{D}
      \exp\!\left(\sum_{q\nmid D}
             \frac{\ln(1-1/q)}{[K(\zeta_q):K]}\right)>0 ,
~~~

where the sum is over primes and converges absolutely. A positive mean and the uniform upper bound $(U+1)\deg P$ imply a positive lower proportion in every sufficiently large dyadic interval above half the limiting mean. Partitioning the counted multipliers by the at most $\deg P$ initial roots leaves one root contributing a positive constant times $a$; all its generators have the same order. This gives positive lower prime density. If $`s_*<v`$ choose any fixed source with $s(\alpha)<v$. For the other direction the short-width transfer gives either $Y_a(x)=2^a$ or $`Y_a(x)=Y_a(\alpha)\ge\exp(a\,s(\alpha))`$ at every sufficiently large eligible input. This proves the dichotomy.

## An exact finite computation of the mass inside an interval

For $s(\alpha)<u<v<\ln2$ consider **all** $1\le e\le a$ with $\gcd(e,D(p-1))=1$ and all eligible marked roots. The limiting mean of their count with rate in $J$, divided by $a$, is $\mathcal A_{K,D}$ times the length of the set of $z\in(0,1]$ with $g_\alpha(1/z)\in J$. This length has a finite evaluation from the ordinary binary counts $Y_j(\alpha)$. Find $N$ with $b_N/N<u$ by increasing $N$. Subadditivity gives $b_j/j\le b_N/N+(N-1)\ln2/j$. Thus as soon as $j>(N-1)\ln2/(u-b_N/N)$ both adjacent endpoint rates are below $u$ and there is no contribution on $1/(j+1)\le z\le1/j$.

On each remaining such segment the rate is affine in $z$, with values $b_{j+1}/(j+1)$ and $b_j/j$ at the left and right ends. A flat segment is possible only at $\ln2$: equality of the endpoint rates implies $Y_j^{j+1}=Y_{j+1}^j$, so unique prime factorization gives $Y_j=t^j$ and $Y_{j+1}=t^{j+1}$ for an integer $1<t\le2$. Intersect the finitely many segments with the two inequalities for $J$ and sum their lengths. Formula (1) applies separately to each interval; endpoints have no effect on the mean. This gives positive mass in every open interval strictly between $s(\alpha)$ and $\ln2$. It also gives a finite stopping rule for the count at each fixed source once its limiting rate is below the lower endpoint.

## An exact constant at the degree-ten and degree-eight sources

For either positive Salem root of the two explicit polynomials $L,O$ in the linked classification, every substitution is irreducible. Their root fields contain no nontrivial abelian subfield. Thus (1) for each of them is the ordinary Artin product

~~~math
             \mathcal A_{K,1}=\prod_q\left(1-\frac1{q(q-1)}\right).
~~~

This statement counts roots of varying exponents coprime to $p-1$ averaged over primes; it uses no conjecture about primitive roots. For example at $L$ every interval $J$ with $\ln\lambda<v<\ln2$ and $0<u<v$ contains the rates of a linear number of generators of one order on a positive lower density of primes. [The two Salem roots, irreducibility and exact finite counts](the-first-two-families-of-nearly-minimal-cyclic-subset-sums.md)

Here is an exact check of the subfield assertions. The octic field has one proper nontrivial subfield, of degree four, and no quadratic subfield. An abelian subextension of its power-of-two degree would contain a quadratic field. The degree-ten field has one proper nontrivial subfield, of degree five, and that quintic has only the identity automorphism. An abelian extension of degree ten would contain a quadratic field. Thus its intersection with every cyclotomic field is trivial as well. PARI/GP reproduces the calculation.

~~~gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
oct=x^8-x^5-x^4-x^3+1;
sf=nfsubfields(L,0,1);
if(vecsort(apply(poldegree,sf))!=[1,5,10],error("degree-ten subfields"));
if(#nfgaloisconj(select(f->poldegree(f)==5,sf)[1])!=1,error("quintic automorphisms"));
if(vecsort(apply(poldegree,nfsubfields(oct,0,1)))!=[1,4,8],error("octic subfields"));
~~~

At the degree-ten root the first ten positions give $Y_{10}=1024$. At width eleven the only signed relations are the minimal polynomial and its negative. Its nine nonzero coefficients prescribe a pair of binary patterns, and its two zero coefficients leave four disjoint pairs, giving $Y_{11}=2044$. Hence for $a/11<e<a/10$ the exact prime-field count at every qualifying root is

~~~math
          Y_a(x_e)=1024^{11e-a}\,2044^{a-10e}.
~~~

As $e/a$ crosses this interval the rates fill $(\ln(2044)/11,\ln2)$ in the limit. The prime mean number of these specific multipliers is asymptotic to $`a\,\mathcal A_{K,1}/110`$. The contribution from any fixed subinterval of those exponents is its length times the same density in the variable $e/a$.
