# Pointwise mixing of binary sums in prime quotients

## A multiplicative walk with ordinary binary steps

Let $p$ be an $n$-bit prime, $`x\in\mathbb F_p^\times`$ of order at least $n$, and put

~~~math
    Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
    A=Y\setminus\{0\},\qquad M=|A|.
~~~

For a prime $q\mid p-1$ project $A$ to the cyclic quotient of order $q$ of $`\mathbb F_p^\times`$. Denote the projection by $\chi$ and write the quotient additively. The walk has one edge per **distinct nonzero binary sum**, retaining multiplicities after projection. Write $\mu$ for its one-step law, with a uniform choice among these $M$ edges. Choosing another isomorphism to $\mathbb Z/q\mathbb Z$ only permutes the labels. Use

~~~math
     \Lambda(\mu)=\max_{1\le j\lt q}
               \left|\sum_z\mu(z)e^{2\pi i jz/q}\right| .
~~~

**Theorem 1.** Suppose uniform exponential growth of ordinary binary sums fails. At every sufficiently large $n$, take a maximizing unit in the [palindromic count test](../2026-12-21/a-tauberian-test-from-one-count-of-palindromic-sums.md#the-jump-sequence-and-its-abel-average), with

~~~math
 X=2^n,\quad d=\deg\alpha,\quad H=\ln M(\alpha),\quad V=nH,\quad
 \delta=\max\{\sqrt H,1/\ln(2d)\}.
~~~

Here $M(\alpha)$ denotes Mahler measure. We have $H\to0$, $d\to\infty$, $`d\le\lfloor\log_2\log_2 n\rfloor`$ and $H\gg\ln^{-3}(2d)$ by the [degree bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md). Choose **any** $\delta\le\epsilon\le1/4$ and put $\beta=\epsilon/10^5$.

There are $`\gg\pi_n/D`$ primes $p$ with a prime divisor $q$ of $p-1$ in the range

~~~math
                  X^{\beta/16}\le q\le X^\beta ,                     \tag{1}
~~~

where $`\pi_n`$ counts $n$-bit primes and $D\le d!$ is the degree of the splitting field $K$. The primes may be taken with the [simultaneous maximizing reductions](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#the-simultaneous-statement-on-a-conjugate-orbit). For every one of the indicated conjugate reductions $x$, $\ln M=V+O(d\ln n)$ and

~~~math
 \boxed{\begin{aligned}
 \Lambda(\mu)&\le e^{-(1/2-\epsilon)V},
 \\ \max_{z\bmod q}|q\mu^{*h}(z)-1|
             &\le q^{-\epsilon/8},\qquad
                   h=\left\lceil(1+\epsilon)\frac{\ln q}{V}\right\rceil .
 \end{aligned}}                                                     \tag{2}
~~~

The first bound approaches the square-root scale. Indeed Parseval gives $\Lambda^2\ge(q/M-1)/(q-1)$ and $M=o(q)$. The second bound gives every residue class, including zero. Before $(1-\epsilon)(\ln q)/V$ steps even the **fraction** of classes reached is at most $q^{-\epsilon+o(\epsilon)}$ by counting words. One may choose fixed $\epsilon$ to retain a fixed positive power of $p$ in (1), or let $\epsilon\to0$ to get the sharp leading constant for the covering time and pointwise mixing time. In both cases $\ln q/V\to\infty$.

The [large sieve on the full group](../2026-12-16/the-multiplicative-cutoff-for-products-of-ordinary-sums-in-varying-fields.md) gives total variation mixing just above the counting threshold and pointwise mixing above twice that threshold. Here the uniform error in (2) comes directly from counting products in each class. Applying just the first line of (2) would again lose a factor close to two.

## Full coverage at the size of one step

A second result works at the much smaller scale of one step. Retain $X,d,D,H,V,\delta$ above and use the [simultaneous prime selection](quotients-of-the-collision-exponents-at-one-prime.md#choosing-the-quotients-and-the-prime) for $a=1,2$ with $`w_1=w_2=\delta V`$. Thus

~~~math
    aV-\delta V\le\ln q_a\le aV-\delta V/2,\qquad q_1q_2\mid p-1 .
~~~

**Theorem 2.** One can retain $`\gg\delta^2\pi_n/D`$ such primes. At every indicated multiplier the following three distributions on their respective cyclic quotients satisfy

~~~math
                 \boxed{\displaystyle
            \max_{z\bmod q_a}|q_a\mu(z)-1|\le e^{-\delta V/8}.}        \tag{3}
~~~

* For $a=1$, project the uniform law on $A$.
* For $a=2$, use the uniform law on the positions $b$ modulo $`\mathop{\mathrm{ord}}_p(x)`$ at which $u+x^b v$ has a collision on distinct residue pairs from $`P_n^+(x)^2`$. Here $`P_n^\pm(x)=\sum_{j=1}^n\{0,x^j\pm x^{-j}\}`$. Project the positions modulo $`q_2`$.
* The same assertion holds with the minus sign, at the same prime.

In particular **every** residue class occurs even at $`q_2`$. These projections can coexist with [large gaps between the actual collision positions](one-palindromic-collision-without-a-prefix-test.md#counting-and-separating-the-same-positions). A representative of a prescribed class need not be close to the origin of the original cycle.

## Counting tuples with no independent entry

All implicit estimates below are uniform. Put $`B_n=n/\sqrt[4]{\ln n}`$. Every fixed power of $\ln(2d)$ is $o((\ln n)^\eta)$ for every $\eta>0$, so $`B_n=o(\delta^j V)`$ for each fixed $j$. We use a counting observation over any number field $F$ of degree at most $d$, always using the maximal order for ideals.

Let $\mathcal U\subset F^\times$ have size at most $`\exp(W+B_n)`$ for some $`0<W\le n`$. Write each fractional principal ideal as
$`(u)=\mathfrak a_u\mathfrak b_u^{-1}`$
in coprime integral ideals. Suppose

~~~math
   \ln N(\mathfrak a_u\mathfrak b_u)\le W+B_n,\qquad
   |\ln|\sigma u||\le n^3\quad\text{at all embeddings}.              \tag{4}
~~~

Let $r\le 100\ln^3(2d)$ be a positive integer. In ordered $r$-tuples allow repetitions and compute multiplicative rank modulo roots of unity. The number of tuples of rank $t$ for which **deleting any one entry preserves the rank** is at most

~~~math
            \boxed{\displaystyle
      \exp\big(\min(t,r/2)W+O(r^2B_n)\big).}                          \tag{5}
~~~

Here and below changing the fixed constant $100$ only changes how large $n$ must be.

First, a fixed principal ideal specifies at most $\exp(O(d\ln n))$ possible entries. Quotients of two choices are units. Their vectors of log absolute values lie in a cube of radius $2n^3$. Distinct vectors are separated in sup norm by $\gg1/(d\ln^3(2d))$ by the [degree bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) applied to a nontorsion quotient. Equal vectors differ only by roots of unity, of which there are at most $2d^2$ by $\varphi(j)^2\ge j/2$.

Choose $t$ basis entries. All other ideals are supported on primes appearing in their numerators and denominators. For any list of $O(rn)$ prime ideals, the number of integral ideals of log norm at most $O(rn)$ supported on the list is $`\exp(O(B_n))`$. Indeed, give the primes of norm at most $\sqrt n$ at most $O(rn)$ choices of exponent each. There are at most $d\sqrt n$ of them. The remaining primes occur at most $O(rn/\ln n)$ times with multiplicity. Counting multisets from $O(rn)$ objects gives log cost $O(rn\ln\ln n/\ln n)$. This proves the $tW$ bound.

For the other bound take the product $\mathfrak J$ of all $r$ numerator and denominator ideals. No prime can occur exactly once, since then the valuation at that prime would separate one entry from the span of the rest. Thus $\mathfrak J=\mathfrak f^2\mathfrak g^3$ in integral ideals, by writing every integer at least two as a sum of twos and threes. For $s=1/2+1/\ln n$ the number of possibilities is at most

~~~math
 e^{sr(W+B_n)}\zeta_F(2s)\zeta_F(3s)
                \le \exp(rW/2+O(rB_n)),
~~~

using $`\zeta_F(u)\le\zeta(u)^d`$ for $u>1$ by the Euler products. The same supported-ideal count bounds all the ways to assign the numerator and denominator ideals. This proves (5).

## The two sets to which the count applies

The ordinary set over $F=\mathbb Q(\alpha)$ consists of the nonzero binary readings of length $n$. By the [ordinary support formula](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) its log size is $V+O(d\ln n)$. At an embedding the absolute values are at most $`n\max(1,|\sigma\alpha|)^n`$. The product of the bounds is $\exp(V+d\ln n)$, less than $p$ even with a factor $2^d$. Thus nonzero readings stay nonzero and distinct readings stay distinct.

For $1\le h=O(1/H)$ take $\mathcal U$ to be the set of **native products** of $h$ such readings. Use $W=hV$ in the range $hV\le n$. These integral values satisfy (4) by multiplication of the bounds and the nonzero integer norm. Each product has multiplicity at most $`\exp(O(hB_n))`$ as an ordered product. Indeed its ideal has log norm at most $h(V+d\ln n)$, so all $h$ factor ideals are supported on $O(n)$ primes. Apply the supported-ideal count and the unit estimate in the proof of (5). The total weight, counting each ordered product, is $M^h=\exp(W+O(hd\ln n))$.

For the collision problem use $F=\mathbb Q(\alpha+\alpha^{-1})$ and the [native slope set](quotients-of-the-collision-exponents-at-one-prime.md#the-second-moment-of-the-exponents) of one sign. It reduces bijectively to the nonzero collision slopes. Its size and the size of the intersection after reduction with any subgroup of index $`I\le T_0=\exp(\sqrt{\ln\ln n})`$ are both $\exp(2V+O(d\ln n))$. Take weight one and $W=2V$. The [height estimate (8) and its proof](the-first-palindromic-collision-at-every-slope.md#why-a-slope-has-only-one-parameter) give $`H_F(u)\le V+O(d\ln n)`$ for each native ratio, with height relative to $F$. As $`H_F(u)=H_F(1/u)`$ bounds the log norm of either ideal in (4), that condition follows. The separate estimates for numerator and denominator are important here.

## The centered moment

Fix $q$ in (1), or one of $`q_1,q_2`$ in Theorem 2. Use $`L=K(\mu_q)`$ in the first case and $`L=K(\mu_{q_1q_2})`$ in the second, writing $`\mu_b`$ here for the roots of unity of order dividing $b$. Sample a uniform degree-one place of $L$ above an $n$-bit prime, followed by a uniformly scaled nonzero homomorphism $\chi$ of the residue group onto $`\mathbb F_q`$. For $`I\le T_0`$ put $`J_I(u)=1`$ when $I\mid p-1$ and the reduction of $u$ is an $`I`$th power, and put it equal to zero otherwise. We only need $I=1$ in Theorem 1.

For an even integer $r$ used below let $`u_1,\ldots,u_r`$ be any tuple from the set under consideration. Its rank and the ranks after arbitrary deletions are the same modulo $`q`$th powers in $K$ as modulo torsion in characteristic zero.

To see this, torsion in $K$ has order prime to $q$ by $q-1>D$. An integral relation modulo torsion can be divided by the gcd of its exponents, still modulo torsion, so a dependent list stays dependent. Suppose a list of $t$ independent entries becomes dependent modulo $`q`$th powers. Among the $q$ multiples of a nonzero relation vector modulo $q$ there are two in the same one of $\lfloor(q/2)^{1/t}\rfloor^t$ equal boxes in $[0,q)^t$. Subtraction gives a nonzero integer vector of sup norm $O(q^{1-1/t})$ whose product is a $`q`$th power. A root in $K$ is nontorsion and has absolute logarithmic height $O(tn^3q^{-1/t})$ by (4). This is impossible since $\ln q/t\gg n^{1/2}$ here and the height is $\gg1/(D\ln^3(2D))$ by the degree bound for units, or at least $(\ln2)/D$ for nonunits. This works simultaneously for all the tuples, since $r=O(\ln^3(2d))$ and $\ln q=n^{1-o(1)}$.

We recall the [law of multiplicative labels (4)–(5)](quotients-of-the-collision-exponents-at-one-prime.md#the-law-for-several-multiplicative-labels). With the event $\mathcal B$ that all $`J_I(u_i)=1`$, the joint label distribution has the following description. Take a uniform linear functional on the span of the classes of the $`u_i`$ modulo $`q`$th powers, evaluate on these classes, and multiply this probability law by $\Pr(\mathcal B)$. The actual joint probabilities including $\mathcal B$ agree with these up to relative error $O(X^{-1/50})$. This follows by using a basis and expressing every remaining class in it. The $`I`$th power tests may be imposed on the whole tuple in the auxiliary extension of degree at most $I^{r+1}$, prime to $q$. In rank zero all labels vanish identically.

For Theorem 1 we use this assertion for $r=2\lceil 8/\epsilon\rceil$. The same proof applies in (1). Indeed $q^{r+1}\le X^{0.0002}$, so the degrees of fields in the splitting tests are at most $Dq^{r+1}$. The tower argument there bounds the log discriminant by at most the degree bound times $q^3 n^{O(1)}$ in addition to the contribution from $K$. The elements used are products of $h$ binary readings, with log positive parts of all conjugate sizes at most $n^2$. Thus the degree and log discriminant are below $X^{1/150}$ as required by the [uniform prime ideal count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md). Its analytic input is [Cureton and Thorner, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2#page=3).

Write $w(u)$ for the native weights above and $N=\sum w(u)$. For a fixed label $z$ define

~~~math
 Z_z=\sum_{u\in\mathcal U} w(u)J_I(u)
                            \left(\mathbf1_{\chi(u)=z}-\frac1q\right).
~~~

We claim, when $W\ge\ln q$, that

~~~math
             \boxed{\displaystyle
 \mathbb E |Z_z|^r\le \exp\left(\tfrac r2(W-\ln q)+o(\delta^3 V)\right)
                                     +O(X^{-1/50})N^r .}             \tag{6}
~~~

Expand the even moment. The label law gives the last error since each product of centered indicators is bounded by one. For the uniform functional, any entry independent of the others has a uniform label independent of the rest, so centering kills the entire term. If the rank is $t$, the absolute expectation is at most $2^r q^{-t}$. Indeed expanding the centered indicators, a subset $J$ of equality tests has probability at most $`q^{-\mathop{\mathrm{rank}}(J)}`$ and carries the factor $`q^{-(r-|J|)}`$. The sum of those two exponents is at least $t$.

Apply (5) to the surviving tuples. Multiplicities and all the counting errors cost $\exp(o(\delta^3 V))$ since $1/H\ll\ln^3(2d)$. The largest exponent over $0\le t\le r$ is bounded by

~~~math
           \min(t,r/2)W-t\ln q\le (r/2)(W-\ln q).
~~~

This proves (6).

## Applying the moment to every class

In Theorem 1 put $W=hV$, with $h$ from (2). Thus $W-\ln q\ge\epsilon\ln q$. Take $r=2\lceil8/\epsilon\rceil$. Markov's inequality in (6), with threshold $Nq^{-1-\epsilon/8}$, and the union bound over all $q$ labels give a failure probability at most

~~~math
   \exp\left((1-3r\epsilon/8)\ln q+o(\delta^3V)\right)
                        +O(X^{-1/50})q^{1+r(1+\epsilon/8)}
                         =o(1).                                     \tag{7}
~~~

Both terms remain negligible after summing over the $d$ conjugates. Since $I=1$, division by $N/q$ gives precisely the second assertion in (2).

For Theorem 2 take $r=2\lceil16/\delta\rceil$. This is in the range of the label law since $H/\delta\to0$. Here $W=aV$ and $`W-\ln q_a\ge\delta V/2`$. The actual mass retained by $`J_I`$ whenever $I\mid p-1$ is at least $\exp(W-O(d\ln n))$ by the native estimates, taking $I=1$ for ordinary sums. Use the threshold $`\exp(W-O(d\ln n))q_a^{-1}\exp(-\delta V/8)`$ with the same lower bound. After summing over labels the first term in (6) costs at most

~~~math
       \exp(\ln q_a-r\delta V/8+o(\delta^3V))=o(1).
~~~

The second costs $X^{-1/50+o(1)}$ since $rV=o(n)$. We may sum over both signs, all $`I\le T_0`$, and all conjugates. For each reduction of index $`I\le T_0`$, the retained slopes are exactly those in $\langle x\rangle$, and $\chi(x^b)=b\chi(x)$ with $\chi(x)\ne0$. Thus the result for slope labels gives (3) for the positions. The simultaneous prime selection cited above permits this additional $o(1)$ conditional failure probability for each pair of quotient primes. This proves Theorem 2.

## The spectrum of the ordinary walk

For the first assertion of (2) we can take a longer moment since only **one product** needs a splitting test. Let $s=2\lceil 2\ln q/(\epsilon V)\rceil$ and $\mathcal U$ be the native nonzero ordinary readings. Put $`e_q(y)=\exp(2\pi i y/q)`$. Then

~~~math
 \mathbb E\left|M^{-1}\sum_{u\in\mathcal U} e_q(\chi(u))\right|^s
        \le \exp(-sV/2+o(\delta^3 V))+O(X^{-1/50}).                   \tag{8}
~~~

Indeed the expansion tests one ratio of two products of $s/2$ readings. If this ratio is nontorsion, it is not a $`q`$th power by the height argument above, and its label is uniform up to relative error $O(X^{-1/50})$ by the one-variable law. Its expected character is therefore $O(X^{-1/50})$. For a torsion ratio the whole tuple has a relation with all exponents equal to $1$ or $-1$. Deleting any one entry preserves the rank. Apply (5) with $W=V$ and $s$ in place of $r$, then divide by $M^s$. This proves (8), since $s=O(1/H)$.

For any fixed $j\ne0$ modulo $q$, the random scale makes $j\chi$ have the same law. Markov's inequality and the union bound over these $j$ now cost at most

~~~math
     q\exp(-s\epsilon V+o(\delta^3 V))
       + O(q X^{-1/50})\exp(sV/2)=o(1).
~~~

Here $sV/2\le 2\ln q/\epsilon+V\le(2/10^5+o(1))\ln X$. Again the estimate survives summation over conjugates.

## Retaining a large quotient at the selected prime

In Theorem 1 average first over rational primes splitting completely in $K$ in the stated interval. There are $`(1+o(1))\pi_n/D`$ of them. Let $J$ count the prime divisors of $p-1$ in (1). The same prime count in $`K(\mu_q)`$ and $`K(\mu_{qq'})`$ for distinct quotient primes gives

~~~math
        \mathbb E J=\ln16+o(1),\qquad
        \mathbb E J^2=(\ln16)^2+\ln16+o(1).
~~~

Indeed all these primes are unramified in $K$, so the two relative degrees are $q-1$ and $(q-1)(q'-1)$ by total ramification at the separate primes. The relative errors in the prime count are uniform, and $`\sum_{q\ \text{in (1)}}1/(q-1)=\ln16+o(1)`$ by Mertens' theorem. Cauchy–Schwarz gives $\Pr(J>0)\ge\ln16/(1+\ln16)-o(1)>0.7$.

For a specified $q$ dividing $p-1$, (7) and (8) excluded only a uniform $o(1)$ fraction conditionally on splitting in $`K(\mu_q)`$. The conditions on all labels and all frequencies are scale independent. They are also independent of the choice of place once imposed on every conjugate. Thus summing the failures with weights $(1+o(1))/(q-1)$ excludes only $o(1)$ of the primes split in $K$. More than half of the split primes admit a good quotient. The [joint orders construction](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#the-simultaneous-statement-on-a-conjugate-orbit) retains at least $`\pi_n/(2D)`$ primes. Intersecting leaves $`\gg\pi_n/D`$ as required. This proves Theorem 1.

## What growth would still require

For fixed $\epsilon$, these cyclic graphs have order at least a fixed power of $p$. Their nontrivial normalized eigenvalues tend uniformly to zero, yet under failure their diameters tend to infinity. Indeed $`M^k<q`$ whenever $`k<(1-o(1))\ln q/V`$. In particular a proof of bounded diameter at **one** quotient in (1) for every eligible multiplier at every sufficiently large prime admitting such quotients would give uniform growth, even allowing the choice of quotient to depend on the multiplier. This follows since the same proof excludes failures simultaneously at all the divisors in (1) on the retained primes, and the counting lower bound also holds for all of them.

The missing estimate is a bound on the number of steps independent of $H$. Neither the nearly optimal pointwise mixing at a growing number of steps nor coverage at the smaller one-step scale yields that bound.

## An unconditional family of binary walks

The mixing calculation itself needs no assumption on the infimum of the log measures. Here is an unconditional version. Take **any fixed real algebraic integer** $`1<\theta\le2`$ with all its other conjugates of modulus at most one. Let $K$ now be its splitting field, let $1/\ln\ln n\le\epsilon\le1/4$, and use $\beta$ and (1) as before. Choose an integer $m$ so that

~~~math
       \frac{n}{(\ln\ln n)^5}\le V=m\ln\theta
                              \le\frac{\beta}{100}\ln X .            \tag{9}
~~~

Use only the first $m$ powers in the definition of $Y$. At a positive proportion of the $n$-bit primes there is a $q$ as in (1), and for each conjugate reduction $x$ both estimates in (2) hold with this $V$. The proportion may depend on $\theta$. In particular this gives a walk with all integers from $1$ through $2^m-1$ as steps before projection when $\theta=2$.

For clarity, the scalar count follows directly. The interval $[0,1/(\theta-1)]$ is the union of its two images under $y\mapsto(y+i)/\theta$, $i=0,1$. Its distinct length-$`m`$ cylinders, each of relative length $\theta^{-m}$, must therefore number at least $\theta^m$. Their translations are precisely the binary readings divided by $\theta^m$. The upper count follows by the integral norm packing bound in the box of conjugate radii $`m\max(1,|\sigma\theta|)^m`$, as in the [signed count for directions](abel-and-moving-averages-of-secant-directions.md#why-late-increases-cannot-change-the-upper-limit). Thus $`\ln M=V+O_\theta(\ln n)`$, and distinct readings remain distinct at all the reductions by the norm bound. The orders exceed $n$ for large $n$. For $`\theta<2`$ use $`\ln|N(\theta^i-1)|\le i\ln\theta+O_\theta(1)`$ through $i=n$. For $\theta=2$ we may discard a possible prime $2^n-1$, since no smaller positive exponent can give a multiple of an $n$-bit prime.

Here are the uniformity checks for this application. The supported-ideal count and (5) work for any $`r,h\le C_\theta(\ln\ln n)^5`$, since every fixed power of $\ln\ln n$ is absorbed by the saving from $\ln n$. All the errors from (5) and ordered multiplicities are $o(\epsilon^3 V)$. The centered moment has $r=2\lceil8/\epsilon\rceil$, the character moment has $s=2\lceil2\ln q/(\epsilon V)\rceil$, and (9) ensures $`h,r,s=O_\theta((\ln\ln n)^5)`$. The bounds on $q^{r+1}$ and the field discriminants are unchanged. In (8) the error after the union bound still tends to zero since $`sV/2\le 2\ln q/\epsilon+V<0.001\ln X`$. The same prime selection by the second moment of $J$ now gives the claim without the intersection with any maximizing family. This proves the unconditional version.
