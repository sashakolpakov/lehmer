# Ordinary subset growth from the residual roots of one shortest collision

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_j`$ for the number of ordinary binary subset sums of $`1,x,\ldots,x^{j-1}`$ and $`g=(\ln Y_n)/n`$. Two different words with equal sums give a nonzero signed difference polynomial. Remove its initial monomial and make its leading coefficient positive. Let $`s`$ be the least degree of such a polynomial among collisions of the first $`n`$ powers. Thus $`Y_s=2^s`$ and $`1\le s<n`$. If there are no collisions then $`Y_n=2^n`$.

At each of any finite set of auxiliary primes $`\ell`$, choose one or more collision polynomials and take the monic gcd $`C_\ell`$ of their reductions modulo $`\ell`$. The same shortest collision can be used at every prime. Different collections at different primes also work. For each order $`t`$ of a root of $`C_\ell`$ in $`\overline{\mathbb F}_\ell`$, write $`u_{\ell,t}`$ for the largest root multiplicity at that order. Put

~~~math
 K_\ell=\sum_t\varphi(t)u_{\ell,t}.
~~~

This counts how many roots there would be if every primitive root of each occupied order were included up to the largest observed multiplicity. We take $`K_\ell=0`$ for a constant gcd.

**Theorem.** Fix $`D>0`$. On a density-one set of ambient primes, uniformly over eligible multipliers and choices of collision rows, the following implication holds for sufficiently large $`s`$.

~~~math
 \sum_{\ell:\,K_\ell\le Ds}\ln\ell
      \ \ge\ \frac{D^2}{20}(\ln s)^2\ln\ln s
 \qquad\Longrightarrow\qquad Y_n>\exp(n/55).                           \tag{1}
~~~

A single auxiliary prime meeting both inequalities suffices. The shortest word may have arbitrarily many nonzero terms and irreducible factors. A constant gcd at any one prime by itself suffices on this density-one set, without the lower bound on $`s`$.

At every sufficiently large ambient prime (1) holds if there is some $`m\le n/(\ln n)^2`$ with $`Y_m\le 2^{m/2}`$. In both statements the bound concerns the ordinary subset sums at the original width $`n`$.

## Recovering a factor of measured degree

Suppose $`g\le1/55`$. On the density-one set the simultaneous lifting theorem gives a monic irreducible polynomial $`P`$ of a nontorsion unit such that $`P(x)=0\bmod p`$, $`H=\ln M(P)<3/160`$, and $`P`$ divides every collision difference at width $`n`$ over the integers. One may use that theorem with $`t=1/2`$, one block and digit bound one, since $`(\log_2 3)/55<1/2`$. In particular $`d=\deg P\le s`$ and $`\bar P\mid C_\ell`$ at every chosen prime. This rules out constant gcds. [Simultaneous lifting of collision differences](simultaneously-lifting-all-bounded-digit-collisions-at-a-slow-prime.md)

At a complex root $`\alpha`$ of $`P`$ all $`2^s`$ binary sums of width $`s`$ are distinct, since an equality there descends to equality at $`x`$. Put $`H_0=3/160`$. For $`s\ge2`$ define

~~~math
       d_*(s)=\frac{(s-1)(\ln2-H_0)}{\ln(1+\sqrt{2s})}.
~~~

We have

~~~math
       2^{s-1}\le (1+\sqrt{2s})^d e^{(s-1)H},\qquad d>d_*(s).          \tag{2}
~~~

For each embedding $`\sigma:\mathbb Q(\alpha)\hookrightarrow\mathbb C`$ put $`R_\sigma=\max(1,|\sigma\alpha|)^{s-1}`$. On the real $`d`$-dimensional space of embedding vectors, with conjugate entries paired, use the norm

~~~math
             \|z\|^2=\frac1d\sum_\sigma |z_\sigma/R_\sigma|^2 .
~~~

Every nonzero algebraic integer in this field has absolute norm at least one. Since $`\prod_\sigma R_\sigma=e^{(s-1)H}`$, the arithmetic-geometric mean inequality gives distance at least $`\eta=e^{-(s-1)H/d}`$ between distinct embedded integers. Let $`Z`$ be the embedding vector of the sum with independent fair bits. Its centered second moment is

~~~math
 \mathbb E\|Z-\mathbb E Z\|^2
      =\frac1{4d}\sum_{\sigma}\sum_{i=0}^{s-1}
             \frac{|\sigma\alpha|^{2i}}{R_\sigma^2}\le s/4.
~~~

By Markov's inequality at least $`2^{s-1}`$ distinct points lie within radius $`\sqrt{s/2}`$ of the mean. The open balls of radius $`\eta/2`$ about these points are disjoint and fit in the concentric ball of radius $`\sqrt{s/2}+\eta/2`$. Comparing volumes gives $`2^{s-1}\le(1+\sqrt{2s}/\eta)^d`$. Since $`\eta\le1`$, this proves (2).

## A finite inequality for the auxiliary primes

For $`s\ge2`$, $`k\ge1`$, take the primes $`q`$ satisfying $`q-1\ge2k`$ in increasing order. Define $`B(s,k)`$ as the sum of the largest $`k`$ among the first $`k+\lfloor2\ln s/\ln(2k)\rfloor`$ of these primes. Write $`v_+=\max(v,0)`$. Under the preceding slow-growth assumption there is a finite inequality for every $`k`$,

~~~math
 \sum_\ell \ln\ell\left(\frac{k d_*(s)}{K_\ell}-1\right)_+
         \ \le\ \ln(sk)+2H_0 B(s,k).                                   \tag{3}
~~~

At one order $`t`$ write $`b_{t,j}`$ for the number of primitive roots of that order occurring with multiplicity at least $`j`$ in $`\bar P`$. Since $`\bar P\mid C_\ell`$, only layers $`j\le u_{\ell,t}`$ can contribute. Cauchy–Schwarz gives

~~~math
       \sum_{t,j}\frac{b_{t,j}^2}{\varphi(t)}
            \ge \frac{(\sum_{t,j}b_{t,j})^2}{K_\ell}
            =\frac{d^2}{K_\ell}.
~~~

The powered-discriminant bound with precision one, summing layers at each prime before taking the positive part, gives $`\sum_\ell\ln\ell\,(kd/K_\ell-1)_+\le\ln(dk)+2H\sum_q q`$. Its proof only needs the chosen powered polynomials $`P^{[q]}`$ to have simple roots. Different powers have disjoint conjugate sets by their different positive absolute logarithmic heights. [Discriminant bound via root-set intersections](a-mahler-bound-from-overlapping-residual-root-sets-without-symmetry.md#counting-ordered-pairs-of-powered-roots)

Call a prime $`q`$ bad if two distinct conjugates have equal $`q`$th powers. Their quotient then has exact order $`q`$. For any starting conjugate there is another one with this property, since the Galois group acts transitively and preserves that order. For any nonempty finite set of distinct bad primes, walk from one conjugate to another, using a quotient of order $`q`$ at the step for $`q`$. The quotient of the terminal and initial conjugates has exact order $`M=\prod_q q`$, since it is the product of roots of unity of pairwise coprime orders. All of its Galois conjugates are ratios of two distinct conjugates of $`\alpha`$. Thus

~~~math
                    \prod_q(q-1)=\varphi(M)\le d(d-1).
~~~

In particular there are at most $`\lfloor2\ln s/\ln(2k)\rfloor`$ bad primes with $`q-1\ge2k`$, using $`d\le s`$. This also holds when there are no bad primes. Hence $`k`$ good primes can be selected with $`\sum_q q\le B(s,k)`$. Substitution of (2) proves (3).

Now take $`k=\lceil 2Ds/d_*(s)\rceil`$. Each summand with $`K_\ell\le Ds`$ has coefficient at least one in (3), and $`k\sim D\ln s/(\ln2-H_0)`$. For fixed $`D>0`$ the bound on the number of bad primes is $`o(k)`$. Excluding primes below $`2k+1`$ also skips $`o(k)`$ indices by the prime number theorem. Since the sum of the first $`j`$ primes is asymptotic to $`j^2\ln j/2`$, we get

~~~math
 B(s,k)\le \left(\frac{D^2}{2(\ln2-H_0)^2}+o_D(1)\right)
                    (\ln s)^2\ln\ln s .
~~~

The term $`\ln(sk)`$ in (3) has smaller order. Consequently, under slow growth, the upper limit of the qualifying sum divided by $`D^2(\ln s)^2\ln\ln s`$ is at most $`H_0/(\ln2-H_0)^2<1/20`$, using $`H_0=3/160`$ and $`\ln2>0.69`$. This proves (1). [Prime number theorem](https://dlmf.nist.gov/27.12)

## An all-prime lifting condition

Assume $`Y_m\le2^{m/2}`$ and $`m\le n/(\ln n)^2`$. Choose a normalized width-$`m`$ signed collision and an irreducible factor $`P`$ vanishing at $`x`$ modulo $`p`$. Its extreme coefficients are units, $`d<m`$ and $`H\le(\ln m)/2`$ by the squared coefficient norm. It cannot be cyclotomic for large $`n`$. Otherwise its order $`t`$ would be at least $`n`$, since the order of $`x`$ divides $`t`$, and $`\varphi(t)\ge t/(1+\log_2t)\gg n/\ln n`$. The elementary totient bound follows by ordering the distinct prime factors and using that the $`j`$th is at least $`j+1`$.

For a signed difference at width $`j`$, any nonzero value at $`\alpha`$ has absolute norm at most $`j^d e^{(j-1)H}`$. A modular zero makes this norm divisible by $`p`$. At $`j=m`$ its logarithm is $`O(m\ln m)=o(n)`$, so the width-$`m`$ partitions agree. The native binary atom estimate gives $`I(H)\le(\ln 2)/2`$, where

~~~math
 v=\sqrt{1-e^{-2H}},\qquad
 I(H)=\tfrac12\big((1+v)\ln(1+v)+(1-v)\ln(1-v)\big).
~~~

Here $`I`$ is increasing and $`I(H)\ge(1-e^{-2H})/2`$ by the even-power series in $`v`$. Thus $`I(\ln2)\ge3/8>(\ln2)/2`$, and $`H`$ is below $`\ln2`$ by a fixed margin. Since $`d\ln n=o(n)`$, the norm bound at $`j=n`$ is now below $`p`$ as well. All the width-$`n`$ collisions lift to this one $`P`$. Consequently $`I(H)\le g`$. At $`H=3/160`$, the lower bound on $`I(H)`$ is at least $`H-H^2>1/55`$, so $`g\le1/55`$ implies $`H<3/160`$. This supplies every input to (2)–(3) at the ambient prime. [Native largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the full ordinary growth problem, sufficiently many auxiliary primes with a small $`K_\ell`$ have not been established for general multipliers. The criterion tests collision data and permits the prime characteristics, orders and sets of occupied primitive roots to vary with the input.
