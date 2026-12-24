# Capturing the whole Abel profile at one prime

## The comparison

Take the [ordinary binary row and its reference point](the-full-binary-row-at-one-prime-for-every-collision-test.md#a-finite-graph-of-first-collisions-and-counts). At an $n$-bit prime $p$ let $x$ run over the elements of order at least $n$. Use

~~~math
  A_v(x)=\sum_{i=0}^{v-1}\{0,x^i\},\qquad
  q(x)=\max\{v\le n:|A_v(x)|=2^v\}.
~~~

For $y\ge1$ form

~~~math
  V_{p,v}(y)=\max\left\{\frac1{\ln2},\quad
                \max_{q(x)\lt y}\frac{(1-q(x)/y)v}{\ln|A_v(x)|}\right\},
  \qquad V_p=V_{p,n}.
~~~

An empty inner list contributes nothing. Use natural logs throughout. On the algebraic side use the [first signed relation degree and ordinary rate](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error) of a nontorsion algebraic unit $\alpha$,

~~~math
  q(\alpha)=\min\{\deg f:f\ne 0,\ f(\alpha)=0\},\qquad
  h(\alpha)=\lim_{v\to\infty}\frac{S_v(\alpha)}v,
  \qquad S_v(\alpha)=\ln\left|\sum_{i=0}^{v-1}\{0,\alpha^i\}\right|.
~~~

In the minimum take nonzero polynomials with coefficients in $`\{-1,0,1\}`$ vanishing at $\alpha$, and use infinity if none exist. Include the same reference point in the envelope

~~~math
  W(y)=\max\left\{\frac1{\ln2},\quad
            \max_{q(\alpha)\lt y}\frac{1-q(\alpha)/y}{h(\alpha)}\right\}.
~~~

Write

~~~math
  G_p(u)=\ln\big((\ln2)V_p(e^u)\big),\qquad
  G(u)=\ln\big((\ln2)W(e^u)\big).
~~~

Both functions are continuous and nondecreasing from zero. Indeed only finitely many candidates enter on a bounded interval and each new candidate starts at zero before taking the maximum with the reference. The Abel integrals are

~~~math
  F_p(\sigma)=\sigma\int_0^\infty e^{-\sigma u}G_p(u)\,du,\qquad
  F(\sigma)=\sigma\int_0^\infty e^{-\sigma u}G(u)\,du\qquad(\sigma>0).
~~~

The [formula for the first integral](the-full-binary-row-at-one-prime-for-every-collision-test.md#an-exact-abel-integral-and-the-reverse-implication) computes it from the winning first collision lengths alone.

**Theorem.** For large $n$ and rational $(\ln n)^{-1/2}\le\eta\le1/8$, one can select a single $n$-bit prime $p=p(n,\eta)$ by integer comparisons on two shorter prefixes. For some absolute $c>0$, put

~~~math
               U=c\eta\ln n/\ln\ln n .
~~~

Then

~~~math
 \boxed{\begin{aligned}
     \sup_{0\le u\le U}|G_p(u)-G(u)|&\le\eta,
     \\ |F_p(\sigma)-F(\sigma)|&\le\eta+
            O\big(e^{-\sigma U}\ln\ln n\big)
                               &&(\sigma\ge1/\ln n).
 \end{aligned}}                                                     \tag{1}
~~~

In particular the absolute error in the integral tends to zero for a suitable choice $\eta\to0$ whenever

~~~math
         \frac{\sigma\ln n}{(\ln\ln n)\ln\ln\ln n}\longrightarrow\infty .
~~~

For instance let $a$ be the larger of $(\ln n)^{-1/2}$ and the inverse square root of the displayed ratio. Take any rational in $[a,2a]$.

There is a stronger comparison on many bit lengths. Put $`n_j=\lceil\exp(2^j)\rceil`$. For a set of $j$ of lower density at least $1/2$, using $`n=n_j`$ and $\eta=1/8$, there is an absolute $b>0$ such that

~~~math
 \boxed{\begin{aligned}
     \sup_{0\le u\le b\ln n}|G_p(u)-G(u)|&\le1/8,
     \\ \sup_{\sigma\ge1/\ln n}|F_p(\sigma)-F(\sigma)|&\ll1 .
 \end{aligned}}                                                     \tag{2}
~~~

In both statements at least $2^n\exp(-n^{1/4})$ primes have the indicated bounds. The selection rule below need not recognize the set of indices in (2).

## Choosing the prime without using the full count

Set $w=\lfloor\sqrt n\rfloor$, $l=n-\lceil n^{3/4}\rceil$ and

~~~math
                       V_w(y)=\max_{p} V_{p,w}(y)
~~~

over the $n$-bit primes. For each prime test integers $4\le r\le\lfloor n^{1/16}\rfloor$. It passes at $r$ when at every $y\in[1,r]\cap n^{-1}\mathbb Z$,

~~~math
       V_{p,w}(y)\ge\frac{V_w(y)}{1+\eta/3},\qquad
       V_{p,l}(y)\le(1+\eta/3)V_w(y).                               \tag{3}
~~~

Take the least prime passing at the largest attainable $r$. For an empty list take the least $n$-bit prime. Only collisions before $r$ matter. Each comparison is between logarithms of integers multiplied by rational coefficients and is decided by integer powers.

We show that any prime passing at $r$ satisfies

~~~math
                 |G_p(u)-G(u)|\le\eta
                          \qquad(0\le u\le\ln r).                    \tag{4}
~~~

For existence, define a cost using a Stieltjes integral,

~~~math
      K(r,\eta)=\ln r+\frac1\eta\int_0^{\ln r} u\,dG(u).
~~~

We will prove

~~~math
   K(r,\eta)\le(\ln n)/1000\quad\Longrightarrow\quad
       \#\{p:\ p\text{ passes at }r\}\ge2^n\exp(-n^{1/4}).            \tag{5}
~~~

The rule (3) does not use this cost.

## Bounds for the two prefixes

Write $H=\ln M(\alpha)$. By the [rate bounds (3) and the following paragraph](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error), for $q(\alpha)\lt r$ we have

~~~math
    d=[\mathbb Q(\alpha):\mathbb Q]\le r,\qquad
    H\le\tfrac12\ln r,\qquad h(\alpha)\gg(\ln r)^{-3},\qquad
    0\le S_v(\alpha)-vh(\alpha)\ll d\ln(2v).
~~~

For the bound on $H$, the Mahler measure of a signed polynomial is at most its coefficient two-norm. In particular $G(u)\le3\ln(e+u)+O(1)$ for every $u\ge0$.

Every candidate with $q(x)\lt r$ lifts on the $w$ sites to one of these units, with $q(\alpha)=q(x)$. Indeed the [short collision argument](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#short-collisions-lift-exactly) only needs $`2r^2<n`$ to rule out a cyclotomic factor and

~~~math
                       wH+d\ln w<\ln p
~~~

for equality of the two partitions. The same equality holds at every allowed reduction of any such unit. In particular $`V_w\le W`$ on $[1,r]$.

We record a simultaneous realization fact. Take a finite list of these units with

~~~math
                   \sum_i\ln d_i\le(\ln n)/16.
~~~

At least $2^n\exp(-o(n^{1/4}))$ primes in the interval admit reductions of every unit on the list with orders at least $n$. Indeed the field generated by the list has degree $`N\le\prod_i d_i\le n^{1/16}`$. Every conjugate of every unit has modulus at most two by the signed relation. For a nonempty list of size $a=O(\ln n)$, a linear combination with coefficients in $`\{0,\ldots,N^2\}`$ separates the embeddings. For each pair of embeddings some coefficient has at most one bad value after fixing all others, and there are fewer than $N^2$ pairs. This integral primitive element has conjugates of modulus at most $2aN^2$. Its power basis gives

~~~math
                \ln(|\Delta_E|N^N)\ll N^2\ln(4aN)=o(n^{1/4})
~~~

for the field $E$. Use the [degree-one prime ideal argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) with $X=2^n$ and the identity extension $E/E$. In [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) the relative errors at $X$ and $X/2$ tend uniformly to zero. Even with an exceptional zero the difference of main terms is at least $X\exp(-o(n^{1/4}))$. Discard $O(N\sqrt X)$ ideals of higher residue degree and divide by $N$. Only polynomially many primes divide the product of the nonzero norms of $`\alpha_i^j-1`$ for $i\le a$, $`1\le j<n`$, since each log norm is at most $`d_i\ln2+jH_i`$. The empty list uses the prime number theorem.

In particular every single unit under consideration occurs. Its relative rate error at $w$ is $O(r(\ln r)^3\ln(2w)/w)=O(n^{-1/3})$. Thus

~~~math
                     (1-O(n^{-1/3}))W(y)\le V_w(y)\le W(y)
                          \qquad(1\le y\le r).                       \tag{6}
~~~

For the longer prefix we can bound the other direction simultaneously for all units at almost all primes. For each unit choose one word for each of the $`R=\exp S_l(\alpha)`$ distinct readings on $l$ sites. At a prime with a reduction giving fewer than $R/2$ distinct readings, at least $R$ ordered pairs of different chosen words agree, by Cauchy–Schwarz. Each such pair can agree at only $O(\ln n)$ primes in the interval, since its nonzero difference has log absolute norm at most $lH+d\ln l$. Thus at most $O(R\ln n)$ primes are bad for this unit, even allowing any choice of reduction. There are at most $r3^{r+1}$ possible units. Since $R\le2^l$, outside a set of at most $`2^n\exp(-c_1 n^{3/4})`$ primes, all the candidates satisfy

~~~math
                     \ln|A_l(x)|\ge l h(\alpha)-\ln2 .
~~~

Here $`c_1>0`$ is absolute. By (6), all those primes pass the second test of (3).

For any prime passing both tests, concatenation and monotonicity give

~~~math
       \frac{V_{p,w}(y)}{1+w/n}\le V_p(y)\le \frac{n}{l}V_{p,l}(y).
~~~

Combining with (6) gives $`|\ln(V_p/W)|\le\eta/2`$ on the mesh for large $n$. Between mesh points use monotonicity of both functions. Each positive trial in $W$ has derivative $q/(y^2h)\ll(\ln r)^3$ and $W\ge1/\ln2$, so the variation of $\ln W$ on a mesh interval is $O((\ln r)^3/n)$. This proves (4).

## Selecting only the necessary units

Take $\delta=\ln(1+\eta/6)\ge\eta/12$. For each positive integer $i$ with $i\delta\le G(\ln r)$ choose the earliest $`u_i`$ at which $`G(u_i)=i\delta`$ and one unit attaining that level. Its degree satisfies $`d_i\le q(\alpha_i)<e^{u_i}`$. If the list is nonempty, charge each $`u_i`$ except the last to the increase on $`[u_i,u_{i+1}]`$. This gives

~~~math
       \sum_i\ln d_i\le\sum_i u_i
                \le\ln r+\delta^{-1}\int_0^{\ln r}u\,dG(u)
                \le12 K(r,\eta).
~~~

Under (5) the list therefore has simultaneous reductions at the stated scale. At every such prime the short count for the most recent level, or the reference before the first level, gives

~~~math
                V_{p,w}(y)\ge (1-O(n^{-1/3}))e^{-\delta}W(y)
                                    \qquad(1\le y\le r)
~~~

because each trial is nondecreasing. This implies the first test of (3). Removing the exceptional primes for the second test proves (5).

## The tail of the integral

At every prime and every $u\ge0$ one has

~~~math
                           G_p(u)\le G(2\ln n)+O(1).                \tag{7}
~~~

Indeed for a sufficiently small rate $`s=\ln|A_n(x)|/n`$ the row misses a residue. The [full binary coverage theorem (1)](full-binary-coverage-at-the-degree-threshold-for-every-multiplier.md#a-missing-residue-at-the-original-length) supplies a nontorsion unit with $H\le s$ and degree at most $n$. At $v=\lfloor n^2/2\rfloor$ the packing bound $`S_v\le v H+O(n\ln(2v))<v\ln2`$ gives $`q(\alpha)<n^2/2`$. Thus $1/s\le1/H\le2W(n^2)$ since $h\le H$. Higher rates already give an absolute bound.

For (1) take $r=\lceil e^U\rceil$. The bound on $G$ gives $`K(r,\eta)\le\ln r\,(1+G(\ln r)/\eta)\le(\ln n)/1000`$ with $c$ small enough. This proves the first estimate by (4)–(5). For the second, on $u\ge U$ use (7) and $G(u)\le3\ln(e+u)+O(1)$. Under the exponential density conditioned on this tail, the mean of $u$ is $U+1/\sigma\le U+\ln n$. Jensen gives the claimed error.

For (2) put $`\Delta_i=G(2^{i+1})-G(2^i)`$ for $i\ge0$. Since $`\sum_{i=0}^M\Delta_i\ll M+1`$, the quantities

~~~math
                    H_j=\sum_{i\ge0}2^{-|i-j|/2}\Delta_i
~~~

have bounded averages on initial intervals. Indeed for $0\le j\le M$ sum first over $i\le2M$ using the geometric series, then use $`\Delta_i\ll i+1`$ for the tail. Thus $`H_j\le C_0`$ on a set of lower density at least $1/2$ for an absolute $`C_0`$. Fix such a large $j$, take $`n=n_j`$ and choose a sufficiently large fixed integer $a$. Use $r=\lfloor\exp(2^{j-a})\rfloor$. Then

~~~math
      \int_0^{\ln r}u\,dG(u)\le G(1)+
               \sum_{0\le i\lt j-a}2^{i+1}\Delta_i
                      \le G(1)+2^{j+1-a/2}H_j .
~~~

Thus (5) applies with $\eta=1/8$ and yields the first part of (2) with $b=2^{-a-1}$.

On $u\ge b\ln n$, both functions are at least $G(b\ln n)-1/8$ by (4) and monotonicity. By (7), $`G_p(u)`$ exceeds this lower bound by at most $O(1)$, since $G(2\ln n)-G(b\ln n)$ is bounded by a fixed multiple of $`H_j`$. The same holds for $G(u)$ up to $u=2^{j+2}$. Beyond that point the additional contribution of $G$ to the integral is at most

~~~math
                \sum_{i\ge j+2}e^{-\sigma 2^i}\Delta_i
                    \le C_0\sum_{v\ge2}e^{-2^{v-1}}2^{v/2}=O(1)
~~~

for $\sigma\ge1/\ln n$. This proves (2). The comparison transfers the problem of bounding the integral to these primes. It leaves the absolute bound on the integral open.
