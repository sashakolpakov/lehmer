# The first bit length of a run and an oscillating Abel average

There are two limits here. At a fixed stride we let the bit length increase. We can then compare the upper and lower Abel limits as the stride increases. If uniform exponential growth fails, the ratio of these limits is asymptotic to $k/(\mathrm e\ln k)$. The possibly very small size of the underlying counts cancels in this ratio.

## A series defined entirely by prime fields

Take an integer $k\ge68$. At an odd prime $p$ of bit length $n=\lceil\log_2 p\rceil$, a nonzero multiplier $z$ **fails** when every signed word with

~~~math
             \sum_{i=0}^{kn-1}b_i z^i=0,\qquad b_i\in\{-1,0,1\}
~~~

also satisfies $\sum_{j=0}^{n-1} b_{kj}z^{kj}=0$. A [run](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#the-finite-problem-with-a-longer-search) of length $s$ at $x$ means that $x,x^k,\ldots,x^{k^{s-1}}$ all fail and $x^{k^s}$ has order at least $n$.

Let $a_k(n)$ be the largest $k^{s-1}$ over all runs of positive length at all primes of bit length $n$. Set $a_k(n)=0$ if there are none. This is a finite test since $k^s<n$ in any run. Define

~~~math
      A_k(t)=(1-e^{-t})^2\sum_{n\ge1}a_k(n)e^{-nt}\qquad(t>0).
~~~

**Theorem 1.** Write $h$ for the infimum of positive log Mahler measures of algebraic units. If $kh\ge\ln2$ then $A_k$ is identically zero. If $kh<\ln2$ then both the lower and upper limits as $t\downarrow0$ are positive and finite. As $k\to\infty$ through strides satisfying $kh<\ln2$,

~~~math
 \boxed{\displaystyle
       \frac{\limsup_{t\downarrow0} A_k(t)}
            {\liminf_{t\downarrow0} A_k(t)}
                    =(1+o(1))\,\frac{k}{\mathrm e\ln k}.}            \tag{1}
~~~

Consequently even the **existence** of the ordinary Abel limit at one sufficiently large fixed stride would prove uniform exponential growth. More generally, a fixed bound on the ratio along an unbounded sequence of strides suffices, interpreting $0/0$ as one. No such bound has been established. The series has nonnegative coefficients before normalization. Positivity by itself allows the oscillation in (1).

## The width that fixes the scale

For an algebraic unit or a residue $y$, let $S_v(y)$ be the log number of binary sums on $1,y,\ldots,y^{v-1}$. Put $u=(\ln2)/k$. Define $w=w_k$ to be the **least** positive integer $v$ such that a nontorsion algebraic unit $\beta$ satisfies

~~~math
        S_v(\beta)\lt vu,\qquad X^{k^2}-\beta
                     \ \text{irreducible over }\mathbb Q(\beta).    \tag{2}
~~~

Use $w=\infty$ for an empty set. For any fixed $v$ this is a finite search. A collision is necessary, so after removing a power of $X$ the minimal polynomial divides one of finitely many nonzero signed polynomials of degree below $v$ with nonzero constant term. Both tests are exact, including $B_v(\beta)^k<2^v$ for $B_v=\exp S_v$. There is no known finite stopping rule for the search over $v$ in the empty case.

The [binomial irreducibility criterion of Capelli](https://bibliotekanauki.pl/articles/1359644.pdf#page=1) says that over a field of characteristic zero, $X^m-\beta$ is reducible precisely if $\beta$ is a $`q`$th power for some prime $q\mid m$, or if $4\mid m$ and $\beta$ is $-4$ times a fourth power. Hence (2) gives irreducibility at every exponent $k^j$ for $j\ge1$.

We have $w<\infty$ exactly when $h<u$. Indeed the [Gaussian and binary volume estimates](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) give, for any nontorsion algebraic unit $\beta$ with $S_v(\beta)/v<u$,

~~~math
          0\lt H_\beta=\ln M(\beta)\le S_v(\beta)/v\lt u,\qquad
                       S_m(\beta)\ge mH_\beta\quad(m\ge1).            \tag{3}
~~~

For the converse take a unit of smallest positive log measure up to a degree bound large enough to give $H_\beta<u$. The [root product argument and embedding boxes](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#counting-distinct-values-before-excluding-primes) give the irreducibility and $S_v(\beta)\le vH_\beta+O_\beta(\ln(2v))$. Also $w>k$ whenever finite, since there are at least two binary sums.

**Theorem 2.** Assume $w<\infty$. There is a number $\epsilon_k>0$, tending to zero as $k\to\infty$ through these strides, such that at all sufficiently large bit lengths $n$ depending on $k$, simultaneously for all $s\ge1$,

~~~math
 \boxed{\begin{aligned}
   n\le(w-1)k^{s-1}
       &\quad\Longrightarrow\quad \text{no run of length }s,
   \\ n\ge(1+\epsilon_k)w k^{s-1}
       &\quad\Longrightarrow\quad \text{a run of length }s
                   \text{ at a positive proportion of the primes}.
 \end{aligned}}                                                        \tag{4}
~~~

The positive proportion can depend on $k$. The same primes work simultaneously for all the indicated lengths. In particular if $N_s$ is the first bit length supporting a run of length $s$, then for all sufficiently large $s$,

~~~math
            (w-1)k^{s-1}\lt N_s\le\lceil(1+\epsilon_k)w k^{s-1}\rceil .
~~~

This follows since $N_s>k^s$. The relative width of the uncertainty interval tends to zero with $k$. The upper and lower estimates use the same binary threshold, although the upper construction has to control **signed** relations.

## Why the last two failures force irreducibility

Suppose the first line of (4) fails at arbitrarily large $n$. Then $s\to\infty$. Write $r=k^s$ and $y=x^r$. The [product for a run](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#the-universal-bound-and-strict-descent) gives

~~~math
         \sum_{i=0}^{r-1} S_{\ell_i}(y)
            =S_{kn}(x)\le\ln p\lt knu,\qquad
         \ell_i=\#\{0\le j\lt kn:j\equiv i\bmod r\}.
~~~

All lengths are at most $\lceil n/k^{s-1}\rceil\le w-1$. Since their sum is $kn$, some positive $v\le w-1$ satisfies $S_v(y)<vu$.

Pass to a subsequence with the same $v$ and exactly the same signed relations of degree below $v$ at $y$. There is at least one nonzero relation. Strip initial powers of $X$ and take the monic gcd of all the nonzero relations. Each stripped polynomial is monic up to sign with unit constant coefficient, so the gcd is integral with unit constant coefficient. By clearing a rational Bézout identity it vanishes at $y$ at all but finitely many primes in the subsequence. Fix a monic irreducible factor vanishing at $y$ along a further subsequence and a complex root $\beta$ of that factor. It is nontorsion since the orders of $y$ tend to infinity. All the short relations hold at $\beta$, giving $S_v(\beta)\le S_v(y)<vu$. In particular (3) applies.

For all large primes of the subsequence the reduction from $\beta$ to $y$ preserves **all** binary comparisons through width $n$. Indeed for a signed polynomial $P$ of degree below $n$ with $P(\beta)\ne0$,

~~~math
       \ln|N_{\mathbb Q(\beta)/\mathbb Q}P(\beta)|
                  \le nH_\beta+\deg(\beta)\ln n<\ln p.
~~~

Its nonzero norm cannot be divisible by $p$. Thus $S_m(y)\ge mH_\beta$ for every $m\le n$.

Apply the product formula again, this time at $z=x^{k^{s-2}}$ using only the last two failures. Since $z^{k^2}=y$ and the $k^2$ classes on $kn$ sites have lengths at most $n$,

~~~math
                              S_{kn}(z)\ge knH_\beta .                \tag{5}
~~~

If $X^{k^2}-\beta$ were reducible over $E=\mathbb Q(\beta)$, choose a [compatible root](the-rank-of-the-residue-classes-in-one-signed-zero-sum.md#choosing-a-compatible-factor) $\xi$ reducing to $z$. Then $\ell=[E(\xi):E]<k^2$. Since $E\subseteq\mathbb Q(\xi)$, grouping embeddings gives $\ln M(\xi)=\ell H_\beta/k^2$. By embedding boxes again,

~~~math
          S_{kn}(z)\le S_{kn}(\xi)
             \le kn(1-k^{-2})H_\beta+O_{\beta,k}(\ln n),
~~~

uniformly over the finitely many possible roots. This contradicts (5). Thus (2) holds at $v<w$, which proves the first line of (4).

## Passing from binary to signed sums just beyond the first width

Fix $\beta$ as in (2) at $v=w$. Let $D_m$ be the log number of sums on the first $m$ powers of $\beta$ with digits $-1,0,1$. We claim that for large $k$ there is an $\epsilon_k=o(1)$ such that

~~~math
     D_m\le m S_w(\beta)/w\quad\text{for all }
                 m\ge (1+\epsilon_k)w-1 .                             \tag{6}
~~~

Use the [volume estimate at all later widths, (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) with the polynomial $F$ selected at width $w$. Set $f=\deg F$, $H_F=\ln M(F)$ and $X=S_w(\beta)-wH_F$. Here $X>0$ and $f=o(X)$ by (3) there since $S_w(\beta)/w<u\to0$. We have uniformly in $\lambda=m/w\ge1$,

~~~math
        D_m\le mH_F+X+\delta_k X(1+\ln\lambda),\qquad
                                     \delta_k\longrightarrow0.        \tag{7}
~~~

To see this, in the proof of (24) use the [projected volume bound (5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $m$ with the **same** $F$ from $w$. Translate the signed alphabet to $`\{0,1,2\}`$. Adding the fundamental cell now requires a dilation by three instead of two, as in (25) there. The added $f\ln(3/2)=o(X)$ is absorbed in (7). All other terms in the proof compare volumes or determinants of this fixed polynomial.

Take $\epsilon_k=4\max(\delta_k,1/w)$ with $\delta_k\ge0$. The stated length implies $\lambda\ge1+\epsilon_k/2$, hence $\delta_k(1+\ln\lambda)\le\delta_k\lambda\le\lambda-1$ for large $k$. This proves (6).

For (4) we only need $D_m\le m(u-\eta)$ for some $\eta>0$ independent of $m$. In (6) take $\eta=u-S_w(\beta)/w$. For the remaining bounded strides choose $\epsilon_k$ large enough and use $D_m\le mH_\beta+O_\beta(\ln(2m))$ and (3).

## Constructing all the runs at once

Suppose $n\ge(1+\epsilon_k)w k^{s-1}$. For every $r=k^j$ with $1\le j\le s$, choose $\xi_r^r=\beta$. The first $kn$ sites split modulo $r$ into lengths $m$ at least

~~~math
              \lfloor kn/r\rfloor\ge(1+\epsilon_k)w-1 .
~~~

Consequently the number of distinct signed readings at $\xi_r$ on these sites is at most $\exp(kn(u-\eta))$, by multiplying the bounds for the classes at $\beta$. Every nonzero reading has log absolute norm at most

~~~math
                       knH_\beta+r\deg(\beta)\ln(kn)
                              = O_{\beta,k}(n\ln n)
~~~

since $\ln M(\xi_r)=H_\beta$ by irreducibility. It therefore excludes at most $O_{\beta,k}(\ln n)$ primes of bit length $n$. There are $O_k(\ln n)$ levels even if we take the largest allowable $s$. In total this excludes $o(2^n/n)$ primes, since $ku=\ln2$.

By the [order count for reductions](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#the-order-of-the-reduction-and-the-number-of-usable-indices), a positive proportion of the primes in this bit length still have a degree-one reduction $y$ of $\beta$ of order greater than $p^{1/3}$ prime to $k$. In its cyclic subgroup take the unique $`r`$th roots $x_r$ of $y$. The reduction extends by $\xi_r\mapsto x_r$ by irreducibility. At each of these roots every signed zero sum on $kn$ sites already vanishes at $\xi_r$, by the exclusion of primes. Independence over $\mathbb Q(\beta)$ forces it to split modulo $r$, hence also modulo $k$. Therefore $x_r$ fails. Since $x_{k^j}^k=x_{k^{j-1}}$ with $x_1=y$, this proves the second line of (4). The exclusion at every level ensures that each multiplier is tested over its entire interval of $kn$ sites.

## Evaluating the Abel oscillation

If $kh\ge\ln2$ the [exact cutoff](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#an-exact-threshold) gives $a_k(n)=0$ everywhere. Otherwise set $b=w-1$ and $c=(1+\epsilon_k)w$. For $v>0$ let $G_v(n)$ be the largest $k^j$, $j\ge0$, with $vk^j\le n$, using zero if none. By (4), eventually

~~~math
                         G_c(n)\le a_k(n)\le G_b(n).                  \tag{8}
~~~

The finitely many earlier terms have vanishing normalized Abel contribution. For a fixed $v$, sum the jumps of $G_v$ to get

~~~math
 \begin{aligned}
 (1-e^{-t})^2\sum_{n\ge1}G_v(n)e^{-nt}
  &=(1-e^{-t})\left(e^{-t\lceil v\rceil}+
              (1-1/k)\sum_{j\ge1}k^j e^{-t\lceil vk^j\rceil}\right)
  \\ &=\frac{1-1/k}{v}\,\Phi_k(vt)+o(1),
 \\ \Phi_k(z)&=\sum_{j\in\mathbb Z}zk^j\exp(-zk^j).
 \end{aligned}                                                       \tag{9}
~~~

Indeed the ceiling changes each exponential by a factor in $[e^{-t},1]$, the missing terms with $j\le0$ in $\Phi_k(vt)$ cost $O_k(vt)$, and $(1-e^{-t})/t\to1$. The series converges uniformly on $[1/k,1]$ by geometric decay at the left tail and exponential decay at the right tail. It is positive and continuous there and $\Phi_k(kz)=\Phi_k(z)$. Hence every phase recurs arbitrarily close to zero.

Let $M_k,m_k$ be the maximum and minimum of $\Phi_k$ on that interval. Each of the upper and lower limits of $A_k$ is squeezed between $(1-1/k)/c$ and $(1-1/k)/b$ times the corresponding extremum, by (8)–(9). The phases for the two comparisons may differ. The quotient $c/b$ tends to one. It remains to show

~~~math
             M_k=1/\mathrm e+o(1),\qquad
             m_k=(1+o(1))(\ln k)/k.                                  \tag{10}
~~~

For $1/k\le z\le1$ the terms with $j<0$ sum to at most $z/(k-1)$ and those with $j\ge2$ sum to $O(k e^{-k})$, by the ratio test starting at $zk^2\ge k$. The smaller of $z e^{-z}$ and $kz e^{-kz}$ is uniformly $o(1)$, by splitting at $z=1/\sqrt k$. Each is at most $1/\mathrm e$ and $z=1$ attains this value for the first term. This gives the maximum estimate.

For the minimum put $L=\ln k$. If $z\ge L/k$, then $ze^{-z}\ge(L/k)e^{-L/k}$ since the function is increasing up to one. Otherwise $1\le kz<L$, so $kz e^{-kz}\ge L e^{-L}=L/k$. Taking $z=(L+2\ln L)/k$ for large $k$ gives the matching upper estimate. This proves (10), and hence (1).

Thus a bound on oscillation would suffice without any advance estimate of the unknown $w_k$. The sharp oscillation itself follows from the geometry of the lengths in (4). To conclude a gap one still needs an independent restriction on these finite-field counts.

## Two nearby arguments suffice

In fact there is a local version with a sharp exponent. Fix **any** real $D>1$. For strides with $kh<\ln2$, as $k\to\infty$,

~~~math
 \boxed{\displaystyle
     \limsup_{t\downarrow0}\frac{A_k(t)}{A_k(Dt)}
                      = k^{\,1-1/D+o(1)}.}                            \tag{11}
~~~

Hence a bound $A_k(t)\le k^{1/2-\delta}A_k(2t)$ for any fixed $\delta>0$ along unbounded strides and all sufficiently small $t>0$ at each such stride would suffice. There is no need for a limiting value.

For the lower bound, fix $k$ first. Take $Dbt=(\ln k)k^{-1-j}$ with $j\to\infty$. By (8)–(9) and periodicity, the limsup is at least

~~~math
          \frac bc\,
          \frac{\Phi_k((c/(Db))(\ln k)/k)}
               {\Phi_k((\ln k)/k)} .
~~~

The denominator is at most $(2+o(1))(\ln k)/k$ by the two principal terms in (10). In the numerator the term with index one equals $(c/(Db))(\ln k) k^{-c/(Db)}$. This proves the desired lower exponent since $c/b\to1$.

For the upper bound choose any $D'>D$ and $0<a<1/D'$. Set $\gamma=(1-aD')/(1-a)>0$. Hölder applied term by term gives

~~~math
           \Phi_k(z)\le
                 \left(\frac{\Phi_k(D'z)}{D'}\right)^a
                 \left(\frac{\Phi_k(\gamma z)}{\gamma}\right)^{1-a}.
~~~

For large $k$ we have $Dc/b<D'$. Also $\Phi_k(vz)/v$ decreases in $v>0$. At fixed $k$ the denominators in (9) after normalization stay bounded away from zero. Comparing the upper model at $t$ with the lower one at $Dt$ and using $z=bt$ gives

~~~math
 \limsup_{t\downarrow0}\frac{A_k(t)}{A_k(Dt)}
     \le\frac cb\sup_{z>0}\frac{\Phi_k(z)}{\Phi_k(Dcz/b)}
     \ll_{D',a,D} (M_k/m_k)^{1-a}.
~~~

By (10) the upper exponent is at most $1-a$. Let $a$ approach $1/D'$ from below and then $D'$ decrease to $D$. This proves (11).

### A first moment of the bit length

For a nonzero series give bit length $n$ probability proportional to $a_k(n)e^{-tn}$ and let $\mu_k(t)$ be its mean. Then

~~~math
         \boxed{\displaystyle
          \limsup_{t\downarrow0} t\,\mu_k(t)=(1+o(1))\ln k}           \tag{12}
~~~

as $k$ tends to infinity through the same strides. To see this, write $F_k(t)=\sum_n a_k(n)e^{-nt}$. Equation (11) holds for $F_k$ as well since the ratio changes by a factor tending to $D^2$. Jensen's inequality gives

~~~math
              \frac t2\,\mu_k(t)\le\ln\frac{F_k(t/2)}{F_k(t)} .
~~~

Use (11) at $D=2$ for the upper bound. Conversely,

~~~math
      \ln\frac{F_k(t)}{F_k(Dt)}
          =\int_t^{Dt}\mu_k(v)\,dv
          \le (\ln D)\sup_{t\le v\le Dt}v\mu_k(v),
~~~

since $a_k(n)\le n$ permits termwise differentiation at positive arguments. Apply (11) and let $D\downarrow1$ after the limit in $k$, using $(1-1/D)/\ln D\to1$. This proves (12).

The still missing estimate can therefore be phrased without a quotient of series. It suffices to find a fixed $\delta>0$ and unbounded integers $k$ such that for all sufficiently small $t>0$ depending on $k$,

~~~math
          \sum_{n\ge1}\big(tn-(1-\delta)\ln k\big)\,a_k(n)e^{-nt}
                             \le0 .                                   \tag{13}
~~~

If the gap is positive the coefficients are eventually all zero as a function of $k$, so this condition is also necessary.
