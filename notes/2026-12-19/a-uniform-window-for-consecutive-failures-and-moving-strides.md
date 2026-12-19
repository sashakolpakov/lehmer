# A uniform window for consecutive failures and moving strides

The [two-point Abel test](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#two-nearby-arguments-suffice) takes the limit in bit length before letting the stride grow. Here we get a specified range uniform in the stride. Allowing just two extra choices, raising to the second or third power between prescribed steps, removes the oscillation to relative error tending to zero.

We also give a uniform way to amplify **one finite failure** to runs of any length and to go back from any run to a short failure. Whether failures occur at arbitrarily large strides remains open.

## The finite tests and the uniform estimates

At an odd prime $p$ of bit length $n=\lceil\log_2 p\rceil$, a nonzero $z$ fails at stride $a\ge2$ if

~~~math
           \sum_{j=0}^{an-1}b_jz^j=0\quad\Longrightarrow\quad
           \sum_{i=0}^{n-1}b_{ai}z^{ai}=0
                      \qquad(b_j\in\{-1,0,1\}).
~~~

For a list $(a_1,\ldots,a_s)$ start with $x_0=x$ and set $x_i=x_{i-1}^{a_i}$. A run means that $x_{i-1}$ fails at stride $a_i$ for every $i$ and $x_s$ has order at least $n$. We use lists beginning with $k\ge68$ and put

~~~math
               r=a_1\cdots a_s=kP,\qquad P=a_2\cdots a_s .
~~~

An empty product is one. Call a list admissible here if all entries divide $k$. Let $J_k$ be the first bit length with a one-step run at $k$, and $N_{k,s}$ the first with $s$ consecutive steps at $k$. Use infinity for empty tests. Write $L(t)=\ln(2t)$.

**Theorem 1.** Uniformly in $k\ge68$ and $s\ge1$, whenever $J_k<\infty$,

~~~math
   \boxed{\displaystyle
    \frac{c\,k^{1/3}\ln k}{L(J_k)}\,J_k
        \ \le\ \frac{N_{k,s}}{k^{s-1}}
        \le\ \frac{C L(J_k)}{k^{1/3}\ln k}\,J_k .}                   \tag{1}
~~~

The constants are absolute. The same bounds hold for the first bit length of any admissible list, replacing $k^{s-1}$ by $P$. The upper bound works at **every** bit length above the indicated threshold. When $J_k=\infty$ even the first step is impossible.

For a sharper result let $S_m(y)$ denote the log number of binary sums on $1,y,\ldots,y^{m-1}$, put $u=(\ln2)/k$, and recall the [first width](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#the-width-that-fixes-the-scale)

~~~math
    w=w_k=\min\{m:S_m(\beta)\lt mu,\quad
       X^{k^2}-\beta\text{ irreducible over }\mathbb Q(\beta)
                 \text{ for some nontorsion algebraic unit }\beta\}.
~~~

Its finiteness is equivalent to $J_k<\infty$ by the [exact cutoff](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#an-exact-threshold). Each individual width can be checked by factoring finitely many signed polynomials.

**Theorem 2.** Uniformly as $k\to\infty$ with $w_k<\infty$, suppose

~~~math
                         n\ge w L(w)^4 .                             \tag{2}
~~~

There are $\epsilon_k\to0$ such that the following hold.

* For any admissible list ending in $(k,k)$ or $(2,k)$, a run implies $n>(w-1)P$.
* At least $2^{n-o(n)}$ primes of bit length $n$ admit runs for **all** admissible lists with $n\ge(1+\epsilon_k)wP$. The starting points can be chosen coherently. One terminal value $y$ works throughout, of order greater than $p^{1/3}$ coprime to $k$, and the starting point is the unique $`r`$th root of $y$ in its subgroup.

The error in the prime count is uniform on (2).

## Removing the spacing between powers

Suppose $6\mid k$. Let $R_k(n)$ be the largest $P$ occurring at any prime of bit length $n$ for a run with list

~~~math
       (k,\ \underbrace{2,\ldots,2}_{i},
             \ \underbrace{3,\ldots,3}_{j},\ 2,k),\qquad i,j\ge0 ,
~~~

using zero if none occurs. Under (2) in Theorem 2,

~~~math
                 \boxed{\displaystyle R_k(n)=(1+o(1))\,n/w_k.}       \tag{3}
~~~

Indeed $k\ll (L(w)/\ln L(w))^3$ by the [measure bound](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) applied to a witness, whose degree is at most $w$ and log measure is below $u$ by the [binary volume comparison](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#the-width-that-fixes-the-scale). Thus $n/(2wk)\to\infty$. Every large $X$ has $2^i3^j\le X$ with $2^i3^j=(1-o(1))X$. For any fixed accuracy, a finite set of nonnegative multiples of the irrational $\log_2 3$ is dense to that accuracy modulo one. Choose a multiple approaching $\log_2 X$ from below modulo one and take the remaining integer part as $i$. Apply this to $X=n/(2(1+\epsilon_k)wk)$ for the lower bound. The upper bound follows immediately from Theorem 2.

Thus a constant factor decrease in $R_k(n)/n$ between any two lengths in (2) would contradict the existence of the assumed witnesses for large $k$. In the original one-stride test the available products are spaced by a factor $k$. It is this restriction that produces the large oscillation.

## Extracting a short word from any run

At a failure, [successive recovery of each class](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one) shows that equality of two binary readings implies equality on every residue class. This remains true on a shorter interval by padding. Starting with $kn$ sites, after the first step each class has $n$ sites and every subsequent split fits. Thus with $y=x_s$,

~~~math
       S_{kn}(x)=\sum_{j=0}^{r-1}S_{\ell_j}(y)
                  \le\ln p\lt knu,\qquad
       \ell_j=\#\{0\le i\lt kn:i\equiv j\bmod r\},
~~~

with $S_0=0$. Some length $m$ equal to $\lfloor n/P\rfloor$ or $\lceil n/P\rceil$ is positive with $S_m(y)<mu$. In particular $m>k$ and $n/P\asymp m$.

We need a quantitative form of the [all-prime lift](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). For some nontorsion unit $\beta$ reducing to $y$, of degree $d$ and log measure $H$,

~~~math
         \boxed{\displaystyle
             m(u-H)\ge c_0 d\,B_k,\qquad B_k=k^{1/3}\ln k.}           \tag{4}
~~~

Indeed [the proof with overlapping windows](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) gives an auxiliary degree $f\ge d$ with

~~~math
      S_m(y)\ge mH+0.38f,\qquad S_m(y)\ge S_m(\beta)-0.01f.
~~~

For bounded $k$ the first inequality suffices after decreasing $c_0$. For $k\to\infty$ put $R=m/d\gg k$. The [additive gain (1)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) gives

~~~math
        S_m(\beta)-mH\gg d\min\{R^{1/4}(\ln R)^{3/4},B_k\},
~~~

since $H<u$. Taking the average of the two preceding bounds for $S_m(y)$ retains this gain up to a constant. Since $`mu\gg d\min\{R^{1/4}(\ln R)^{3/4},B_k\}`$, we have $R\gg k^{4/3}\ln k$ in either case. Substitution proves (4).

## A scale independent of the list

For $J_k<\infty$ define

~~~math
           W=\min_\beta\frac{\deg\beta}{u-H(\beta)}
              \qquad(0\lt H(\beta)\lt u)
~~~

over algebraic units, with $H(\beta)=\ln M(\beta)$. This is finite by (4). Bounded ratios imply bounded degree and bounded measure, giving finitely many minimal polynomials. By (4) **every** run satisfies

~~~math
                         n/P\gg WB_k.                                \tag{5}
~~~

Take a minimizing $\beta$ for $W$, of degree $d$ and log measure $H$. Every binomial $X^a-\beta$ for $a\ge1$ is irreducible over $E=\mathbb Q(\beta)$. A proper monic factor of positive degree $j$ gives a root product $\gamma\in E$ with $\gamma^a=\beta^j$, degree at most $d$ and $0<H(\gamma)\le jH/a<H$, impossible. Note $kd\le(\ln2)W$. We will show that **every** admissible list occurs at every bit length with

~~~math
                          n/P\ge C_0 W L(W).                         \tag{6}
~~~

Combining (5) and (6) for the list in question and the one-step list gives (1) since $W\ll J_k$.

## Detecting irreducibility with no field dependent threshold

For the first assertion of Theorem 2 suppose $n\le(w-1)P$. Then $m<w$ in (4). Put

~~~math
                       U(t)=\left(\frac{\ln(2t)}
                                             {\ln\ln(5t)}\right)^3 .
~~~

The [height estimate](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives $H\gg1/U(w)$ and $k\ll U(w)$. Also $d\ll w/k$. By (2),

~~~math
                 kd\ln(2kn)=o(nH).                                \tag{7}
~~~

Indeed at the lower endpoint the ratio is $O(U(w)/L(w)^3)=o(1)$ and $\ln(2kn)/n$ decreases thereafter. For every signed polynomial $Q$ of degree below $n$ with $Q(\beta)\ne0$, the log absolute norm is at most $nH+d\ln n<\ln p$. Thus all binary comparisons through width $n$ are preserved exactly. In particular $S_m(\beta)<mu$, and [the binary volume lower bound](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#the-width-that-fixes-the-scale) gives $S_j(y)\ge jH$ for $j\le n$.

At the final step $S_{kn}(x_{s-1})\ge knH$ by the product formula with $k$ classes. If $X^k-\beta$ were reducible, every irreducible factor over $\mathbb Q(\beta)$ would have degree at most $k-1$. Choose a [compatible root](the-rank-of-the-residue-classes-in-one-signed-zero-sum.md#choosing-a-compatible-factor) $\xi$ reducing to $x_{s-1}$. Its log measure is at most $(1-1/k)H$ by grouping embeddings. The [embedding box count](the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#counting-distinct-values-before-excluding-primes) gives

~~~math
          S_{kn}(x_{s-1})\le S_{kn}(\xi)
                    \le knH-nH+O(kd\ln(2kn))\lt knH ,
~~~

by (7). Hence $X^k-\beta$ is irreducible.

By [Capelli's criterion](https://bibliotekanauki.pl/articles/1359644.pdf#page=1), reducibility of $X^{k^2}-\beta$ could now only occur for even $k$ with $4\nmid k$ and $\beta=-4a^4$ in $\mathbb Q(\beta)$. In that case put $`b=a_{s-1}\in\{2,k\}`$. As $4\mid bk$, we may take $z=x_{s-2}^{bk/4}$, a fourth root of $y$. For $l=\lfloor n/k\rfloor$, the binary word on the first $4l$ powers of $z$ uses exponents below $bn$ at $x_{s-2}$. The final two failures split equality there into classes modulo $bk$ on the original sites, hence modulo four on the selected sites. Thus $S_{4l}(z)=4S_l(y)\ge4lH$. But $X^4-\beta$ splits into two quadratic factors, so a compatible root has degree at most $2d$ and log measure at most $H/2$. This gives $S_{4l}(z)\le2lH+O(d\ln(2n))<4lH$ by (7). Therefore the required binomial at $k^2$ is irreducible and $m<w$ is impossible.

## A small auxiliary field for arbitrarily long lists

We use the following estimate twice. Suppose $H=H(\beta)<u$ for a nontorsion algebraic unit of degree $d$, and $X^a-\beta$ is irreducible over $E=\mathbb Q(\beta)$ for every positive integer $a$ supported on primes dividing $k$. This holds in particular under the binomial condition at $k^2$, by Capelli's criterion.

There is a Galois extension $L/F$ and a single element of its abelian group such that a degree-one prime of $F$ with this Frobenius, away from primes dividing $k$, gives a reduction of $\beta$ of order coprime to $k$. Uniformly,

~~~math
         D=[L:\mathbb Q]\ll dk\,U(d)^2,\qquad
         \ln|\Delta_L|\ll D\ln(2D).                                  \tag{8}
~~~

Here $\Delta_L$ denotes the field discriminant. No list length enters these bounds.

Let $b=\prod_{q\mid k,\ q\ {\rm prime}}q$. For an integer $M$ supported on these primes take a compatible root $\gamma_M^M=\beta$, using one fixed complex logarithm to choose the roots. Write

~~~math
       F_M=\mathbb Q(\gamma_M),\quad
       f_M=[F_M\cap\mathbb Q^{\rm ab}:\mathbb Q].
~~~

Here $\mathbb Q^{\rm ab}$ is the maximal abelian extension of the rationals. Since $\deg\gamma_M=dM$ and $H(\gamma_M)=H$, the [relative height estimate (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives $f_M\ll H U(dM)$.

Start at $M=1$. Write $e_k(f)$ for the part of $f$ supported on primes dividing $k$, with full multiplicities. Set $b_0=b$ for odd $k$ and $b_0=2b$ for even $k$. Replace $M$ by $b_0 e_k(f_M)$ until it stays fixed. These integers increase by divisibility since the fields are nested at divisible indices. Every new value $M'$ satisfies

~~~math
                        M'\le 2k f_M\ll kH U(dM)\ll U(dM').
~~~

Thus $M'\ll U(d)$ with an absolute constant. Indeed $U(dM')\ll U(d)+\ln^3(2M')$, and the second term is $o(M')$ as $M'\to\infty$. The process stops at an integer $M\ll U(d)$ with $v_q(M)=v_q(b_0)+v_q(f_M)$ for all $q\mid k$.

Take $F=F_M$ and $L=F(\zeta_{Mb})$ with a primitive root of unity. Choose a unit $a\bmod Mb$ equal to $1+q$ on every odd prime-power component $q^{v_q(M)+1}$, and to $5$ on the component at two if present. The automorphism of the cyclotomic field with exponent $a^{f_M}$ fixes its intersection with $F$, because the degree of that intersection divides $f_M$. It extends to $L$ fixing $F$. The binomial theorem gives

~~~math
                  v_q(a^{f_M}-1)=v_q(M)\qquad(q\mid k).
~~~

The modulus at two, when present, is divisible by eight. A degree-one prime of $F$ with this Frobenius above $p$ therefore satisfies $v_q(p-1)=v_q(M)$ at every $q\mid k$. The reduction of $\beta=\gamma_M^M$ has order prime to $k$.

Finally $D\le dM^2b$, giving the first part of (8). The powers of $\gamma_M$ through degree $dM-1$, multiplied by the first $[L:F]$ powers of $\zeta_{Mb}$ starting at one, form a rational basis of algebraic integers. In the embedding determinant each row at an embedding $\sigma$ has length at most $\sqrt D\max(1,|\sigma\gamma_M|)^{dM}$. Hadamard gives log absolute discriminant at most $D\ln D+2DH$ for this basis. This proves (8).

## The number of usable primes

For a Galois extension $L/F$ of absolute degree $D=[L:\mathbb Q]$ with $\ln|\Delta_L|\ll D\ln(2D)$, and any one conjugacy class, if $D\ln(2D)=o(n)$, there are at least

~~~math
            2^n\exp\big(-O(D\ln(2D)+\ln n)\big)                      \tag{9}
~~~

rational primes of $n$ bits with a degree-one prime of $F$ in the class. This includes the identity extension $F/F$.

Use [Thorner and Zaman, Corollary 1.2 and (1.4)](https://arxiv.org/pdf/1803.02823#page=3) at $X=2^n$ and $X/2$. Their hypothesis holds since $\ln X/\ln(|\Delta_L|D^D)\to\infty$ for $D\ge2$. The rational field alone is covered by the prime number theorem. The main term, apart from the group proportion at least $1/D$, is

~~~math
                  M_0(x)=\mathop{\mathrm{Li}}(x)
                             -\theta\mathop{\mathrm{Li}}(x^\sigma)
~~~

where the correction can be absent, or $\theta=\pm1$ with a possible exceptional zero $\sigma$. With no subtraction put $v=1$. With subtraction put $v=1-X^{\sigma-1}$. Then $M_0(X)\ll vX/\ln X$ by integration from $X^\sigma$ to $X$ when subtracting with $\sigma\ge1/2$, and by the ordinary estimate otherwise. Also $M_0(X)-M_0(X/2)\gg vX/\ln X$, since for subtraction the derivative on the dyad has numerator $1-x^{\sigma-1}\ge1-\sqrt{1-v}\ge v/2$. The relative errors are negligible even after subtraction. By the Stark bound (1.4), $v\ge\exp(-O(D\ln(2D)))$. The $O(D\sqrt X)$ primes of higher residue degree are negligible and each rational prime accounts for at most $D$ prime ideals. This proves (9).

We can impose that the reduction of a given nontorsion algebraic unit $\beta$ in $F$ of log measure below one has order greater than $p^{1/3}$. Indeed it suffices to exclude prime divisors of the product of the absolute norms from $\mathbb Q(\beta)$ of $\beta^i-1$ through $i\le X^{1/3}$. The log of the product is $O(dX^{1/3}+X^{2/3})$ for a nontorsion $\beta$.

### Using the conductor in the order restriction

For the extension in (8), the sharper version we use for Theorem 2 replaces the cost $D\ln(2D)$ in (9) and its hypothesis by

~~~math
                        Z=d\,U(d)\ln(2dk).
~~~

Put $f=[F:\mathbb Q]=dM$ and $B=Mb$. Here $M\ll U(d)$ and $b\le k$. The log absolute discriminant of $F$ is at most $f\ln f+2fH$ by Hadamard on powers of $\gamma_M$. As in the [prime count for a growing cyclotomic modulus](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus), the Artin map on ideals prime to $B$ acts by ideal norms modulo $B$. Thus it is trivial on principal ideals generated by totally positive elements congruent to one modulo $B\mathcal O_F$. The largest norm $\mathcal Q$ of a finite character conductor is at most $B^f$. Consequently

~~~math
              \ln Q_0=\ln(|\Delta_F|\mathcal Q f^f)
                      \ll f\ln(2fB)\ll Z .
~~~

Use [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) with the whole abelian group. The relative errors at both endpoints tend to zero since $\ln X/\ln Q_0$ and $\ln X/f$ tend to infinity. For any exceptional real zero, [their Theorem 3.3](https://arxiv.org/pdf/1803.02823#page=12) gives $(1-\sigma)\ln Q_0\gg Q_0^{-2}$. Thus the factor $v$ above is at least $\exp(-O(Z))$, and the group size is at most $B=\exp(O(Z))$. The same dyadic subtraction and degree-one count give the asserted replacement.

## Reducing all steps of an admissible list

Assume $\beta$ as in (8) and a degree-one reduction $y$ of order greater than $p^{1/3}$ prime to $k$. For the list put $r_i=a_i\cdots a_s$. In $\langle y\rangle$ each root of degree $r_i$ is unique and the roots are compatible. The $`i`$th step uses $a_i n$ sites at that root. The classes modulo $r_i$ have lengths at least

~~~math
              \lfloor a_i n/r_i\rfloor\ge\lfloor n/P\rfloor .
~~~

Write $D_j(\beta)$ for the log number of signed readings at length $j$. Suppose for all such lengths

~~~math
                    D_j(\beta)\le j(u-\eta),\qquad 0<\eta\lt u.          \tag{10}
~~~

Choose $\xi^{r_i}=\beta$. The number of distinct algebraic readings of signed polynomials on $a_i n$ sites at $\xi$ is at most

~~~math
               \exp(a_i n(u-\eta))\le 2^n\exp(-kn\eta)
~~~

by multiplying the counts on the classes. Each nonzero value has log absolute norm at most $d r_i\ln(kn)+knH$, since $\xi$ has degree $d r_i$ and log measure $H$.
Exclude the prime divisors of each nonzero norm. This is a polynomial number of primes per value if $d,k,r_i\le n$, as will hold in the applications. There are at most $n^2$ possible pairs $(a_i,r_i)$ even when using all the allowed lists. Thus we exclude at most

~~~math
                      2^n\exp(-kn\eta+O(\ln n))                      \tag{11}
~~~

primes in all. The remaining reductions extend by sending $\xi$ to the required root, since the binomial is irreducible. All the signed zero sums there vanish at $\xi$. Independence over $E$ gives vanishing on each class modulo $r_i$, hence modulo $a_i$. This proves every required failure, and the terminal order condition is automatic for large $n$.

## From one finite failure to runs of any length

We prove (6) by ruling out any sequence of counterexamples with $n/(PW L(W))\to\infty$. Use the minimizing unit for $W$, so $u-H=d/W$.

First suppose $P\le L(W)^7$. Choose a root $\xi^{kP}=\beta$ in characteristic zero and take a degree-one prime of $\mathbb Q(\xi)$ in this bit length by (9) with the identity extension. Its degree $dkP$ satisfies

~~~math
        dkP\ln(2dkP)\ll WP L(W)=o(n),
~~~

and its log discriminant is $O(dkP\ln(2dkP))$ by the same power basis bound. Require that $\beta$ reduce to an element of order greater than $p^{1/3}$. For the step at $r_i$ use the reduction of $\xi^{kP/r_i}$, an $`r_i`$th root of $\beta$. No restriction on the prime divisors of the order is needed. Every nonzero signed reading in this step has log absolute norm from its own field at most

~~~math
             dkP\ln(kn)+knH
                  =o(knd/W)+n\ln2-knd/W<\ln p.
~~~

Indeed $WP\ln(kn)/n\to0$ since $P\le L(W)^7$, $k\le W$ and $n/(WP L(W))\to\infty$. All failures follow by independence on the classes as above.

Now suppose $P>L(W)^7$. Apply (8)–(9) to $\beta$. Since $d,k\le W$,

~~~math
          D\ln(2D)+\ln n\ll dk L(W)^7+\ln n=o(knd/W).
~~~

For the last term use $n/W\gg L(W)^8$ and $n/W\to\infty$. The embedding box estimate for the signed alphabet gives $D_j(\beta)\le jH+d\ln(Cj)$. For $j\ge\lfloor n/P\rfloor$ this gives (10) with $\eta=d/(2W)$ since $n/(PW L(W))\to\infty$. Consequently (11) excludes a vanishing proportion of the primes supplied by (9). This proves (6) and Theorem 1.

## The upper bound at the first binary width

Use a witness $\beta$ at $w$ in Theorem 2. It has $d\le w/k$ by independence of its first $d$ powers and $H<u$ by the binary volume bound. By the conductor version of (9) we have

~~~math
           Z+\ln n\ll d U(w) L(w)+\ln n
                              =o(knd/w)
~~~

uniformly under (2), since $U(w)=o(L(w)^3)$. In particular $Z=o(n)$. We need a margin in (10) large enough to absorb this possible loss in the prime count.

The [signed extension (7) at the first width](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#passing-from-binary-to-signed-sums-just-beyond-the-first-width) gives $H_0$, $X=S_w(\beta)-wH_0>0$ and $\delta_k\to0$, $\delta_k\ge0$, with

~~~math
            D_j(\beta)\le jH_0+X+\delta_k X(1+\ln\lambda),
                             \qquad \lambda=j/w\ge1 .
~~~

Moreover $X\gg d\ln k$. Indeed the [codimension estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives this with the degree of an auxiliary polynomial vanishing at $\beta$, hence of degree at least $d$.

Take $\epsilon_k=16\max(\delta_k,1/\ln k)$. If $n/P\ge(1+\epsilon_k)w$ then $j\ge\lfloor n/P\rfloor$ implies $\lambda\ge1+\epsilon_k/2$ since $w>k$. For large $k$,

~~~math
   \frac{S_w(\beta)}w-\frac{D_j(\beta)}j
       \ge\frac Xw\left(1-\frac1\lambda-\delta_k\right)
       \gg\frac{\epsilon_k X}{w}\gg\frac dw .
~~~

This uses $1+\ln\lambda\le\lambda$. We have (10) with $\eta=c_1 d/w$ for an absolute $c_1>0$. Hence (11) removes a vanishing proportion of the primes in (9), simultaneously for all lists in Theorem 2. This completes the proof.

## The mixed Abel average

With the lists of (3), put

~~~math
            A_k^{\rm mix}(t)=(1-e^{-t})^2
                          \sum_{n\ge1} R_k(n)e^{-nt}.
~~~

For $6\mid k$ with $w_k<\infty$, as $k\to\infty$,

~~~math
    \boxed{\displaystyle
       w_k A_k^{\rm mix}(t)=1+o(1)
           \quad\text{uniformly for }0\lt t\le\frac1{w_k L(w_k)^{9/2}}.}  \tag{12}
~~~

In particular the ratio at $t$ and $2t$ tends to one on this range with the upper endpoint halved. The [single-stride ratio](the-first-bit-length-of-a-run-and-an-oscillating-abel-average.md#two-nearby-arguments-suffice) at the same $k$ has upper limit $k^{1/2+o(1)}$ as $t$ decreases to zero.

Indeed $w\ll W L(W)$ by taking the minimizing unit for $W$ and applying the embedding box bound at $j=\lceil C W L(W)\rceil$ with sufficiently large $C$. Then $d\ln(C'j)<jd/W$, so $S_j(\beta)<ju$, and all required binomials are irreducible. Thus $w/W\ll L(w)$, separating the cases $w\le W$ and $w>W$. By (5) we have $w R_k(n)\ll n L(w)/B_k$ at every bit length. The terms with $n<wL(w)^4$ contribute at most

~~~math
             O\left(\frac{L(w)}{B_k}t^2w^2 L(w)^8\right)
                                    =O(1/B_k)=o(1)
~~~

to the left side of (12). On the rest use (3) and the identity $(1-e^{-t})^2\sum_{n\ge1}n e^{-nt}=e^{-t}$. The omitted initial segment in this identity costs $O(1/L(w))$. This proves (12).

The estimate is conditional on the existence of the finite widths at the strides under consideration. The mixed average can be this regular even under failure of uniform growth. A convergence argument that also works unchanged with these extra steps would therefore need a separate arithmetic input to decide the original problem.
