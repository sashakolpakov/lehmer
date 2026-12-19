# The phase energy at the end of a prime orbit

For $L\ge16n$ an orbit of length $L$ in an $n$-bit prime field admits a common integral recurrence with all other low-energy orbits of the same multiplier as long as its squared length in turns is at most $L/(1024n)$. This threshold can grow without bound. A break in a recurrence costs energy proportional to the length of the interval it ends. Summing over the breaks lets us start with a short interval of bounded energy.

At the primes selected under failure of uniform growth, this gives an upper bound $\exp(-c\ln(1/H)/H)$ on the [Perron Fourier product](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product). The escape time includes the angular excess of the lifting polynomial at the **final** width.

## A bound at every prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $y\in\mathbb F_p^\times$, $L\ge16n$ an integer and $K=L/n$. For $r\ne0$ use the centered representatives

~~~math
 v_i(r)=\frac{[ry^i]_p}{p},\qquad
 B_L(r)=\sum_{i=0}^{L-1}v_i(r)^2,\qquad
 \mathcal R=\{r\in\mathbb F_p^\times:B_L(r)\le K/1024\}.
~~~

For a monic integer polynomial $F$ with unit constant term write $h_F=\ln M(F)$, let $D_F(b)$ be the log Euclidean covolume of its first $b$ coefficient shifts, and put $E_F(b)=D_F(b)-bh_F$. Both quantities start at zero and have nonnegative decreasing increments in the weak sense. Indeed the squared covolume ratio is the squared least norm of $F$ times a real monic polynomial of the appropriate degree. Shifting gives monotonicity and Jensen gives the lower bound $e^{h_F}$ for the norm.

**Theorem 1.** If $\mathcal R$ is nonempty, its words have a common shortest recurrence over $\mathbb Q$, with monic integral polynomial $F$ of degree $1\le t\lt n$, $|F(0)|=1$ and $F(y)=0\bmod p$. For every integer $t\le b\le n$,

~~~math
 \boxed{\displaystyle
  Lh_F+t+E_F(b)-b/4\le \ln p .}                                      \tag{1}
~~~

In particular $Lh_F+3t/4\le\ln p$. If the order of $y$ is at least $3n$, or its totient is at least $n$, every irreducible factor of $F$ vanishing at $y$ is nontorsion.

Let $H_{n-1}$ be the least positive log measure of an algebraic unit of degree below $n$, with infinity for an empty class. Under either order condition this gives

~~~math
 L H_{n-1}\ge\ln p
 \quad\Longrightarrow\quad
 \min_{r\ne0} B_L(r)>K/1024,\qquad
 \max_{r\ne0}\prod_{i\lt L}|\cos(\pi v_i(r))|
                    \le \exp(-\pi^2 K/2048).                          \tag{2}
~~~

The product is the absolute Fourier coefficient of the ordinary binary sum. Use $\ln\cos x\le-x^2/2$ for $|x|\lt \pi/2$. The [earlier common recurrence](../2026-12-18/a-rank-penalty-for-one-orbit-without-boundary-losses.md) takes total energy at most $1/4$.

For each fixed integer $K\ge16$, the inequality $B_{Kn}(r)>K/1024$ at every prime and every multiplier of order at least $3n$ is **equivalent** to $M(\alpha)\ge 2^{1/K}$ for every nontorsion algebraic unit. The forward implication follows from the [small-vector construction for a fixed unit](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#thresholds-and-the-converse), which gives exponentially small $B_{Kn}(r)$ at a positive proportion of primes with order above $2n^2$ if this gap fails. The reverse implication is (2).

Unconditionally, by the [degree bound used in (9)](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length), for any fixed $\epsilon>0$ and all sufficiently large $n$ the conclusions of (2) hold under the same order conditions whenever

~~~math
            L\ge \left(\frac{4\ln2}{9}+\epsilon\right)
                     n\left(\frac{\ln n}{\ln\ln n}\right)^3 .
~~~

Thus the energy lower bound at this length tends to infinity, with an absolute lower bound on energy per $n$ sites averaged over the whole orbit.

### A recurrence that breaks costs the length of the run

Start with any interval of $8n$ sites with energy at most $1/4$. By the [bounded-energy recurrence theorem](../2026-12-18/a-rank-penalty-for-one-orbit-without-boundary-losses.md#no-loss-of-either-endpoint), its shortest recurrence polynomial $G$ has degree $a\lt n$, is monic integral with unit constant term and vanishes at $y$ modulo $p$. Continue the solution in either direction. Both ends are units, so these predictions agree modulo one with the actual word. We claim that if the solution agrees on $m\ge8n$ consecutive sites containing the initial interval and fails at an adjacent site, the energy $B$ on those $m$ sites satisfies

~~~math
                         B\ge m/(32n).                               \tag{3}
~~~

The solution extended in both directions still has minimal polynomial $G$. Indeed a smaller recurrence would restrict to a smaller one on the initial interval. Every window of length at least $2a$ has the same minimal polynomial, since the output of any polynomial in the shift satisfies $G$ and $a$ consecutive zero outputs force all outputs zero.

Put $s=m-2a+1$. The $a$ consecutive rows of the Hankel matrix of width $m-a+1$ are independent and orthogonal to the first $s$ shifts of $G$. The [Hankel volume argument](../2026-12-18/a-rank-penalty-for-one-orbit-without-boundary-losses.md#no-loss-of-either-endpoint) gives

~~~math
               D_G(s)\le \ln p+\tfrac a2\ln B.                       \tag{4}
~~~

In detail, multiplying these rows by $p$ gives integer vectors proportional modulo $p$, so each maximal minor is a multiple of $p^{a-1}$. The integral lattice in the orthogonal complement of the primitive shift lattice has the same covolume as the latter. The row lattice of the scaled vectors has index at least $p^{a-1}$ in this integral complement by the gcd of its maximal minors. Hadamard gives (4) after division by $p^a$.

We also use, for every integer $q\ge1$ and $b\ge0$,

~~~math
 D_G(q(b+a)-a)\ge D_G(b)+\tfrac a2\ln q.                             \tag{5}
~~~

The log covolume at $b$ is half the log determinant of the Gram matrix of the rows of the power-basis remainder map on $b+a$ sites, by complementary minors. The longer map concatenates $q$ such blocks translated by powers of the companion matrix. Each translated Gram matrix has unchanged determinant because the companion is unimodular. Concavity of log determinant on their average proves (5).

Suppose $B\le m/(4n)$, since otherwise (3) already holds. Put $s_0=\lfloor s/2\rfloor$. In (5) take $b=0$ and $q=\lfloor(s_0+a)/a\rfloor\ge m/(4a)$. Then $D_G(s)-D_G(s_0)\le\ln p$ by (4). The next endpoint increment obeys

~~~math
  u=D_G(m+1-a)-D_G(m-a)\le\frac{\ln p}{s-s_0}\le\frac{2n}m .
~~~

If the prediction is $z$, the [endpoint projection formula](a-common-cyclotomic-recurrence-for-small-character-carries.md#extending-the-recurrence-in-two-steps) gives $z^2\le(1-e^{-2u})(B+z^2)$. Indeed the squared projection of the endpoint coordinate vector onto the shift span is the principal minor ratio $e^{-2u}$, since only the outermost row uses that endpoint. Failure means $|z|\ge1/2$ because the actual representative is centered. Thus

~~~math
             1/4\le (e^{2u}-1) B\le (8n/m) B ,
~~~

which proves (3).

### Covering a whole orbit

For $r\in\mathcal R$ read from the left. If the next $8n$ sites have energy greater than $1/4$, set them aside. Otherwise start their recurrence and extend it as far as possible to the right. If it breaks, set aside the matching interval and start again at the first mismatch. Every interval set aside has cost at least its length divided by $32n$, by (3) or the test on $8n$ sites. Their total length is at most $L/32$. Thus the algorithm must end with a successful interval reaching the right endpoint, since a remainder shorter than $8n$ cannot account for the other $31L/32$ sites. Extend this last solution to the left. Any failure there contradicts (3) on an interval of length at least $31L/32$. This proves that the entire word is an exact solution.

Take the least common multiple $F$ of the individual minimal polynomials. Each orbit has an $8n$-site interval of energy at most $1/4$ on which its minimal polynomial is unchanged. Apply the [common recurrence argument](../2026-12-18/a-rank-penalty-for-one-orbit-without-boundary-losses.md#one-recurrence-for-the-entire-collection) to these intervals, whose starting frequencies may differ since shifting a word replaces $r$ by another frequency at the same multiplier. This gives $t=\deg F\lt n$. Stacking the width $L-t+1$ windows of all the full words gives rank exactly $t$. Indeed all annihilators of these windows are multiples of $F$ since at least $t$ consecutive outputs are tested for each word. Thus (4) applies in the form

~~~math
       D_F(L-2t+1)\le \ln p+\tfrac t2\ln(K/1024).                    \tag{6}
~~~

At width $3n$ take one subinterval of each of the same short intervals. The same argument gives $D_F(3n-2t+1)\le\ln p-t\ln 2$. A cyclotomic factor vanishing at $y$ would have conductor divisible by the order of $y$, impossible if the totient is at least $n$. If the order is at least $3n$, all shifts in this last determinant annihilate one vector of distinct roots of unity, the consecutive powers of a root of that factor. The [cycle estimate (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives log covolume greater than $(3n-2t+1)(\ln 2)/3$, again impossible.

### Retaining the excess while paying for the larger energy

Put $h=h_F$, $q=\lfloor K/4\rfloor\ge K/8$. First apply (5) with $b=0$ and then use increments at least $h$ up to $L-2t+1$. By (6),

~~~math
              (L-(q+1)t+1)h+\tfrac t2\ln128\le\ln p .
~~~

Thus $Kh\le16(\ln2)/11$ since $(q+1)t\le5L/16$. Next take $t\le b\le n$ in (5). We have $q(b+t)\le L/2$. The same comparison yields

~~~math
    \ln p\ge (L-2t+1)h+E_F(b)-(q-1)(b+t)h+\tfrac t2\ln128 .
~~~

Taking $b=t$ and using $2qh\le8(\ln2)/11$ gives $Lh\le\ln p$. Now $Kh\le\ln2$, hence $qh<1/4$ and $(q+1)h<1/2$. This proves (1).

## An earlier threshold from the degree of the marked factor

Assume either order condition in Theorem 1 and $K$ sufficiently large. If $2L H_{n-1}\ge\ln p$ and $\mathcal R$ is nonempty, there is a nontorsion irreducible factor $P$ of $F$ reducing to zero at $y$, of degree $d$ and log measure $H$, with

~~~math
        \boxed{\displaystyle
              LH+c d K^{1/3}\ln K\le\ln p .}                         \tag{7}
~~~

Indeed $h_F\lt \ln p/L\le2H_{n-1}$, so $F=P C$ with $C$ cyclotomic, allowing repetitions. Here $H=h_F\asymp1/K$. The [cyclotomic comparison (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) yields $E_F(b)\gg E_P(b)$ for $b\ge t$. The [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $E_P(\lceil dH^{-9}\rceil)\gg dK^{1/3}\ln K$. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
        E_P(d)\gg dK^{1/3},\qquad
        E_P(\lfloor c_0 d K^{1/3}\rfloor)\gg dK^{1/3}\ln K
~~~

for any fixed $c_0>0$ and $K$ sufficiently large. For the first bound compare first at a sufficiently large fixed multiple of $d$ and use subadditivity. The additive error $O(d)$ is absorbed in both bounds. Using (1) at $b=t$ now gives $dK^{1/3}\ll n$. Choose $c_0$ sufficiently small and take $b=\max(t,\lfloor c_0 d K^{1/3}\rfloor)$ in (1). Since $b\le t+c_0dK^{1/3}$ the second bound proves (7).

## Escape at the final angular excess

Assume failure of uniform binary growth and take the [selected graphs and lifting unit](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product). Write $y$ for the multiplier, $P$ for the minimal polynomial of the unit, $d=\deg P$, $H=h_P$, $T=\ln(1/H)$, $S$ for the ordinary log binary support at width $n$, $\rho=S/n$, and $Q$ for twice $S$ less the log support at width $2n$. For the Perron probability $\pi$ of that graph write

~~~math
      W_L(r)=\prod_{i\lt L}\left|\sum_{x\in\mathbb F_p}
                       \pi(x)e^{2\pi i r y^i x/p}\right|^2 .
~~~

**Theorem 2.** There are absolute $c,C>0$ such that, for all sufficiently large selected indices,

~~~math
  \boxed{\begin{gathered}
       LH+E_P(L)\ge\ln p+C QH^{1/3}
       \\ \Longrightarrow\quad
       \min_{r\ne0}B_L(r)\ge c/H,\qquad
       \max_{r\ne0}W_L(r)\le e^{-c T/H},\qquad
       \max_{r\ne0}\prod_{i\lt L}|\cos(\pi v_i(r))|\le e^{-c/H}.
  \end{gathered}}                                                     \tag{8}
~~~

In particular (8) applies when $LH\ge\ln p-c_1Q$ for a sufficiently small absolute $c_1>0$. Indeed the [native cost at the original width](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-modular-relation-lattice-at-the-transition) is $nH+\Theta(Q)$ and the trial using all shifts of $P$ costs at most $nH+E_P(n)+d\ln\sqrt2$. We use the [selected estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction),

~~~math
      H\sim\rho\longrightarrow0,\qquad Q=o(nH),\qquad
         E_P(n)\ll Q,\qquad d\ll QH^{1/3}/T .
~~~

Thus $E_P(n)\asymp Q$. By the width comparison used in (7), $E_P(v)\ll Q$ throughout $v\le nH^{-2}$, since $\ln(n/d)\gg T$. By monotonicity it suffices to prove (8) for $L\sim\ln p/H$, which includes the first integer satisfying the premise.

### Identifying the common recurrence

Suppose $\mathcal R$ is nonempty. We show that its polynomial from Theorem 1 satisfies

~~~math
          F=P A,\qquad A\text{ cyclotomic},\qquad
                 t\ll QH^{1/3}/T ,                                   \tag{9}
~~~

allowing $A=1$. Here we need only the selected order condition $`\mathop{\mathrm{ord}}_p(y)\ge n`$.

Use the [short native minimizer and its cyclotomic estimate](each-additional-derivative-costs-more-than-the-previous-one.md#charging-the-cyclotomic-part-only-once) for one copy of $P$. More explicitly, at some width $w\asymp Q\rho^{-4/3}=o(n)$ the greatest-rank minimizer of log covolume plus $\lambda$ times codimension in the native kernel, $\lambda=(\ln(1/\rho))^{-8}$, consists of all fitting multiples of $J=P C_0$ with $C_0$ cyclotomic. Its degree $k$ satisfies

~~~math
            k\ll d+Q\rho^{2/5}\ln(1/\rho)\ll QH^{1/3}/T .
~~~

This uses the bound before rounding to the larger error in that argument. Every rank-one orthogonal quotient of the minimizing lattice by a primitive sublattice has length at most $e^\lambda$, by comparing costs. Thus any vector pairing integrally with this lattice and of length at most $1/2$ pairs to zero. Otherwise the quotient by the kernel of that pairing has length at least two.

For each orbit take its short interval of energy at most $1/4$. Every $w$-site window therein pairs integrally with the minimizer since $P(y)=0\bmod p$. Therefore $J$ annihilates the word on the interval. This gives at least $t$ consecutive zero outputs and hence $F\mid J$ by the minimal recurrence argument. The shifts of $J$ at $w$ have log covolume at most $wH+E_P(w)+d\lambda=o(w)$ by the trial using $P$. A cyclotomic factor of $J$ reducing to zero at $y$ would contradict the cycle estimate on $w$ sites since $k=o(w)$ and the order is at least $n$. As $F(y)=0$, this proves (9).

### Keeping the determinant at the longer width

We claim, at $s=L-2t+1$,

~~~math
                 E_F(s)\ge E_P(L)-O(QH^{1/3}/T).                     \tag{10}
~~~

Here are the details for extending the [prime stride test (6)–(10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part) to this width. Put $U=\lceil\rho^{-2/5}\rceil$, use the $b\asymp U/T$ primes in $[U,4U]$, and write $v=s-\lfloor s/b\rfloor$. For $A\ne1$ set $a=\deg A$ and $Y=E_A(s)$. The disjoint block bound (5) and the angular width comparison give

~~~math
      Y\gg a\ln(s/a),\qquad E_A(s-v)\gg Y,\qquad E_A(2qs)\ll Y
                          \quad(U\le q\le4U).
~~~

Indeed $\ln(s/a)\ge (2+o(1))T$ by (9) and $Q=o(nH)$, while $\ln b\le (2/5+o(1))T$. The [prime choices for a single copy](each-additional-derivative-costs-more-than-the-previous-one.md#charging-the-cyclotomic-part-only-once) give distinct coprime powered polynomials $P_q$ of degree $d$. [Interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md) gives $E_{P_q}(s)\le E_P(2qs)+dqH\ll Q$.

For clarity, in the notation of the prime stride test the optimizer $\nu$ for $P$ at $v$ has potential error $O(Q/s)$. Its pushes by these primes have individual energy $O(Q)$ by the preceding powered estimate, and cross pairings bounded above by $O(dU(H+Q/s))$ by the coprime resultant bound. Thus the energy of their sum is $O(bQ)$ since $bU(H+Q/s)=o(1)$ and $d\ll Q$. For the part of $A$ on orders divisible by $q$ the interior layer costs $O(Y/q)$ by $E_A(2qs)\ll Y$. Consequently the same averaging in (9) of the test bounds the pairing below by

~~~math
     \mathcal B(\nu,\mu_A)\ge
         -O\left(\sqrt{QY/b}+Ua(H+Q/s)+dY/s\right).
~~~

Adjoin the optimizer of $A$ at $s-v$ shifts as in (10) of that test. The lower bound for $E_F(s)$ is then $E_P(v)+E_A(s-v)+\mathcal B(\nu,\mu_A)-O(t+aQ/s)$. The square root costs an arbitrarily small multiple of $Y$ plus $O(Q/b)$, and the other pairing errors are $o(Y)$. Finally $E_P(L)-E_P(v)\ll Q(t/L+1/b)$ by concavity. Since $Q/b\ll QH^{1/3}/T$, this proves (10). For $A=1$ concavity alone suffices.

Apply (6) and (9)–(10) to obtain

~~~math
         LH+E_P(L)\le \ln p+O(t\ln K+QH^{1/3}/T)
                       \le \ln p+O(QH^{1/3}).
~~~

Choosing $C$ larger than this constant rules out $\mathcal R$. This proves the energy and ordinary binary bounds of (8). The [one-site Perron estimate (7)](escape-of-the-perron-fourier-orbit-at-the-field-size.md#a-one-site-estimate-and-a-bound-on-every-coordinate) gives

~~~math
    -\ln W_L(r)\ge \sum_{i\lt L}\ln(1+c v_i(r)^2/H)
                       \gg T B_L(r)
~~~

by the chord on $[0,1/4]$, proving the remaining bound.

The new energy threshold grows like $1/H$ at escape. Its time still has leading term $\ln p/H$. The argument does not exclude the many almost invariant frequencies known at each fixed fraction of that time, so the uniform growth problem remains open.
