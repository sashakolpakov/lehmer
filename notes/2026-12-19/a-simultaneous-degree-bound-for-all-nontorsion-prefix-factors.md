# A simultaneous degree bound for all nontorsion prefix factors

A short binary fiber controls a sum over **all** nontorsion factors of an auxiliary polynomial. The factor multiplicities enter cubically. The proof chooses different prime intervals at different factors. If two Frobenius tests share an irreducible factor, the same test can charge both resultants.

## At a minimizing multiplier

Put $n=2^j$. At bit length $4n^2$ choose a prime and multiplier of order at least $4n^2$ minimizing the entropy of the fair binary sum on the first $2n$ powers. Write $a=a_{j+1}$ for this entropy divided by $2n$, with $a_i$ the analogous minimum per site at length $2^i$ and prime bit length $2^{2i}$. At the selected pair take a prefix of length $1\le u\le n/j^3$. Put

~~~math
     t=-\frac1u\ln\max_y\Pr\left(\sum_{l=0}^{u-1}X_l x^l=y\bmod p\right),
       \qquad T=1+\ln(1/t),\qquad Y=\ln j .
~~~

Here $X_l$ are independent fair bits. Fix a constant $K>0$. Suppose $j$ is large, $a,t$ are sufficiently small and

~~~math
                      t^2 Y\le K a j T.                              \tag{1}
~~~

Use the nontorsion unit $\alpha$ giving the same partition on these binary words by the [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). At $\alpha$ take the greatest-rank lattice attaining the minimum log covolume per rank among nonzero sublattices of integer relations at width $u$. Let $F$ be the primitive positive-leading gcd of its rows, written as polynomials. Factor $F$ over the integers as

~~~math
             F=C\prod_{i=1}^r P_i^{m_i},\qquad
             d_i=\deg P_i,\quad H_i=\ln M(P_i),
~~~

with $C$ cyclotomic, allowing a product with repetitions or the constant one, and $P_i$ distinct irreducibles of positive log measure.

**Theorem.** The construction is defined and the following estimates hold.

~~~math
 \boxed{\begin{aligned}
      \sum_i\frac{m_i^3 d_i^2}{H_i}
         &\ll_K \frac{(ut)^2 j}{Y^2 T},
      \\ \sum_i m_i^2 d_i
         &\ll_K \frac{ut\sqrt{jt}}{Y\sqrt T}.
 \end{aligned}}                                                        \tag{2}
~~~

For example when $t\asymp(\ln j/j)^{3/2}$, the second estimate saves a factor of order $(j/\ln j)^{1/4}$ over the degree upper bound $O(ut/T)$ even with the stronger multiplicity weight. For the single selected factor the first inequality has denominator $Y^2 T$. This replaces $(1+\ln(1/a))^2 T$ in the [single factor estimate (2)](longer-gaps-from-the-slope-of-a-short-prefix.md#an-upper-bound-at-every-short-prefix). The improvement for a single factor applies when $a$ decays slowly.

## Preparing the common polynomial

By the [binary atom estimate](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) at this prefix, the minimum slope exists and is at most $48t$. Indeed if all nonzero sublattices had larger slope the lattice cost at threshold $\ln\sqrt2$ would exceed $48ut$ for small $t$. Write $D=\deg F$. By the [shift and degree bounds (6)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#a-small-lattice-slope-forces-large-energy-at-the-irreducible-factor),

~~~math
         H_F=\ln M(F)\ll t,\qquad
         D\ll ut/T,\qquad E_F(u)\ll ut.                                \tag{3}
~~~

Here $E_F(w)$ is the log volume of the first $w$ coefficient shifts minus $w H_F$. The cited shift bounds use only the minimizing lattice and apply to this $F$ also for full substitutions in the polynomial of $\alpha$. The gcd has nonzero constant term and is monic with unit constant term by the measure bound. It contains the minimal polynomial of $\alpha$.

The [unconditional minimum bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) gives $a\gg(Y/j)^3$. Decrease of the binary entropy per site with length and the binary atom estimate give $a\le96t$, so $T=O(Y)$. Every $P_i$ satisfies

~~~math
                      H_i\ge a-O(Dj/n)\ge a/2.                         \tag{4}
~~~

Indeed compare a root at the native minimum length $2n$ using the [entropy upper bound (8)](a-shorter-prefix-upper-bound-for-the-list-at-a-minimizing-multiplier.md#a-second-positive-factor-gives-a-faster-decrease). For the error, (1) and (3) give $Dj/(na)\ll t/(a j^2 T)\ll_K 1/\sqrt{a j^3 T Y}=o(1)$.

## Distributing the test primes

Choose arbitrary real $c_i\ge H_i/t$ with $\sum_i m_i c_i\le C_0$, where $C_0$ exceeds $1+H_F/t$ by (3) and can be fixed absolutely. For each $i$ take all primes $p$ between $X_i$ and $4X_i$, where

~~~math
                     X_i=B\sqrt{j T c_i/H_i}.
~~~

The constant $B$ will be chosen sufficiently large in terms of $K$. We have $X_i\gg\sqrt j$ and $X_i\ll_B j^2$ by (4). Thus $\ln X_i\asymp Y$ and the number $s_i$ of these primes satisfies $s_i\asymp X_i/Y$ by the [elementary prime counts](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides).

For each such pair $i,p$ we need a squarefree monic integral polynomial $B_{ip}$ of degree $d_i$, congruent to $P_i$ modulo $p$, every root of which has absolute logarithmic height $pH_i/d_i$. The following construction works for every odd prime.

Write $P_i(X)=R(X^s)$ with $s$ maximal, and let $\beta$ have minimal polynomial $R$. Take the minimal polynomial of $\beta^p$ if the degree is unchanged. Otherwise take the minimal polynomial of $\beta^p\zeta_p$ with $\zeta_p$ a primitive $p$-th root of unity. In either case this gives a polynomial $J$ of degree $\deg R$ congruent to $R$ modulo $p$ by the [full-degree test construction](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#test-polynomials-of-full-irreducible-degree). The prime upper limit there is used for its volume estimate alone. For clarity, in the degree-drop case the [prime square lemma](../2026-12-18/a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime) gives $\mathbb Q(\beta^p)=\mathbb Q(\beta^{p^2})$ and $1<e=[\mathbb Q(\beta):\mathbb Q(\beta^p)]<p$. Taking the relative norm of $\beta$ and using $\gcd(p,e)=1$ gives a $p$-th root of $\beta^p$ in $\mathbb Q(\beta^p)$, so $\mathbb Q(\beta)=\mathbb Q(\beta^p,\zeta_p)$. The test root generates this field by taking its $p$-th power and recovering the two generators. The conjugates of its $p$-th power with repetition are the $p^2$-th powers of the conjugates of $\beta$. Reducing the two lists of elementary symmetric functions modulo $p$ proves the congruence by Frobenius. The unchanged-degree case uses just one Frobenius. Set $B_{ip}=J(X^s)$. This has distinct roots since $J$ is separable and its constant term is nonzero. The asserted height follows by taking the $s$-th power.

List every irreducible factor $R$ of $B_{ip}$ that does **not** divide $F$. Write $d_R=\deg R$ and $H_R=\ln M(R)$, so $H_R/d_R=p H_i/d_i$. If $R$ appears for several pairs, keep all incidences but give $R$ just one weight

~~~math
                       b_R=\max_{(i,p):R\mid B_{ip}} m_i .
~~~

For fixed $i$ the test polynomials at different primes are disjoint by height. Hence over all primes used at $i$, the sum of the **omitted** factor degrees is at most $d_i H_F/(X_i H_i)$, since all these distinct factors divide $F$. As a fraction of $s_i d_i$ this costs at most

~~~math
        \frac{H_F}{s_i X_i H_i}
              \ll \frac{tY}{B^2 j T c_i}
              \le \frac{t^2Y}{B^2 j T H_i}\ll K/B^2 .
~~~

Fix $B$ large enough to retain at least half.

Define $S=\sum_i s_i m_i^2 d_i$. We have

~~~math
 \begin{aligned}
  \sum_R b_R\ln|\mathrm{Res}(F,R)|&\gg YS,
  \\ \sum_R b_R d_R\ \le\sum_R b_R^2 d_R&\le S,
  \\ \sum_R b_R H_R&\le\sum_i 4m_i s_i X_i H_i
                              \ll_K jT/Y .
 \end{aligned}                                                         \tag{5}
~~~

Indeed $R\mid B_{ip}$ gives $\ln|\mathrm{Res}(P_i,R)|\ge d_R\ln p$ by evaluating the congruence at a root of $R$ and taking the norm. Different incidences for a fixed $R$ have different $i$. Thus the log resultant with $F$ includes all these contributions with multipliers $m_i$, and $b_R\ge m_i$ gives the first line. The other lines follow by counting a maximum at most once per incidence, using $\sum_i m_i c_i\le C_0$.

## The upper bound on mixed angular energies

For a monic polynomial $A$ of degree $d_A$ with nonzero constant term and width $w$ sufficiently large compared to $d_A$ take the optimizing density $\nu_A$ and mean potential error $\eta_A$ in the [angular comparison (4)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy). In the positive semidefinite Fourier inner product with squared norm $\sum_{l\ge1}|\widehat\nu(l)|^2/l$, we have

~~~math
 \begin{aligned}
      w\eta_A+\tfrac12\|\nu_A\|^2&\le E_A(w)+d_A/2,
      \\ \langle\nu_A,\nu_J\rangle
          &\le d_A(H_J+\eta_J)+d_J(H_A+\eta_A)
                                      -\ln|\mathrm{Res}(A,J)|
 \end{aligned}                                                         \tag{6}
~~~

for coprime $A,J$, even at different widths. Here the pairing takes the real part. The second inequality is the [folded resultant comparison](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#a-small-lattice-slope-forces-large-energy-at-the-irreducible-factor).

Use width $u$ at $F$, valid by (3), to obtain
$`\|\nu_F\|^2\ll ut`$ and $\eta_F\ll t$. For each retained $R$ use width $n^4$. The [Vandermonde bound (2)](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) gives $E_R(n^4)\ll d_R(j+H_R)\ll_K d_Rj$. Indeed $H_R\le 4X_i H_i\ll_K\sqrt{jTt}\ll_K j$ at any incidence. Thus

~~~math
             \|\nu_R\|^2\ll_K d_Rj,\qquad
             \eta_R\ll_K d_R j/n^4=o(H_R),
~~~

the last comparison holding uniformly by (4) and $H_R/d_R\ge a/(2n)$.

Write $V=\sum_R b_R\nu_R$. By (5)–(6) and (3) we obtain, for absolute $c>0$,

~~~math
 \begin{aligned}
       \langle\nu_F,V\rangle
           &\le -c Y S+O_K(D jT/Y+tS)
            \le -c Y S+O_K(utj/Y+tS),
       \\ \|V\|^2&\ll_K jS+S jT/Y\ll_K j S.
 \end{aligned}
~~~

In the norm the first term is the diagonal. All cross terms use coprimality since distinct retained irreducibles have been used only once. Unless $S\ll_K utj/Y^2$ already, the first line gives a negative pairing of magnitude $\gg Y S$. Cauchy–Schwarz then gives $Y^2 S^2\ll_K utjS$ as well. Consequently

~~~math
        \sum_i m_i^2 d_i \sqrt{c_i/H_i}
                         \ll_K \frac{ut\sqrt j}{Y\sqrt T}.             \tag{7}
~~~

Let $Z=\sum_i m_i^3d_i^2/H_i>0$ and take $c_i=H_i/t+m_i d_i^2/(H_i Z)$. This choice satisfies $\sum_i m_i c_i\le H_F/t+1$ and makes the left side of (7) at least $\sqrt Z$. This proves the first bound in (2). The second follows by Cauchy–Schwarz using $\sum_i m_i H_i\le H_F$.

## What suffices for growth

Let $d=\deg\alpha$ denote the field degree. Its minimal polynomial has log measure at most $48a$ by the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the slope lower bound by log measure in the [short prefix argument](longer-gaps-from-the-slope-of-a-short-prefix.md#an-upper-bound-at-every-short-prefix). Keeping this term in (2) gives

~~~math
             d\ll_K \frac{ut\sqrt{aj}}{Y\sqrt T}.
~~~

Now $na\ln(a_j/a_{j+1})\ll dj$ by the [half-sum bound (7)](a-single-short-fiber-at-a-changing-minimizer.md#which-prefixes-have-no-collisions-at-all). Hence with $u=\lfloor n/j^3\rfloor$ we have

~~~math
         \ln(a_j/a_{j+1})\ll_K
           \frac{t}{j^{3/2}\sqrt{aT}\,Y}
                    \ll_K\frac1{jY^{3/2}}
~~~

by (1). Therefore it suffices for uniform exponential growth that (1) hold with one fixed $K$ and $t$ sufficiently small at every sufficiently large $j$. Otherwise stated, if uniform growth fails then $a_j\to0$, which is impossible when the log drops are summable.

In particular, it would suffice to show $t=O(a^{1/3})$ at this prefix. Indeed in the failure case that hypothesis would give $t\to0$ and $t^2Y/(ajT)\ll a^{-1/3}Y/j\ll1$. The assertion also follows for this special exponent from the single factor bound by summing its tail. The additional estimate in (2) controls all the other factors of the same lattice gcd at the same time. The required uniform upper estimate on the prefix cost is open.
