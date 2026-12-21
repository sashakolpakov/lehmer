# The actual deletion loss at fixed frequencies

The numerical bound on the log loss after $t$ deletions uses $tu$, where $u=(\ln2)/L$. The natural comparison for a particular group $G$ of period $r$ uses $t(\ln|G|)/r$. This distinction matters even when the two rates differ by a very small constant. With the actual rate it suffices to prove **any divergence of an additive saving**.

We identify the precise obstruction for a fixed list of frequencies. At fixed deletion length and large prime period, each missed coverage gives an entire quotient of the generating orbit. Every root of modulus one in its defining polynomial must be simple and must occur in the frequency list.

## The additive test

Use the [bounded Fourier sums](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#the-finite-test) with a fixed integer $L\ge68$. Thus $r$ is prime, $m=r-t$, the orbit $a_i=T^i a$ generates $G$, and

~~~math
     T^r=1,\qquad \sum_{i\lt r}a_i=0,\qquad
     \gcd(r,|G|)=1,\qquad b=\ln|G|\le m u .
~~~

Fix $k\ge2$ and a list $\omega=(\omega_1,\ldots,\omega_{k-1})$ of points on the unit circle such that

~~~math
       \omega_{k-j}=\overline{\omega_j},\qquad
       \sum_{j=1}^{k-1}|\omega_j-e^{2\pi i j/k}|<1/(10k).
~~~

At period $r$ round each point to the nearest $`r`$th root, preserving conjugation, and retain $-1$ in slot $k/2$ for even $k$. Break any ties consistently. Call the resulting list $\xi$. At every sufficiently large $r$ it satisfies (1) of the bounded Fourier test. For integers $t\ge k^4$, $Y$ is the set of distinct readings with digits from $-512$ to $512$ on the first $m$ sites and all interval sums at the frequencies $\xi_j$ bounded in modulus by $2048k$.

Put

~~~math
               A(G)=\frac{tb}{r}-\ln\frac{|G|}{|Y|}.
~~~

Here is an equivalent form of the positive gap. For **some** $L\ge68$, for every fixed $k,\omega$ and every fixed $0<\delta<u$,

~~~math
 \boxed{\displaystyle
      \lim_{t\to\infty}\liminf_{\substack{r\to\infty\\ r\ {\rm prime}}}
           \ \min_{G,T,a:\ b\ge\delta r} A(G)=+\infty .}               \tag{1}
~~~

Use infinity for empty minima. The lower density condition excludes the trivial group. The improvement in (1) can depend on all the fixed parameters, and its quotient by $t$ can tend to zero.

For a positive gap take $L$ with $u$ strictly below that gap in logarithmic units. The [coverage implication](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#why-a-fixed-gap-forces-coverage) gives $A(G)\ge\delta t$ in the stated order of limits. Conversely if the gap fails, at any $L$ fix a nontorsion unit of log measure $0<h<u$. Choose a single list containing all its neutral conjugates by the [simultaneous approximation argument](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#approximating-every-neutral-conjugate-on-one-grid), filling unused slots by the unperturbed roots. Take $\delta=h/2$. For every sufficiently large fixed $t$ and arbitrarily large primes $r$, the groups built there have $b=rh+O(1)$ and $\ln|Y|\le(r-t)h+O(1)$ with constants independent of $t$. Hence $A(G)\le O(1)$ and (1) fails.

## Which lists can support a loss

Call a monic integer polynomial $P$ admissible for $\omega$ if it has unit constant term, has no cyclotomic factor, and all its roots on the unit circle are simple and belong to the list $\omega$. This includes all hyperbolic unit polynomials, where hyperbolic means that no root lies on the circle. Let

~~~math
      h_\omega(L)=\sup\{\ln M(P):P\text{ admissible for }\omega,
                                       \ \ln M(P)\lt u\}.
~~~

Include the constant polynomial one. Then

~~~math
  \boxed{\displaystyle
       \lim_{t\to\infty}\limsup_{\substack{r\to\infty\\r\ {\rm prime}}}
          \ \max_{G,T,a} \frac1t\ln\frac{|G|}{|Y|}
                  = h_\omega(L).}                                    \tag{2}
~~~

At each sufficiently large fixed $t$ and all sufficiently large primes $r$ in terms of the fixed data, any $Y\ne G$ gives an admissible polynomial $P$ with $0<\ln M(P)<u$ and $\deg P\le t$. Moreover there is a surjection intertwining the actions of $T$ and multiplication by $X$,

~~~math
        \boxed{\displaystyle
            G\longrightarrow \mathbb Z[X]/(P,\Phi_r),
                   \qquad a\longmapsto 1 .}                          \tag{3}
~~~

Here $\Phi_r=1+X+\cdots+X^{r-1}$. In particular, if the list omits at least one neutral conjugate of each nonhyperbolic irreducible nontorsion unit polynomial below the cutoff, the only possible failures come from hyperbolic polynomials. This applies, for instance, to the exact unperturbed grid for every fixed $k$.

## A complementary determinant on the deleted positions

Use the [last equal pair](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#why-a-fixed-gap-forces-coverage) at width $j$. We recall the data needed for this calculation. Write $S e_i=e_{i+1\bmod r}$ on the full real coefficient space and

~~~math
 D(z)=(1-(1-1/k)z)\prod_{\nu=1}^{k-1}
               (1-(1-1/r)\overline{\xi_\nu}z),\qquad B=D(S).
~~~

Use the transformed lattice $B^{-1}\Lambda$ for the integer kernel $\Lambda$ of reading the whole cycle. At width $j$ take its intersection $M_j$ with the subspace where the last $r-j$ coordinates after applying $B$ vanish. The determinant minimizer $N_j$ in this subspace has codimension $d$, where $1\le d\le t$, $m-j\le d$. The saturation of $BN_j$ is generated by the $j-d$ fitting shifts of a monic integer polynomial $F$ with unit constant term and degree $d$. We have

~~~math
            0< h=\ln M(F)\lt u,\qquad
            H=F(T)G\ne G,\qquad
            [\mathop{\mathrm{sat}}(BN_j):BN_j]=|H|.
~~~

The strict measure inequality holds at fixed $t$ for all sufficiently large $r$ by the [finite degree argument](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#passing-to-a-quotient-without-changing-the-projected-lattice). In particular only finitely many $F$ occur. Let $J$ be the projection of $M_j$ perpendicular to $N_j$ in the width-$`j`$ space. Optimality gives $\det J\ge16^d$.

Set $\ell=r-j+d$ and let $V_{r-j}$ be the volume of the last $r-j$ rows of $B$. We have
$\det M_j=|G|V_{r-j}/|\det B|$. Write $U_\ell$ for the matrix of the last $\ell$ coordinate vectors in the full cycle. If $F(S)$ is invertible then the complementary volume formula gives

~~~math
   \det J=
    \frac{|G/H|}{|\det F(S)|}\,
    \frac{V_{r-j}}{
       \mathop{\mathrm{vol}}\big((B F(S)^{-1})^{\mathsf T}U_\ell\big)}.  \tag{4}
~~~

Here the volume of a matrix is its column volume. Indeed $B^{-1}F(S)$ on the first $j-d$ coordinate vectors gives the transformed fitting shifts, without wraparound. Their volume times $|H|$ is $\det N_j$. For any invertible matrix $C$ the volume on the first $r-\ell$ coordinate vectors is $|\det C|$ times the volume of $C^{-\mathsf T}U_\ell$, by complementary minors. Use this identity for $C=B^{-1}F(S)$ and divide $\det M_j$ by $\det N_j$.

## Localization by the complementary determinant

Allow the lists $\xi$ to vary subject to (1) of the [finite test](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#the-finite-test), keeping $t,k,L$ fixed. All implicit constants in this section may depend on these three parameters. Remove the cyclotomic factors from $F$ to obtain $P$. Those factors act invertibly on $G$ by the [prime order argument](deleting-one-short-interval-from-a-prime-cycle.md#the-shorter-interval-under-a-measure-bound). Thus $P(T)G=H$. The generator induces a surjection

~~~math
      \mathcal R=\mathbb Z[X]/(P,\Phi_r)\longrightarrow G/H.
~~~

Write $\kappa$ for the log order of its kernel. As $\Phi_r$ acts on the free integer module modulo $P$ with determinant of absolute value $`|\mathop{\mathrm{Res}}(P,\Phi_r)|`$, we have

~~~math
     |\mathop{\mathrm{Res}}(F,\Phi_r)|\ge
     |\mathop{\mathrm{Res}}(P,\Phi_r)|=e^\kappa |G/H|.
~~~

All these resultants are nonzero since $d<r-1$.

First suppose $F(1)\ne0$. Then $F(S)$ is invertible. Every singular value of the matrix
$Z=(BF(S)^{-1})^{\mathsf T}U_\ell$ is bounded below by a positive constant independent of $r$. Indeed for a real unit vector $y$ of length $\ell$ let $Q_y(z)=\sum_{i=0}^{\ell-1}y_i z^i$. The unitary discrete Fourier transform gives

~~~math
       \|Zy\|_2^2=\frac1r\sum_{z^r=1}
                \left|\frac{D(z)}{F(z)}\right|^2 |Q_y(z)|^2.          \tag{5}
~~~

The shift of the last coordinates contributes only a factor of modulus one. On a fixed small arc about one, $|D|$ is bounded below by (6) of the finite test and its derivative bound $4k$. Also $|F|$ is bounded above uniformly by finiteness. The normalized sum of $|Q_y|^2$ over this arc converges uniformly on the unit sphere to its integral against normalized circle measure. This follows entrywise for the Gram matrix since $\ell\le3t$. That integral has a positive minimum, as no nonzero polynomial vanishes on an arc.

On the other hand $V_{r-j}\le4^{r-j}$ by the row norm bound, and
$`|\det F(S)|=|F(1)|\,|\mathop{\mathrm{Res}}(F,\Phi_r)|`$.
Thus (4) and $\det J\ge16^d$ give

~~~math
                e^\kappa\mathop{\mathrm{vol}}(Z)\ll1 .
~~~

Hence $\kappa=O(1)$ and the largest singular value of $Z$ is bounded. Taking $Q_y=1$ in (5) bounds each summand separately,

~~~math
                 |D(z)|\ll\sqrt r\,|F(z)|\qquad(z^r=1).              \tag{6}
~~~

For any root $\gamma$ of $F$ of modulus one and multiplicity $e$, take the nearest grid point $z$ to $\gamma$. We have $|F(z)|\ll r^{-e}$. By the separation of the frequency slots all but at most one of the factors in $D$ have modulus bounded below by a positive constant depending on $k$. Even the closest factor has modulus at least $1/r$. Thus $e=1$, and the closest slot satisfies

~~~math
                  \min_\nu|\gamma-\xi_\nu|\ll r^{-1/2}.              \tag{7}
~~~

Indeed the first factor of $D$ stays at least $1/k$ and the remaining factors have modulus at least $(1-1/r)^{1/2}|z-\xi_\nu|$.

### The constant mode

If $F(1)=0$ we use continuity before dividing by the full determinant. Write $\mathcal V$ for the volume of the first $j-d$ columns of $B^{-1}F(S)$. At fixed $r$ perturb $F$ to $F_\eta=F+\eta$ for small nonzero real $\eta$. The complementary minors identity gives

~~~math
     |\det B|\,\mathcal V=
       \lim_{\eta\to0}|\det F_\eta(S)|
       \mathop{\mathrm{vol}}\big((BF_\eta(S)^{-1})^{\mathsf T}U_\ell\big).
~~~

This step uses only real volumes. The same arc gives a uniform lower bound for all singular values, and the term at one in (5) gives a largest singular value at least $`|D(1)|/(\sqrt r\,|F_\eta(1)|)`$. Cancel that factor of $|F_\eta(1)|$ against the determinant to find

~~~math
        |\det B|\,\mathcal V\gg
             r^{-1/2}|\mathop{\mathrm{Res}}(F,\Phi_r)|.
~~~

If $X-1$ occurs $e\ge1$ times, the resultant on the right is at least $r^e|G/H|$ since $\Phi_r(1)=r$. But
$\det J=|G/H|V_{r-j}/(|\det B|\mathcal V)\ll r^{1/2-e}$, contradicting $\det J\ge16^d$ for large $r$. This excludes the constant mode.

### Recovering the whole quotient

The kernel of $\mathcal R\to G/H$ now has size $e^\kappa=O(1)<r$. Multiplication by $X$ permutes this kernel with order dividing the prime $r$, so it fixes every element. On the kernel, $\Phi_r$ therefore acts as multiplication by $r$ and also as zero. Its size being less than $r$, the kernel is trivial. Composing $G\to G/H$ with the inverse isomorphism proves (3).

For lists rounded from a fixed $\omega$, (7) forces $\gamma$ to belong to $\omega$ for all sufficiently large $r$. Indeed the possible roots form a finite set at fixed $t$, and the grid rounding error tends to zero. This proves the asserted admissibility, including simplicity.

## Computing the fixed-list limit

Write $b'=\ln|G/H|$. In a failure, use the [quotient bound (14)](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#passing-to-a-quotient-without-changing-the-projected-lattice),

~~~math
  \ln\frac{|G|}{|Y|}\le
     (t+2d)\frac{b'+2k}{r-1}+\ln V_{r-j}-d\ln3 .
~~~

We have $b'\le(r-1)h+d\ln r$ by bounding each evaluation of $\Phi_r$ at a root of $P$ by $r\max(1,|\gamma|)^{r-1}$. Since $h\le h_\omega(L)$, $2h<\ln3$, and $\ln V_{r-j}=O(k^2\ln(2t))$, taking the upper limit in $r$ gives the upper bound in (2) with error $O(k^2\ln(2t)/t)$.

For the lower bound fix any admissible $P$ with $0<h=\ln M(P)<u$. Use $\mathcal A=\mathbb Z[X]/(P)$ and let $\beta$ be the class of $X$. As in the [proof of (12)](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#approximating-every-neutral-conjugate-on-one-grid), for a positive proportion of primes in every sufficiently large dyadic interval,

~~~math
       G=\mathcal A/\Phi_r(\beta)\mathcal A,\quad
       a=1,\quad Tz=\beta z,\qquad b=rh+O_P(1).
~~~

This determinant calculation counts repeated roots with multiplicities. The size and coprimality conditions hold eventually for each fixed $t$.

On $\mathcal A\otimes\mathbb R$ split multiplication by $\beta$ into its stable, neutral and unstable generalized eigenspaces. At each neutral root $\gamma$ the evaluations of the words are bounded by $2048k(1+\pi)$ by summation by parts at the rounded frequency. These evaluations suffice for the neutral component since all neutral roots are simple. On the other components use the [stable and unstable packing argument](the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#realizing-the-limits-at-every-sufficiently-large-prime). In detail, write $T_-$ and $T_+$ for the two restrictions. Apply $T_+^{1-m}$ on the unstable space only. Word values and a bounded fundamental cell of $\mathcal A$ stay in a fixed bounded region after this change, since the powers of $T_-$ and $T_+^{-1}$ are summable in norm even with nontrivial Jordan blocks. The transformed cell has volume proportional to $\exp(-(m-1)h)$. Packing its translates at distinct word values before reduction gives

~~~math
              \ln|Y|\le mh+O_{P,k}(1).
~~~

Hence the lower limit in $t$ of the inner upper limit in (2) is at least $h$. Taking the supremum proves (2). The constant polynomial contributes zero automatically. The same result holds taking a maximum over primes in $[R,2R]$ and then the lower limit in $R$, by the positive proportion just used.
