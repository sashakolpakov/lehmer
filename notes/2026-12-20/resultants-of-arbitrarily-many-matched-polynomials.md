# Resultants of arbitrarily many matched polynomials

## The simultaneous bound

Let $n$ be large and write

~~~math
 R=\ln n,\qquad d=n/R,\qquad
 0\le\varepsilon\le\varepsilon_0,\qquad
 \delta=\varepsilon+\frac{\ln R}{R},\qquad
 m=\lfloor (1-\varepsilon)n/R\rfloor ,
~~~

with $\varepsilon_0>0$ a sufficiently small absolute constant. At an $n$-bit prime $p$ take $x$ of order at least $n$, and form the set $A$ of subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Say the input has a [matching at the stated level](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question) when

~~~math
                  |Y+A|\ge2|Y|\qquad
                   (\varnothing\ne Y\subseteq mA).
~~~

To each such input attach its [marked monic irreducible polynomial](randomly-removing-factors-from-an-optimal-relation.md#consequence-for-a-matching). It has degree $(\ln2+O(\sqrt\delta))d$ and log Mahler measure $O(\delta)$. Use any finite list $P_1,\ldots,P_s$ of **distinct** such polynomials, with the same $n,\varepsilon$. We allow different primes. For $i\ne j$ put

~~~math
                  c_{ij}=\ln|\mathop{\mathrm{Res}}(P_i,P_j)| ,
              \qquad c_{ii}=0 .
~~~

**Theorem.** For an absolute $C$ there is a real positive semidefinite matrix $B$ satisfying

~~~math
       \boxed{\displaystyle
          B_{ii}\le Cn\delta,\qquad
          B_{ij}\le Cd\delta-c_{ij}\quad (i\ne j).}                    \tag{1}
~~~

Consequently for any nonnegative real $u_i$,

~~~math
       \boxed{\displaystyle
          \sum_{i\ne j}u_i u_j c_{ij}
             \le Cd\delta\left(R\sum_i u_i^2+
                                      \left(\sum_i u_i\right)^2\right).} \tag{2}
~~~

Thus the matrix of log resultants has operator norm at most $Cd\delta(R+s)$, by replacing a real vector by its absolute values. There is no constraint on the sum of the degrees. When $s\ge R$, the mean log resultant of two distinct members is $O(d\delta)$. One can also replace each $c_{ij}$ in (2) by the sum over rational primes $\ell$ of $\ln\ell$ times the degree of the polynomial gcd of $P_i,P_j$ modulo $\ell$. Indeed that degree is the nullity modulo $\ell$ of the Sylvester matrix, hence is at most the valuation of its determinant.

The [earlier operator bound](../2026-12-19/the-operator-norm-of-simultaneous-resultants-for-one-binary-reading.md#concentration-on-a-few-rows) starts from one binary reading with small support and takes its powers. Here the matches give separate multiples with small shift volumes for all the marked polynomials. The difficulty is that auxiliary factors can occur in many of those multiples. We choose the multiples again using a continuous functional whose error under removal of a single factor is controlled by the degree removed. This gives an extra negative term for each shared factor. A [second consequence](#integer-tests-at-all-cyclotomic-orders-through-a-polynomial-cutoff) concerns simultaneous tests against roots of unity.

## Choosing multiples by the continuous functional

For a monic polynomial $J$ denote its log Mahler measure by $H_J$. Let $T_J(k)$ be the Euclidean volume of the coefficient vectors of its first $k$ consecutive shifts, starting at $J$. Write $E_J(k)=\ln T_J(k)-kH_J$.

For each input use the polynomial $F_i$ and width $w_i$ in the [proof at the original prime](randomly-removing-factors-from-an-optimal-relation.md#returning-to-the-prime-graph). Temporarily drop the subscript. We have $P\mid F$, with $P$ occurring just once, and

~~~math
 \begin{gathered}
        D=\deg F=(\ln2+O(\delta))d,\qquad
        n-D\le w\le n,\qquad E_F(w-D)\ll n\delta,\qquad H_F\ll\delta,
        \\ \ln T_F(w-D)+tD\le \ln T_J(w-j)+tj
              \quad(P\mid J\mid F,\ j=\deg J),
        \\ t=\ln m-10\ln\ln m=R-O(\ln R).
 \end{gathered}                                                       \tag{3}
~~~

All divisors are monic and integral. After decreasing $\varepsilon_0$, no $F_i$ can contain $P_j$ for $j\ne i$, by the degree bounds.

On the unit circle of mass one put $V(x)=-\ln|1-e^{2\pi i x}|$. For each polynomial $J$ form $\mu_J$ by taking one Poisson probability for every root $\alpha$ with multiplicity, at $\alpha$ if $|\alpha|\le1$ and at $1/\bar\alpha$ otherwise, with boundary points interpreted as atoms. Write

~~~math
          b(f,g)=\int (V*f)\,dg,\qquad
          \mathcal E(f)=b(f,f)=\sum_{k\ge1}|\widehat f(k)|^2/k .
~~~

We use this positive semidefinite pairing on bounded real densities, and the integral for pairings with measures where finite. For $j=\deg J$ use the functional

~~~math
      L_w(J)=\sup_{0\le v\le w,\ \int v=j}
                          \left(b(\mu_J,v)-\tfrac12\mathcal E(v)\right).
~~~

By the [circle variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials), for all divisors used here there is an optimizing density $\nu_J$ and $h_J\ge0$, with $\bar h_J=\int h_J$, satisfying

~~~math
 \begin{aligned}
     &V*(\mu_J-\nu_J)=h_J-\bar h_J,
     \\ &E_J(w-j)\le L_w(J)=(w-j)\bar h_J+\tfrac12\mathcal E(\nu_J)
                        \le E_J(w-j)+j/2 .
 \end{aligned}                                                        \tag{4}
~~~

The potential inequality $`V*\nu_J\le V*\mu_J+\bar h_J`$ holds everywhere by continuity away from upward logarithmic singularities. The required ratio $w/j$ tends to infinity uniformly by (3).

Among the divisors $P\mid G\mid F$ choose a minimizer of

~~~math
                         L_w(G)+\tfrac34 R\deg G .
~~~

For $g=\deg G$, comparison with $F$ and (3)–(4) give

~~~math
   (t-H_F)(D-g)-D/2
      \ \le\ L_w(G)-L_w(F)\ \le\ \tfrac34 R(D-g).
~~~

Indeed $H_G\le H_F$ by multiplicativity. Thus $D-g\ll d/R$ and $L_w(G)\ll n\delta$. Restoring subscripts put $g_i=\deg G_i$, $\nu_i=\nu_{G_i}$ and $\eta_i=\bar h_{G_i}$ at width $w_i$. We have

~~~math
        \mathcal E(\nu_i)\ll n\delta,\qquad
        H_{G_i}+\eta_i\ll\delta,\qquad \int\nu_i=g_i\ll d .           \tag{5}
~~~

## Removing one extra factor

For every monic irreducible $Q\mid G_i/P_i$ we claim

~~~math
             \boxed{\displaystyle
                       b(\nu_i,\mu_Q)\le -\tfrac18 R\deg Q .}          \tag{6}
~~~

Drop the subscript and write $a=\deg Q$. Let $\sigma_Q$ be $\mu_Q$ smoothed by the Poisson kernel at radius $\exp(-1/w)$. The [smoothing estimates (4)–(5)](randomly-removing-factors-from-an-optimal-relation.md#a-smoothed-norm-with-leading-constant-one) give

~~~math
   \mathcal E(\sigma_Q)\le a(\ln w+C),\qquad
                |b(\mu_Q-\sigma_Q,v)|\le Ca
                    \quad(0\le v\le w).
~~~

Here $Q$ itself is squarefree, even when repeated in $G$, and $H_Q\le H_F\le1$. For any $v$ in the supremum defining $L_w(G/Q)$ we have $\int v=g-a$ and

~~~math
 \begin{aligned}
    b(\mu_{G/Q},v)-\tfrac12\mathcal E(v)
       &\le (w-g+a)\eta+b(\nu-\sigma_Q,v)-\tfrac12\mathcal E(v)+Ca
       \\ &\le (w-g+a)\eta+\tfrac12\mathcal E(\nu-\sigma_Q)+Ca .
 \end{aligned}
~~~

The first line uses $\int vh_G\le w\eta$, the second nonnegativity of $\mathcal E(v-\nu+\sigma_Q)$. Subtract $L_w(G)$ using (4). By the choice of $G$,

~~~math
      \tfrac34 Ra
         \le L_w(G/Q)-L_w(G)
         \le a\eta-b(\nu,\mu_Q)+\tfrac12 a\ln w+O(a).
~~~

As $\ln w\le R$, this proves (6). Using the discrete estimate for both terms here would have introduced an error of order $g$ even for $a=1$.

## The common Gram matrix

For coprime monic integer polynomials $J,K$ with nonzero constant terms, the [folded distance inequality](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) gives

~~~math
    b(\mu_J,\mu_K)\le
       H_J\deg K+H_K\deg J-\ln|\mathop{\mathrm{Res}}(J,K)|.          \tag{7}
~~~

For $i\ne j$ write $G_j=U_{ij}V_{ij}$, putting in $U_{ij}$ all copies in $G_j$ of factors also present in $G_i$. Write $a_{ij}=\deg U_{ij}$. Thus $P_j\mid V_{ij}$, and $P_i$ does not divide $U_{ij}$. Apply (6) once per copy in $U_{ij}$ and (7) to $G_i,V_{ij}$. Using (4)–(5),

~~~math
 \begin{aligned}
     b(\nu_i,\nu_j)
        &\le b(\nu_i,\mu_{G_j})+g_i\eta_j
        \\ &\le -R a_{ij}/8+b(\mu_{G_i},\mu_{V_{ij}})
                                  +\eta_i\deg V_{ij}+g_i\eta_j
        \\ &\le Cd\delta-c_{ij}-R a_{ij}/8 .
 \end{aligned}
~~~

Indeed $`\mathop{\mathrm{Res}}(P_i,P_j)`$ divides the nonzero integer $`\mathop{\mathrm{Res}}(G_i,V_{ij})`$. Set $B_{ij}=b(\nu_i,\nu_j)$ also on the diagonal. The Fourier formula makes this a positive semidefinite matrix, with diagonal bounded by (5). This proves (1) and (2). By symmetry we may strengthen both bounds by replacing $c_{ij}$ for $i\ne j$ with

~~~math
                      c_{ij}+\frac R{16}(a_{ij}+a_{ji}).              \tag{8}
~~~

## Integer tests at all cyclotomic orders through a polynomial cutoff

Fix $A_0>0$ and take every integer $1\le l\le n^{A_0}$ at once. Write $b_l=\varphi(l)$ for the degree of $\Phi_l$. Define

~~~math
 t_{il}=
 \begin{cases}
     \ln|\mathop{\mathrm{Res}}(P_i,\Phi_l)|,& \Phi_l\nmid G_i,
     \\ R b_l/8,&\Phi_l\mid G_i .
 \end{cases}
~~~

For any probability vector $u$ on the list, with $(z)_+=\max(z,0)$,

~~~math
   \boxed{\displaystyle
       \sum_{l\le n^{A_0}}
        \frac{\left(\sum_i u_i t_{il}-C\delta b_l\right)_+^2}{b_l}
       \ll_{A_0} n\delta\left(1+R\sum_i u_i^2\right).}                \tag{9}
~~~

In particular the same bound holds with $t_{il}$ replaced by the smaller of the two entries in its definition, a test using only the marked polynomials. Compared with the [cyclotomic tests at a single reading](../2026-12-19/the-size-of-many-cyclotomic-resultants-at-one-small-binary-count.md#the-determinant-estimate), here the estimates apply to distinct matched polynomials. We allow a polynomial cutoff of any fixed exponent and charge an additive tolerance $C\delta b_l$ before squaring.

For the proof put $W=n^{2A_0+2}$ and let $\lambda_l$ be the Poisson smoothing of $\mu_{\Phi_l}$ at radius $e^{-1/W}$. Then

~~~math
 \begin{aligned}
        \mathcal E(\lambda_l)&\le b_l(\ln W+C),
        \\ b(\lambda_l,\lambda_k)&\le b_l b_k/W \qquad(l\ne k),
        \\ b(\nu_i,\lambda_l)&\le C\delta b_l-t_{il}.
 \end{aligned}                                                        \tag{10}
~~~

Indeed smoothing one argument increases its log potential by at most $1/(2W)$ per unit of mass, since $|1-e^{-1/W}z|\ge e^{-1/(2W)}|1-z|$ on the closed disk. Smoothing both arguments costs at most $1/W$ per pair. For the first bound use the nonzero integer discriminant on different roots and evaluate the smoothed diagonal as $-\ln(1-e^{-2/W})$ per root, using $b_l\le W$. The second follows from (7). For the third bound, before smoothing use (6) if $\Phi_l\mid G_i$. Otherwise apply (4) and (7) to obtain

~~~math
        b(\nu_i,\mu_{\Phi_l})
        \le (H_{G_i}+\eta_i)b_l-\ln|\mathop{\mathrm{Res}}(P_i,\Phi_l)|.
~~~

Smoothing costs at most $g_i b_l/(2W)\ll\delta b_l$. This proves (10).

For any coefficients $v_l\ge0$ the first two bounds in (10) give

~~~math
    \mathcal E\left(\sum_l v_l\lambda_l\right)
        \le (\ln W+C)\sum_l b_l v_l^2+\frac{(\sum_l b_l v_l)^2}{W}
        \ll_{A_0} R\sum_l b_l v_l^2 ,
~~~

using $\sum_l b_l\le n^{2A_0}$ and Cauchy–Schwarz. Set $f_l=(\sum_i u_i t_{il}-C\delta b_l)_+$ and $v_l=f_l/b_l$. By the last bound in (10) and Fourier Cauchy–Schwarz,

~~~math
       \sum_l f_l^2/b_l\le
         -b\left(\sum_i u_i\nu_i,\sum_l v_l\lambda_l\right)
         \le\sqrt{\mathcal E\left(\sum_i u_i\nu_i\right)
                       \mathcal E\left(\sum_l v_l\lambda_l\right)} .
~~~

Use (1) to bound the first energy by $Cd\delta(1+R\sum_i u_i^2)$. This proves (9).

## Lifting the tests to one source

Suppose the list consists of the minimal polynomials of $\alpha^{q_i}$ for a single nontorsion algebraic unit $\alpha$ and distinct primes $q_i$. Assume also that these powers preserve its degree and $s\ge R$. For instance the [power identification at every prime](the-polynomial-for-a-matching-and-its-powers.md#the-degree-and-uniqueness-at-every-prime) gives the power and degree conditions for matched powers of a matched base within its stated cutoff.

Let $P$ be the minimal polynomial of $\alpha$. There is an exceptional set $\mathcal Z$ of orders with

~~~math
       \boxed{\displaystyle
         \sum_{l\in\mathcal Z}\varphi(l)\ll\frac{\delta d}{R},
         \qquad
         \sum_{\substack{l\le n^{A_0}\\ l\notin\mathcal Z}}
            \frac{\left(\ln|\mathop{\mathrm{Res}}(P,\Phi_l)|
                             -C'\delta\varphi(l)\right)_+^2}{\varphi(l)}
                              \ll_{A_0} n\delta .}                    \tag{11}
~~~

Take $\mathcal Z$ to consist of the tested orders for which $\Phi_l$ occurs in at least $s/4$ of the $G_i$. For each such $l$ its contribution to $\sum_{i\ne j}a_{ij}$ is at least $s^2 b_l/32$ for large $n$. Apply (2) with (8) at $u_i=1/s$ to get the first bound in (11).

Uniformly for $l\le n^{A_0}$ the number of distinct prime divisors of $l$ is $O_{A_0}(R/\ln R)$, since $k$ distinct primes have product at least $k!$. Thus for $l\notin\mathcal Z$ at least half the indices have both $q_i\nmid l$ and $\Phi_l\nmid G_i$. At each of those indices,

~~~math
       t_{il}
       =\ln|\mathop{\mathrm{Res}}(P,\Phi_l(T^{q_i}))|
       \ge\ln|\mathop{\mathrm{Res}}(P,\Phi_l)|.
~~~

The equality uses degree preservation and the inequality uses $\Phi_l(T)\mid\Phi_l(T^{q_i})$ and integrality of the other nonzero resultant. Use (9) at the uniform vector to finish (11).

These bounds require simultaneous matchings to give the stated savings in the mean. It remains open whether some fixed $0<c<1$ excludes matchings at level $\lfloor cn/\ln n\rfloor$ for all sufficiently large inputs.
