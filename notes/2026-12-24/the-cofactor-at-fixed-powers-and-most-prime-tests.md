# The cofactor at fixed powers and most prime tests

## A quadratic restriction on every mixed product

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d\to\infty$. Use

~~~math
      J=\ln d,\quad \ell=\ln J,\quad Z=J/\ell,\quad X=dJ/2,
       \qquad H_P=\ln M(P)\sim 9/(4Z^3).
~~~

For a monic polynomial $F$ write $`H_F=\ln M(F)`$ and let $`E_F(v)`$ be the log Euclidean volume of its first $v$ coefficient shifts less $`vH_F`$. Write $F^{[k]}$ for the monic polynomial on the $`k`$th powers of its roots, **retaining multiplicities**. Let

~~~math
       P_k=\mathop{\mathrm{minpoly}}(\alpha^k),\qquad
       d_k=\deg P_k,\qquad e_k=d/d_k\le k,\qquad P^{[k]}=P_k^{e_k}.
~~~

Suppose $G=PR$ is a monic integral unit polynomial with

~~~math
           n\asymp X,\qquad D=\deg G=o(X),\qquad
                 H_G=o(1),\qquad E_G(n)=o(X).                       \tag{1}
~~~

Such a multiple is necessary if the log number of distinct ordinary binary sums at $\alpha$ in $n$ positions is $o(n)$. The same applies to a slow prime reading with $P$ as a marked factor, under the [prime and binary hypotheses of (5)](the-full-gram-excess-at-half-the-prime-weight.md#what-a-slow-binary-reading-would-require).

**Theorem.** For any fixed finite collection of nonnegative integer multiplicities $`a_k,b_k`$ on positive integers, put

~~~math
     F=\prod_k (P^{[k]})^{a_k}(R^{[k]})^{b_k},\qquad
                          m=\sum_k(a_k+b_k)>0 .
~~~

Take an integer $B=O(X)$ with $D=o(B)$ and $\liminf 2B/(dZ)\ge1$. Then

~~~math
           \boxed{\displaystyle
      E_F(mB-\deg F)=X\sum_k e_k(a_k-b_k)^2+o(X).}                   \tag{2}
~~~

For example $`E_R(n)\sim X`$. For each fixed $k$, $`E_{R^{[k]}}(n)\sim e_kX`$. This determines the entire leading cost of the cofactor at these widths, including when it has repeated or cyclotomic factors. The hypotheses do not assert that such a cofactor exists.

## A simultaneous requirement at almost every tested prime

Set $f=\deg R$ and $Y=4Z^2\ln Z/3$. Fix $`0\lt c_1\lt c_2\lt1`$. For all but $o(Z^2)$ primes $q$ in $`[c_1Y,c_2Y]`$, simultaneously for any fixed finite collection of ordered pairs of positive integers $k,l$, the following resultants are nonzero and satisfy

~~~math
 \boxed{\displaystyle
       \ln|\mathop{\mathrm{Res}}(R^{[k]},P^{[ql]})|
          \le d k H_R+f ql H_P
                    -\big(e_k\mathbf1_{k=l}+o(1)\big)d\ln q .}       \tag{3}
~~~

There are $\asymp Z^2$ primes in this interval. We will prove a two-sided asymptotic for the underlying density pairings. The passage to resultants gives one side only. In particular the diagonal $k=l=1$ in (3) forces

~~~math
                              f/(d Z)\longrightarrow\infty .
~~~

Indeed $`f q H_P\ge(1-o(1))d\ln q`$ there by integrality, and $\ln q\sim 2\ell$, $`Y H_P\sim 3\ell/Z`$. One may take $`c_2`$ arbitrarily small but fixed. The degree consequence also follows by optimizing the prime range in the [binary prefix argument](a-three-sevenths-bound-for-binary-prefixes.md#applying-the-prime-tests-at-the-least-height). The more specific restriction in (3) concerns the same cofactor at several powers and the individual primes.

## The fixed power densities

Use the [circle formulas and cancellation (2)–(3)](the-full-gram-excess-at-half-the-prime-weight.md#a-positive-density-with-small-energy). In particular $`V(x)=-\ln|2\sin\pi x|`$ on the unit circle in turns, $`\mathcal B(y,z)=\int(V*y)\,dz`$, and $`\|z\|^2=\mathcal B(z,z)`$. The folded measure $`\mu_F`$ has one Poisson probability per root, including boundary point masses. Pushforward $`T_k`$ by multiplication by $k$ preserves mass and bounds on densities, with $`\|T_k z\|^2\le k\|z\|^2`$ by Fourier expansion. It takes $`\mu_F`$ to $`\mu_{F^{[k]}}`$. The sine product gives the following rule. If

~~~math
      V*(\mu_F-z)=h-\delta,\qquad h\ge0,\quad \int h=\delta,
~~~

then $`T_kz`$ satisfies the same condition for $F^{[k]}$ with error $k\delta$, since the new potential is the sum over the $k$ preimages.

Let $\nu$ optimize for $P$ at shift width $`v_0=\lceil dJ^6\rceil`$. Its error is $`\delta_0=O(J^{-5})`$. Over the odd primes $q\le Y$ preserving degree at $\alpha$, take $`u_q=3(1-q/Y)/(2Z)`$. In all sums below these are the tested primes. We have

~~~math
   \left\|\nu+\sum_q u_q T_q\nu\right\|^2=o(X),\qquad
   \sum_q u_q\ln q\sim J,\qquad
   \sum_q u_q=O(Z),\qquad \sum_q q u_q=O(Z^3\ell).                  \tag{4}
~~~

The prime sums use the [linear weights in the cancellation calculation](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#cancellation-at-the-optimal-density). Omitting the at most $`\log_2 d`$ degree drops costs $O(J\ell/Z)=o(J)$ in the logarithmic sum.

Put $`\sigma_k=T_k\nu/e_k`$. It has mass $`d_k`$ and error $`\delta_k=k\delta_0/e_k`$ for $`P_k`$. Also $`H_{P_k}=kH_P/e_k`$. We prove

~~~math
            \mathcal B(\sigma_k,\sigma_l)
                       =\mathbf1_{k=l}\,d_kJ+o(X) .                 \tag{5}
~~~

First $`\|\sigma_k\|^2=O_k(X)`$ by pushforward. For $k\ne ql$ the absolute heights $`kH_P/d`$ and $`qlH_P/d`$ are distinct. Thus the [folded resultant inequality (7)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities), using the two potential errors, gives

~~~math
 \begin{aligned}
    \mathcal B(\sigma_k,T_q\sigma_l)
        &\le d_l(H_{P_k}+\delta_k)+d_k q(H_{P_l}+\delta_l)
                                   -\mathbf1_{k=l}d_k\ln q .
 \end{aligned}                                                       \tag{6}
~~~

Indeed the second polynomial is $`P_l^{[q]}`$. On the diagonal it agrees with $`P_k`$ modulo $q$ by Frobenius, so its value at a root of $`P_k`$ lies in $q$ times the ring of integers. The absolute norm is at least $`q^{d_k}`$. The same upper comparison for $q=1$ and $k\ne l$ gives $`\mathcal B(\sigma_k,\sigma_l)\le o(X)`$.

Apply $`T_l/e_l`$ to (4) and pair with $`\sigma_k`$. In the weighted sum from (6) the first two terms total $`O_{k,l}(d\ell)=o(X)`$. Any exception $q=k/l$ is fixed and costs $`O_{k,l}(X/Z)=o(X)`$ by Cauchy–Schwarz. It follows that

~~~math
             \mathcal B(\sigma_k,\sigma_l)
                         \ge\mathbf1_{k=l}d_kJ-o(X).
~~~

For the diagonal upper bound, $`\sigma_k`$ is admissible at width $`v_0`$ for $`P_k`$ since its cap is at most $`(v_0+d)/e_k\le v_0+d_k`$. Its trial value is at least $`\|\sigma_k\|^2/2-d_k\delta_k`$ by the potential bound. The circle formulas and the Vandermonde estimate for the squarefree $`P_k`$ bound that value by $`d_kJ/2+o(X)`$. This proves (5). In particular

~~~math
             \mathcal B(T_k\nu,T_l\nu)
                      =2X e_k\mathbf1_{k=l}+o(X).                   \tag{7}
~~~

## The cofactor has the opposite density in the energy seminorm

At common cap $B$ let $`z_G,z_P`$ optimize for $G,P$ at shift widths $B-D,B-d$. The [monotonicity lemma at a fixed cap](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap) gives

~~~math
             z_R=z_G-z_P\ge0,\qquad \int z_R=f,\qquad
       V*(\mu_R-z_R)=h_R-\epsilon_R,\quad
                  h_R\ge0,\quad\int h_R=\epsilon_R .
~~~

Both $`\epsilon_R`$ and the error for $`z_P`$ are bounded by the error $`\delta_G`$ for $`z_G`$. The excess of $G$ at width $B-D$ is $o(X)$ by (1), since the excess is nondecreasing and subadditive by orthogonalization of consecutive shifts, and $B=O(n)$. Thus

~~~math
                 \|z_G\|^2=o(X),\qquad B\delta_G=o(X).               \tag{8}
~~~

The [short Gram estimate (1)](the-full-gram-excess-at-half-the-prime-weight.md#the-width-where-the-leading-term-is-already-present) gives $`E_P(B-d)\sim X`$ since $\ln B\sim J$. The same holds at $`v_0`$. The maximized functionals differ by $o(X)$ because each differs from its corresponding excess by at most $d/2$. The short optimizer is admissible for the long problem. By the first variation at $\nu$, the loss from using it is at least $`\|z_P-\nu\|^2/2`$. Consequently

~~~math
                  \|z_P-\nu\|^2+\|z_R+\nu\|^2=o(X).                 \tag{9}
~~~

For the product in (2) use the density

~~~math
                y=\sum_k T_k(a_k z_P+b_k z_R).
~~~

This density has cap $mB$, mass $\deg F$, and potential error $`\epsilon\le \delta_G\sum_k k(a_k+b_k)`$. Its squared seminorm, by (7) and (9), is

~~~math
                 \|y\|^2=2X\sum_k e_k(a_k-b_k)^2+o(X).
~~~

For any admissible $u$ at this cap the objective satisfies

~~~math
     \mathcal B(\mu_F,u)-\tfrac12\|u\|^2
          =\tfrac12\|y\|^2-\tfrac12\|u-y\|^2+O(mB\epsilon).
~~~

Indeed the potential difference has the form $h-\epsilon$ with $h\ge0$ of integral $\epsilon$. By (8) the error is $o(X)$. Taking $u=y$ and then the optimizer shows that the maximum is $`\|y\|^2/2+o(X)`$ and that the optimizer differs from $y$ by $o(\sqrt X)$ in seminorm. The passage from the maximum to the excess costs at most $\deg F/2=o(X)$. This proves (2).

## Passing to individual primes

Use the cap $B=n$. Let $`z_k`$ denote either $`T_kz_R`$ or the optimizer for $R^{[k]}$ at cap $B$. In both cases

~~~math
                 \|z_k+T_k\nu\|=o(\sqrt X)
~~~

by (9) and the preceding optimizer comparison. Write $\mathcal Q$ for the tested primes in the interval in (3). Its size is $\asymp Z^2$ by the prime number theorem, and the omitted degree drops have size $O(J)=o(Z^2)$. For both choices of $`z_k`$ we claim

~~~math
       \frac1{|\mathcal Q|}\sum_{q\in\mathcal Q}
          \left|\mathcal B(z_k,T_qT_l\nu)-e_k\mathbf1_{k=l}\,d\ln q\right|
                              =o(d\ell).                            \tag{10}
~~~

First consider the error in (6), meaning its left side plus the diagonal logarithm. The weighted signed sum of this error is $o(X)$ by (4) and (5). Its weighted positive part is $o(X)$ by (6) and the bound for the possible exceptional prime. Thus its weighted absolute sum is $o(X)$. On $\mathcal Q$ the weights are $\gg1/Z$. Multiplying by $`e_ke_l`$ and using $X/Z\asymp d\ell$ gives (10) with $`-T_k\nu`$ in place of $`z_k`$.

To transfer the error, let $`\rho_q=T_qT_l\nu`$. Its squared norm is $`O_l(X)`$ on $\mathcal Q$. Indeed $`T_q\nu`$ is admissible at width $`v_0`$ for the irreducible polynomial $`P_q`$, with error $`q\delta_0`$. The same trial and Vandermonde argument as in (5) applies since $`qH_P=o(1)`$. Now apply $`T_l`$. For different primes $p,q$ the two underlying root lists have distinct heights, so

~~~math
                \mathcal B(\rho_p,\rho_q)
                   \ll_l d Y(H_P+\delta_0)\ll_l X/Z^2
~~~

as an upper bound by the same resultant comparison. Consequently for every subset $\mathcal A\subseteq\mathcal Q$,

~~~math
                      \left\|\sum_{q\in\mathcal A}\rho_q\right\|
                                      \ll_l Z\sqrt X .
~~~

Split the primes according to the sign of $`\mathcal B(z_k+T_k\nu,\rho_q)`$. Cauchy–Schwarz for the two subset sums bounds the total absolute error by $o(ZX)$. This proves (10).

For the resultant use $`z_k=T_kz_R`$, of mass $f$ and error at most $`k\delta_G=o(1)`$. The test $`\rho_q`$ has mass $d$ and error $`ql\delta_0`$ for $P^{[ql]}$. At primes with disjoint root lists,

~~~math
      \mathcal B(z_k,\rho_q)
          \le d k(H_R+\delta_G)+f ql(H_P+\delta_0)
                          -\ln|\mathop{\mathrm{Res}}(R^{[k]},P^{[ql]})|.
~~~

There are $o(Z^2)$ exceptions to disjointness. The underlying irreducible factors $`P_{ql}`$ are distinct by height and have degree at least $d/l$ since the tested primes preserve degree at $\alpha$. At most $lf/d=o(J)$ can divide $R^{[k]}$. Finally $`fY\delta_0=o(d\ell)`$. Apply (10) and Markov's inequality with a threshold tending to zero sufficiently slowly, and take the union of the exceptional sets for the fixed list of pairs. This proves (3).

The argument restricts what an extra factor would have to do to keep binary growth small. It leaves open whether such cancellation can occur at the stated widths.
