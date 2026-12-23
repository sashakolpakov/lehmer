# A quadratic comparison between the joint and ordinary excess

Use the [fixed cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts). Put $B=2^n$ and $\lambda=(\ln2)/150$. At a prime $`2^{B^3}<p\le2^{B^6}`$ take a multiplier $x$ of order at least $`\lceil\log_2 p\rceil`$. Write $`S_t(m)`$ for the log number of arrays obtained by reading one binary word of length $m$ along all the residue lists of strides $1,\ldots,t$, each list starting with weight one and continuing with powers of $x$. Suppose $`S_t(B)\le\lambda B`$. Let $H$ be the log Mahler measure of its [irreducible lift](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input), and $`h_B`$ the least positive log measure of an algebraic unit through degree $B$.

## The individual input

Fix $`0<\epsilon<1/2`$. Assume $t$ sufficiently large and

~~~math
          h_B\ge 3\lambda/(4t),\qquad
          \Delta:=S_t(B)-BtH\le B t^{-1/2-\epsilon}.
~~~

Then, with constants depending only on $\epsilon$,

~~~math
 \boxed{\displaystyle
    \Delta\asymp t^2\big(S_1(B)-BH\big)
            \asymp t^2\big(2S_1(B)-S_1(2B)\big).}                    \tag{1}
~~~

All three quantities concern **the same input**. In particular the scale uses the excess actually observed in the array. There is no logarithmic loss even if $\Delta$ is far below the available margin $B(\lambda-tH)$.

Here is a consequence involving only finite cyclic groups. A [second such comparison](#a-comparison-using-only-counts-at-the-same-prime) controls the loss of the whole array on all but a bounded number of dyadic intervals. Write $`t=T_n`$ for the largest passing stride, $`n^+=n+\lceil10\log_2(n+2)\rceil`$ and $`K=T_{n^+}-t+1`$. For $`0\le j<t`$ let $`P_n(j)`$ be the largest relative loss $`(2S_1(B)-S_1(2B))/S_1(B)`$ at an input passing at $t-j$. For any fixed $`0<\eta<1/2`$, uniformly as $t\to\infty$,

~~~math
  \boxed{\begin{aligned}
   1\le K\le t^{1/2-\eta},\qquad 0\le j\le t^{1/2-\eta}
    \quad\Longrightarrow\quad
      (1-o(1))\frac j{t^2}\le P_n(j)\ll_\eta\frac{K+j}{t^2}.
  \end{aligned}}                                                      \tag{2}
~~~

In particular $`P_n(K)\asymp_\eta K/t^2`$. This sharpens the [bounds up to logarithmic factors](the-two-block-loss-up-to-logarithmic-factors.md) in this range. It leaves open larger jumps and the question whether $`T_n`$ can grow without bound at all.

## Passing to a smaller fixed fraction of the strides

Write the lift as $P(X^e)$, removing the full substitutions, and put $d=\deg P$. Raising a root of $P$ to any **prime exponent** preserves degree by the [relative norm argument](from-the-maximal-stride-to-one-ordinary-sum.md#a-simultaneous-finite-estimate), since $`H/h_B\le4/3`$. We allow coincidences at composite exponents. For integral polynomial $F$ let $`S_F(m)`$ denote the binary log count modulo $F$ over the integers, $`H_F=\ln M(F)`$, $`d_F=\deg F`$ and $`J_F(v)`$ the log covolume of its first $v$ shifts less $`v H_F`$. Write $`Q_u=\prod_{i\le u}P(X^i)`$. By the lift and the [rank estimate (3)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results),

~~~math
            S_t(B)=S_{Q_t(X^e)}(B),\qquad ed t^2\ll\Delta .
~~~

Fix a sufficiently large absolute power of two $a$. Put $L=\lceil B/(ea)\rceil$, $s=\lfloor t/a\rfloor$, $`Q=Q_s`$, and $`D_0=\Delta/e`$. Padding to length $eaL$ costs at most $ea\ln2=O(\Delta)$ and the $e$ residue lists separate exactly. Apply the [prime step (7)](from-the-maximal-stride-to-one-ordinary-sum.md#one-prime-step) repeatedly with prime two to the resulting length $aL$. Since $`2tH\le2\lambda<1/50`$, this gives

~~~math
                   S_Q(L)\le LsH+O_a(D_0).
~~~

Now $`D_0/L\ll_a t^{-1/2-\epsilon}`$. We choose $a$ so large that $sH\le\lambda/a$ is below half the small rate threshold of the [lattice estimate (2)](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#a-comparison-with-absolute-constants). Hence that estimate applies at a fixed fraction $s\asymp t$. Use

~~~math
     w=Ls^9,\quad W=Ls^{11},\quad L_F=J_F(W)+d_F,\quad X=s^2 J_P(w).
~~~

The fitted multiple $G=QNC$, with $N$ entirely nontorsion and $C$ cyclotomic, satisfies

~~~math
    D:=d_G\le L_G\ll D_0,\qquad H_N\ll D_0/L,\qquad
                H_N/h_B\ll t^{1/2-\epsilon}.                         \tag{3}
~~~

Indeed $\ln(L/D)\gg\ln t$ absorbs the width increase. All polynomials in (3) have degree at most $B$, so the last bound counts all irreducibles in $N$ with multiplicities. We will prove $`X\ll_\epsilon D_0`$.

## A harmonic sum of tests

Assume to the contrary $`D_0=o(X)`$ on a sequence. Use the [circle energy and potential bounds (6)–(8)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density). Thus $\mathcal B$ uses the kernel $`-\ln|1-e^{2\pi i x}|`$ in turns, $`\|f\|^2=\mathcal B(f,f)`$, $`f_q`$ denotes pushforward by $q$ and $`q^*f(x)=qf(qx)`$. Write $`\mu_F`$ for the sum of Poisson measures at the folded roots, $`\nu_F`$ for its optimizing density of mass $`d_F`$ and cap $`W+d_F`$, and $`\mathcal L_F`$ for the exact optimized value. We have

~~~math
 \begin{aligned}
   J_F(W)&\le\mathcal L_F=W\delta_F+\tfrac12\|\nu_F\|^2
                                      \le J_F(W)+d_F/2,
   \\ -m\delta_F&\le\mathcal B(\mu_F-\nu_F,f)\le (A_f-m)\delta_F,
        \qquad W\delta_F\ll L_F/\ln t ,
 \end{aligned}                                                        \tag{4}
~~~

for nonnegative tests of mass $m$ and cap $`A_f`$, for degrees at most $2D$. For constant unit factors use zero throughout.

Take $`\nu,\delta_P`$ for $P$ at $w$ instead, and put $`A=\|\nu\|^2`$, $`\xi=d(H+\delta_P)`$ and $`\rho_j=\sum_{i\le j} i^*\nu`$. By the [long-width angular bound](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) and width comparison,

~~~math
 \begin{gathered}
         A\sim 2X/s^2,\qquad A\gg d t^{1/3}\ln t,\qquad
         \xi/A\ll t^{-4/3},\qquad \delta_P\ll A/w,
         \\ \|\rho_s\|^2+L_Q+L_{NC}\ll X .
 \end{gathered}                                                       \tag{5}
~~~

Indeed $H\asymp1/t$ and $w/d\gg t^9$. For $`M_{ij}=\mathcal B(\nu_i,\nu_j)`$, distinct heights and the rotation estimate give
$`M_{ij}\le(i+j)\xi`$ for $i\ne j$ and $`M_{qq}\le A+2q\xi`$ at primes. For the last line of (5) use just the off-diagonal bound to get $`\|\rho_s\|^2\ll s^2 A+s^3\xi`$, then apply the [upper transfer to the determinant](the-cost-of-all-substitutions-at-a-first-success.md#transferring-the-quadratic-estimate-to-the-determinant) and [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply).

We can decrease $\epsilon$ to at most $1/12$. Set

~~~math
       \sigma=\epsilon/100,\qquad \alpha=1/2,\quad\beta=1/2+\sigma,
            \qquad U=t^\alpha,\quad T=t^\beta.
~~~

Use the [prime selection by labelled edges](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions) for $N$. Say an irreducible is full at $q$ if it is a polynomial in $X^q$. By (3) we discard $O(t^{1/2-\epsilon}\ln^2 t)=o(U)$ primes between $U$ and $T$ so that each retained prime acts injectively on distinct roots of the nonfull factors at that prime, and different retained primes give disjoint powered images of all roots of $N$. Write $\mathcal P$ for the remaining primes. Set

~~~math
     b_i=\#\{q\in\mathcal P:q\mid i\},\quad
     \chi=\sum_{i\le s} b_i i^*\nu
          =\sum_{q\in\mathcal P}q^*\rho_{\lfloor s/q\rfloor}.
~~~

The weights are bounded by $1/\alpha$ and $`\sum_{q\in\mathcal P}1/q\to c=\ln(\beta/\alpha)>0`$. The mass is $O(D)$ and the cap $O(W)$. By the [pairwise calculation (7) and cyclotomic bound (8)](many-distinct-factors-in-a-short-common-collision.md#one-test-for-the-whole-prime-interval),

~~~math
 \begin{aligned}
    \|\chi\|^2&\ll X,\quad
    \mathcal B(\chi_l,\chi_r)\le
           O(X\min(l,r)/\max(l,r)+(l+r)s^3\xi)
                    &&(l,r\text{ primes through }T),
    \\ \mathcal B(\mu_J,\chi)&\ll d_J(1+s\delta_P)
                    &&(J\text{ cyclotomic}).
 \end{aligned}                                                        \tag{6}
~~~

Here and below upper bounds on signed pairings are one-sided. The first line uses only the off-diagonal and prime diagonal estimates for $M$, since after removing the gcd of the two stride indices the matching powered terms use divisors of the two primes. Indeed for strides $i,j$ the matching condition is $lj=ri$. At $l\ne r$ this gives $i=lk,j=rk$ with coefficient $lrk$ multiplying $`M_{11}`$. At $l=r$ it gives $i=j$ with coefficient $i(l,i)$ multiplying the diagonal entry at $l/(l,i)$. Each error term is $O((lj+ri)\xi)$. In particular
$`\|\chi_p\|^2\ll X(1+p/t^{1/3})`$ for primes through $T$. We only need the off-diagonal error to be $o(X)$ for much smaller primes.

We claim $`\mathcal B(\rho_s,\chi)\gg X`$. We give details since there is no assumption that the composite power lists have distinct roots. Write $`N_j=j(j+1)/2`$, $`B_{uv}=(-M_{uv})_+`$ for distinct $u,v$. In the pairing a pair of strides $ku,kv$ with $(u,v)=1$ contributes $`k b_{kv} M_{uv}`$. For each fixed reduced pair, including $(1,1)$,

~~~math
      \frac1{N_s}\sum_{k\le s/\max(u,v)}k b_{kv}
                      \longrightarrow \frac c{\max(u,v)^2}.
~~~

Indeed all the retained primes eventually exceed $v$, and the sum of multiples of $q$ up to $m$ is $m^2/(2q)+O(m)$ for $q\le m$. The summed error is $o(s^2)$.

For the negative terms of bounded ratio use the [finite box inequality (7)](a-bound-for-cancellation-across-all-strides.md#a-sum-over-reduced-fractions), with $A$ in place of $E$. For fixed $R$,

~~~math
       \limsup\frac1A
            \sum_{\substack{u\ne v,\ u,v\lt R\\(u,v)=1}}
                 \frac{B_{uv}}{\sqrt{uv}}\le1 .                      \tag{7}
~~~

Indeed the vectors with entries $\widehat\nu(j)/\sqrt j$ have squared norm $A$. Their isometric shifts from $j$ to $ij$ have pairings $`M_{uv}/\sqrt{uv}`$ after reducing the ratio of shifts to $u/v$. Sum the vectors over the box of products of primes through $R$ with exponents from zero to $k$. Positivity of the squared norm, the bound $`O_{R,k}(\xi)`$ on positive off-diagonal pairings and then $k\to\infty$ give (7).

For the tail take $`a_j=1/\max(j,R)`$ through $s$. Expanding $`\|\sum a_j\nu_j\|^2\ge0`$ gives

~~~math
       \sum_{u\ne v}a_u a_v B_{uv}
            \le\sum_j a_j^2 M_{jj}+O(s\ln(2s)\xi).
~~~

For $j>1$, take $q$ the largest prime factor of $j$. Pushing first by $q$ and then by $j/q$ gives $`M_{jj}\le (j/q)A+2j\xi`$. The series

~~~math
       \sum_{j>1}\frac1{j\,q_{\max}(j)}
         =\sum_{q\ {\rm prime}}\frac1{q^2}
                          \prod_{r\le q,\ r\ {\rm prime}}(1-1/r)^{-1}
          <\infty
~~~

converges, for instance by bounding the product by $O(\sqrt q)$ using 2 and all odd integers from 3 to $q$. Thus the diagonal sum divided by $A$ tends to zero as first $t$ and then $R$ tend to infinity, by domination and (5). The weights $`a_u a_v`$ dominate $1/\max(u,v)^2$ when $\max(u,v)\ge R$. This proves the tail estimate since $`b_i`$ is bounded.

For distinct $u,v$, $\sqrt{uv}/\max(u,v)^2\le1/\sqrt8$. By (7) and the tail bound,

~~~math
        \mathcal B(\rho_s,\chi)
              \ge(c(1-1/\sqrt8)-o(1))N_s A .
~~~

Replacing $`\rho_s`$ by $`\mu_Q`$ from below costs $`O(Ds\delta_P)=o(X)`$ by the pullback potential identity. For $`\mu_G`$ the upper pairing is $`O(\sqrt{XL_G}+L_G)=o(X)`$ by (4). Thus for some $`c_1>0`$,

~~~math
                  \mathcal B(\mu_{NC},\chi)\le -c_1 X.                \tag{8}
~~~

## Charging only the degree removed

We modify the [deletion of full substitutions](many-distinct-factors-in-a-short-common-collision.md#deleting-a-group-of-full-substitutions). Let $S$ initially be $NC$. At a retained prime $p$ where some remaining nontorsion irreducible is full, use all those full factors and the cyclotomic splitting there to write

~~~math
                       S C_-=A_0(X^p) S' .
~~~

In detail, write the full nontorsion product as $`D_0'(X^p)`$, and let $`c_i`$ be the current multiplicity at torsion order $i$. Adjoin to $`D_0'`$ the factors at orders $i$ with multiplicities $`c_{pi}`$ to make $`A_0`$. On orders coprime to $p$ take positive and negative parts of $`c_i-c_{pi}`$ to define $`C_+`$ and $`C_-`$, supported just on these orders. Then $S'$ consists of the remaining nontorsion product times $`C_+`$. The displayed equality follows on each fiber of powering by $p$. In particular $S'$ and $`C_-`$ are coprime, and powering by $p$ acts injectively on the distinct roots of each, by prime selection. Crucially,

~~~math
            d_{C_-}\le d_{A_0},\qquad
            d_S-d_{S'}=p d_{A_0}-d_{C_-}\ge(p-1)d_{A_0}.             \tag{9}
~~~

We claim for $`Y=\mathcal L_S+D`$ that

~~~math
           \mathcal L_{S'}+c_2 p L_{A_0}
                    \le \mathcal L_S+O(Y/p+p d_{A_0})                \tag{10}
~~~

for an absolute $`c_2>0`$. Using the exact objective avoids an error of order $D$ at every deletion.

Sort the multiplicities over the $p$ preimages of each point into decreasing layers. The middle $p-2$ layers equal $`A_0`$ and the last equals $`A_0/C_-`$, by the fiber description above. By the [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at length $2W$ and width comparison, the sum of their shift excesses at $W$ is $`O(L_S+pD H_N)=O(Y)`$ since the first layer has log measure at most $`pH_N`$ and $`TH_N=o(1)`$ by (3). Thus

~~~math
                  L_{A_0}\ll Y/p,\qquad L_{C_-}\ll Y ,               \tag{11}
~~~

using (9) and product comparison on the last layer. For $`F=S',C_-`$, injectivity and the rotation estimate give
$`\|(\nu_F)_p\|^2\ll L_F+D`$ since $`pH_F=o(1)`$ and $pD/W=o(1)$.

Put $`Z=\|\nu_S-\nu_{S'}\|^2`$. Test the identity for $S'$ against $`\nu_{S'}`$ and subtract half the squared norm of this test. The $S$ term after subtraction is at most $`\mathcal L_S-Z/2`$ by (4), since the cap minus the mass is $W$. The $`C_-`$ term is at most $`d_{C_-}(H_{S'}+\delta_{S'})`$ by coprimality and the folded resultant. For the subtracted pullback test $`\mu_{A_0}`$ against $`(\nu_{S'})_p`$ from below. This gives

~~~math
     \mathcal L_{S'}+Z/2\le\mathcal L_S+
        O\left(\frac Yp+\frac DW L_{S'}
                           +\sqrt{L_{A_0}(L_{S'}+D)}\right).
~~~

Here $`DH_N\ll D/p`$ and $`D\delta_{A_0}\ll Y/p`$. By (11), first $`L_{S'}\ll Y`$ by absorption, so the error reduces to $`O(Y/p+\sqrt{Y L_{A_0}})`$.

Use the optimizer $f$ of $`A_0`$ at $v=\lfloor W/p^2\rfloor$ and test the other side against $`p^* f`$. This test has mass $`p d_{A_0}\le2D`$ and cap $O(W/p)$. We get

~~~math
 \begin{aligned}
   pJ_{A_0}(v)&\le\mathcal B(\mu_S-\mu_{S'}+\mu_{C_-},p^*f)
              \\ &\ll\sqrt{pL_{A_0}Z}+\sqrt{Y L_{A_0}}+Y/p .
 \end{aligned}
~~~

The first two optimizers enter as a difference. Push the third by $p$ and use (11). The upper errors in (4) cost $`O((W/p)(\delta_S+\delta_{C_-}))`$ and the lower error $`O(D\delta_{S'})`$. Width comparison from $v\ge w$ gives $`pL_{A_0}\ll Z+Y/p+p d_{A_0}`$ by absorption. Hence the previous error $`O(\sqrt{Y L_{A_0}})`$ is at most $`Z/4+O(Y/p+p d_{A_0})`$ by the arithmetic-geometric mean inequality. This proves (10).

We use (10) twice. The first application removes relatively few groups and keeps the pairing. The second partitions the remaining nontorsion product and only uses the sum of the costs.

## Removing the factors with many full primes

Put

~~~math
      M=t^{1/2-\epsilon},\qquad R=t^{1/6+12\sigma},\qquad
                          Z_0=t^{1/6-\epsilon+10\sigma}.
~~~

There are $O(M)$ distinct nontorsion irreducibles. Mark a prime at an irreducible if it is retained and that irreducible is full there.

Choose $O((T/R)\ln t)$ retained primes hitting every irreducible with more than $R$ marks. Indeed independent uniform choices have miss probability at most $\exp(-R/T)$ per draw for each such factor. Take a union bound. Perform (9) at the chosen primes, skipping those now having no full factor. Next, while some retained prime has more than $`Z_0`$ remaining marked factors, apply (9) there. This takes at most $`O(M/Z_0)`$ further steps. In the final nontorsion product every factor has at most $R$ marks and each prime has at most $`Z_0`$ marked factors. Deletions keep the surviving nontorsion factors unchanged.

In all there are $m\ll t^{1/3-10\sigma}$ steps. By (9), $`\sum p d_{A_0}\le2D`$. Iterating (10) from (5) costs a factor at most $\exp(O(m/U))$ and gives

~~~math
        \sup L_S\ll X,\qquad \sum p L_{A_0}\ll X .
~~~

The change in the pairing has the upper bound

~~~math
 \mathcal B(\mu_{S'}-\mu_S,\chi)
      \ll d_{C_-}(1+s\delta_P)
         +\sqrt{X(1+p/t^{1/3}) L_{A_0}}+D\delta_{A_0}.
~~~

Indeed use (6) for $`C_-`$ and test $`A_0`$ against $`\chi_p`$ from below. The degree terms sum to $`O(D(1+s\delta_P))=o(X)`$ by (9) and (5). The square roots sum to $O(X\sqrt{m/U+m/t^{1/3}})=o(X)$ by Cauchy–Schwarz, and the last terms sum to $O(DX/W)$. Thus writing the current product as $S=VC'$ for its nontorsion and cyclotomic parts,

~~~math
                L_S\ll X,\qquad
                \mathcal B(\mu_S,\chi)\le-c_1X/2.                   \tag{12}
~~~

## Summing the costs of the powered densities

Set $`Y=X+L_V`$ so $`L_{C'}\ll Y`$ by product comparison. We prove that for **any partition** of the retained primes into groups $\mathcal I$, or of any subset of them,

~~~math
      \boxed{\displaystyle
      \sum_{\mathcal I}
             \left\|\sum_{q\in\mathcal I}(\nu_V)_q\right\|^2
                         \ll t^{1-\epsilon/2}Y .}                   \tag{13}
~~~

Start (9) afresh on $V$ alone, so the cyclotomic parts in each step are trivial. Continue until no marks remain. Keep the removed products $`F_j=A_0(X^p)`$ as separate groups and include the final unmarked product. This partitions $V$ with multiplicities into $O(M)$ groups. At most $`Z_0`$ groups have any mark at a given $q$, and each group has marks at most at $`Z_0 R`$ different primes. The latter follows since each removed group came from one prime with at most $`Z_0`$ factors.

The second iteration of (10) gives

~~~math
                     \sum_j L_{F_j}\ll Y .                           \tag{14}
~~~

Indeed there are $O(M)=o(U)$ steps, the degree errors again telescope, and $`L_{A_0(X^p)}\le p L_{A_0}`$ since the coefficient shifts split into $p$ orthogonal residue lists, each of length at most $W$.

Take the optimizer $`f_j`$ for $`F_j`$ at $W'=Wt^4$. Width comparison gives $`\|f_j\|^2\ll L_{F_j}`$ and potential error $`O(L_{F_j}/W')`$. For a retained prime $q$, put $`g=(\nu_V)_q`$. Test against $`q^*g`$, first replacing $`\nu_V`$ by $`\mu_V`$ from above using the lower estimate in (4), then replacing each $`\mu_{F_j}`$ by $`f_j`$ from above. This gives

~~~math
 \begin{aligned}
    \|g\|^2
       &\le\mathcal B\left(\sum_j(f_j)_q,g\right)
                 +qD\delta_V+O\left(\frac{q(W+D)}{W'}Y\right),
    \\ \|g\|^2
       &\ll\left\|\sum_j(f_j)_q\right\|^2+t^{-2}Y .
 \end{aligned}                                                        \tag{15}
~~~

Here the mass of $`q^*g`$ is $`q d_V`$, its cap is at most $q(W+D)$ and $D/W\ll t^{-11}$. The larger width is used only for this comparison.

For a group without a mark at $q$, the powered roots are distinct on the set of distinct original roots by prime selection. The rotation estimate gives $`\|(f_j)_q\|^2\ll L_{F_j}`$ since $`TH_N=o(1)`$. For a marked group the elementary bound is $`O(q L_{F_j})`$. Apply Cauchy–Schwarz separately to the two sums, with at most $O(M)$ and $`Z_0`$ terms respectively. On summing (15) over $q$ we obtain

~~~math
       \sum_q \|(\nu_V)_q\|^2
        \ll (TM+T Z_0^2 R)Y
        \ll t^{1-\epsilon/2}Y .
~~~

In the marked sum we used (14) and the bound $`Z_0R`$ on the number of primes for each group. The exponents in the two terms are $1-\epsilon+\sigma$ and $1-2\epsilon+33\sigma$. Finally the powered images at distinct retained primes are disjoint. Thus all cross terms in (13) together have upper bound

~~~math
         O(T^3D(H_N+\delta_V))\ll t^{1-\epsilon/2}Y
~~~

by (3)–(4) and the distinct-power resultant bound. This proves (13).

## The two remaining pairings

There are $\gg T/\ln T$ retained primes, by the prime number theorem and the exclusion count. By (13) the average of $`(\nu_V)_q`$ has squared norm $o(Y)$.

For any prime $q$ let $`C'_q`$ have multiplicities at order $i$ equal to those of $C'$ at $qi$. We have $`C'\mid C'(X^q)C'_q(X^q)`$ and $`L_{C'_q}\ll L_{C'}/q`$ for $5\le q\le T$, using the middle layers in the interleaving argument for a cyclotomic polynomial. The quotient has degree $O(qD)$. For $q\in\mathcal P$ its upper pairing with $`\nu_V`$ is $`O(TD(H_N+\delta_V))`$ by coprimality. Thus by (4),

~~~math
   \mathcal B(\mu_{C'},\nu_V)
       \ge\mathcal B(\nu_{C'}+\nu_{C'_q},(\nu_V)_q)-o(Y).
~~~

Average over $\mathcal P$. The first term costs $o(Y)$ by the norm of the average, and for the second Cauchy–Schwarz and (13) with singleton groups give

~~~math
      \frac1{|\mathcal P|}\sum_{q\in\mathcal P}
           \|\nu_{C'_q}\|\|(\nu_V)_q\|
        \ll Y\sqrt{\frac{t^{1-\epsilon/2}}{U|\mathcal P|}}=o(Y).
~~~

Testing $`\mu_V=\mu_S-\mu_{C'}`$ against $`\nu_V`$ now gives $`J_V(W)\ll\sqrt{XY}+X+o(Y)`$ by (4) and (12), so $`L_V+L_{C'}\ll X`$.

Repeat the cyclotomic comparison with $\chi$, this time using a list of primes $l\le t^{1/6}$ tending to infinity, spaced by factors at least two, with list length tending to infinity and $\max l=o(X/D)$. Such a list exists by Bertrand's postulate since $X/D\to\infty$. The quotient costs $`O(lD(1+s\delta_P))=o(X)`$ by (5)–(6). The average of $`\chi_l`$ has squared norm $o(X)$ by (6) and geometric summation, while the $`C'_l`$ terms cost $O(X/\sqrt l)$ individually. Therefore $`\mathcal B(\mu_{C'},\chi)\ge-o(X)`$.

Finally

~~~math
         \mathcal B(\nu_V,\chi)
            =\sum_{q\in\mathcal P}
                    \mathcal B((\nu_V)_q,\rho_{\lfloor s/q\rfloor})
            =o(X).
~~~

To see the last equality, decompose each interval $[1,\lfloor s/q\rfloor]$ into aligned dyadic intervals using the binary expansion of its length, with at most one interval per scale. At a fixed scale group the primes by which interval $I$ they use, omitting those with no interval. For $`\rho_I=\sum_{i\in I}i^*\nu`$, disjointness at this scale and the off-diagonal estimate in (5) give

~~~math
           \sum_I\|\rho_I\|^2
                  \ll (s/U)^2 A+(s/U)^3\xi\ll X/t .
~~~

Indeed a pair of distinct strides $i,j$ contributes at most $(i+j)\xi$. Apply Cauchy–Schwarz over the intervals and use (13) with $Y\ll X$. The absolute contribution of one scale is $O(t^{-\epsilon/4}X)$. There are $O(\ln t)$ scales, proving the claim.

Replacing $`\nu_V`$ by $`\mu_V`$ from below costs $`O(D\delta_V)=o(X)`$. This contradicts (12) and proves $`X\ll_\epsilon D_0`$.

## Returning to the same multiplier

Split the length $B$ word into its $e$ lists. Each length is at most $aL$ and the lengths sum to $B$. The [recurrence zonotope bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) for $P$ gives

~~~math
       E:=S_1(B)-BH\ll e(J_P(w)+d)\ll_\epsilon\Delta/t^2.
~~~

In particular $`S_1(B)/B=H+o(1/t)<2h_B`$. The [ordinary two-block comparison and earlier counts](the-two-block-loss-on-arbitrary-selections-of-stride-rows.md) give
$`E\asymp 2S_1(B)-S_1(2B)`$ and $`S_1(m)\le mH+O(E)`$ for $m\le B$. For clarity, the gcd in the [two-block theorem](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) contains the lift and has log measure at most $`S_1(B)/B`$. It cannot contain another nontorsion factor by the degree floor. Its measure therefore equals that of the lift. The ordinary partitions through length $2B$ lift exactly, since the norm of a nonzero difference at the lift has log at most $`ed\ln(2B)+2BH<\ln p`$. Earlier counts also follow directly from (3) of the [excess comparison](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#earlier-distinct-remainders-persist). The two-block theorem only needs this ordinary input, regardless of whether the stride maximizes the cutoff.

Each stride reads disjoint lists of total length $B$. Bounding the number of arrays by the product of the individual row counts yields $\Delta\ll t^2 E$. This proves (1).

To deduce (2), put $r=t-j$. The [measure floor (4)](from-the-maximal-stride-to-one-ordinary-sum.md#a-simultaneous-finite-estimate) gives $`(t+K)h_B\ge\lambda-O(n^{-3})`$ with $t\ll(n/\ln n)^3$. Thus $`h_B\sim\lambda/t`$ and at every pass at $r$,

~~~math
          S_r(B)-BrH\le B(\lambda-rH)\ll B(K+j)/t .
~~~

Use (1) with $r$ and $\epsilon=\eta/2$ and divide by $`S_1(B)\ge BH\asymp B/t`$. This proves the upper bound. For $j\ge1$ the [construction at a shorter stride](an-abel-limit-for-the-loss-from-joining-two-ordinary-blocks.md#producing-the-loss-at-the-shorter-stride) applies, since $j=o(t)$ and at the original maximum the ordinary excess is $o(BH)$ by (1). It gives the stated lower bound. For $j=0$ nonnegativity suffices.

## A comparison using only counts at the same prime

Keep the finite hypotheses of (2), write $r=t-j$ and take **any** input passing at $r$. Use this same prime and multiplier at every length. Define

~~~math
       D_i(m)=2S_i(m)-S_i(2m),\qquad
       I_k=[2^kB,2^{k+1}B)\cap\mathbb Z,\quad
       0\le k<\lfloor\log_2 t\rfloor .
~~~

Then, with at most $`O_\eta(1)`$ exceptional indices $k$ per input,

~~~math
    \boxed{\displaystyle
        D_r(m)\asymp_\eta r^2 D_1(B)
                          \qquad\text{for every }m\in I_k .}          \tag{16}
~~~

The upper bound holds even on the exceptional intervals. In particular one can average $`D_r(2^kB)`$ over the displayed indices and recover $`r^2D_1(B)`$ up to constants. Both the hypotheses and the conclusion in (16) involve only counts in finite groups.

Here are details of the passage to individual lengths. For this pass repeat the proof of (1) with $r$ in place of the original stride and $\epsilon=\eta/2$. Use $P,e,d,a,L,s,w,X$ from that proof and put $`E(m)=S_r(m)-mrH`$, so $\Delta=E(B)$. The degree $f=edr(r+1)/2$ of the joint lift satisfies

~~~math
        f\ll_\eta\Delta/(t^{1/3}\ln t).
~~~

Indeed $s\asymp r\asymp t$, $`X\ll_\eta\Delta/e`$ and $`J_P(w)\gg d t^{1/3}\ln t`$ by (5). The partitions agree with those of the joint lift through length $2tB$, since
$`ed\ln(2tB)+2tBH<\ln p`$ bounds the log norm of every nonzero row difference from above. Equality of the array is equivalent to divisibility by the product as in the fixed cutoff proof.

For all integers $B\le u\le v\le 2tB$ we have

~~~math
           E(u)-f\ln64\le E(v)\ll_\eta\Delta.                        \tag{17}
~~~

For the lower bound apply the [earlier support integration](the-exact-scale-of-the-excess-for-every-integral-recurrence.md#earlier-distinct-remainders-persist). This step only needs the self-affine inclusion, which holds because $`rH\le\lambda<\tfrac12\ln(49/48)`$. For the upper bound split each ordinary row into its $e$ residue lists. Their lengths are at most $\lceil 2tB/e\rceil\le w$ for large $t$. The same zonotope estimate as in (1) gives an excess at most $`O(e(J_P(w)+d))`$ per row. There are $O(r^2)$ rows, so (17) follows.

In fact the following stronger estimate holds.

~~~math
  \sum_{0\le k<\lfloor\log_2 t\rfloor}
        \max_{m\in I_k}|D_r(m)-E(m)|\ll_\eta\Delta .                  \tag{18}
~~~

Put $`A_k=E(2^kB)`$. By (17), $E(2m)-E(m)$ lies between $-f\ln64$ and $`A_{k+2}-A_k+2f\ln64`$. Thus the maximum absolute difference in (18) is at most $`A_{k+2}-A_k+3f\ln64`$. Summing telescopes, and the total degree error is $o(\Delta)$. By (17) each $E(m)$ is at least $(1-o(1))\Delta$, so outside $`O_\eta(1)`$ intervals the joining loss is at least $\Delta/2$ everywhere. The upper bound follows from (17) and $`D_r(m)=2E(m)-E(2m)`$. Now (1) proves (16).
