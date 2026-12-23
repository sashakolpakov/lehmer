# Ordinary counts at shorter lengths and many powers

Use the [finite tests](from-the-maximal-stride-to-one-ordinary-sum.md#a-test-stated-in-finite-groups) with $B=2^n$, $`t=T_n`$, $\lambda=(\ln2)/150$, and put

~~~math
   n^+=n+\lceil 10\log_2(n+2)\rceil,\qquad
   K=T_{n^+}-t+1,\qquad Z=\ln t .
~~~

We give estimates at all indices with $t$ sufficiently large and $K\le t^{7/10}$. These include a set of natural density one if uniform growth fails. We allow **every** input passing at $t$. Write $S(y,m)$ for log support of the ordinary binary sums at multiplier $y$ and length $m$.

## Finite consequences

Suppose $`T_n\to\infty`$. Outside a single set of indices of natural density zero the following conclusions hold for each fixed $`0<\gamma<2/3`$, uniformly over the inputs. For all integers $B/t^\gamma\le m\le B$,

~~~math
                   \boxed{\displaystyle
             \frac{t S(x,m)}m=\lambda+o(1).}                         \tag{1}
~~~

Take any nonempty finite collection $\mathcal A$ of positive integer pairs $(q,i)$ with distinct ratios $q/i$, satisfying

~~~math
            \sum_{\mathcal A}q\le 4t,\qquad i/q\le t^\gamma .
~~~

Use a **single** length-$`B`$ binary word. For each pair read all $i$ sums at multiplier $x^q$, one on each residue class modulo $i$ starting at weight one. If $S(\mathcal A)$ is log support of the combined array, then

~~~math
            \boxed{\displaystyle
             S(\mathcal A)=(1+o(1))\sum_{(q,i)\in\mathcal A} S(x^q,B).}       \tag{2}
~~~

For example one can take every ordinary multiplier $x^q$ for $1\le q\le\lfloor\sqrt{7t}\rfloor$, or every stride $1\le i\le t^\gamma$ at $x$. The estimate is uniform over the collections, including those selected after seeing the input. On indices with $K=1$, both results hold for any fixed $`0<\gamma<2`$, keeping the same sum condition in (2).

The proof below gives a finite bound on the excess over the lifted log measure $H$,

~~~math
 \boxed{\displaystyle
   0\le S(x,m)-mH\ll B\,\epsilon,
         \qquad \epsilon=\frac{K^2 Z^{26}}{t^3}
                         \quad(1\le m\le B).}                         \tag{3}
~~~

The exponent on the logarithm is chosen for convenience. The [earlier full-length estimate](the-ordinary-rate-at-every-maximizing-input.md) also covers the contribution to a mean from indices of rapid change. Here the aim is a smaller error at the other indices.

## The intermediate array

By the [degree reduction at prime exponents](from-the-maximal-stride-to-one-ordinary-sum.md#degree-losses-at-prime-exponents), the polynomial of the original lift is $\widetilde P(X)=P(X^e)$ with $P$ monic irreducible and no degree losses at prime exponents. Write $d=\deg P$, $H=\ln M(P)$, $L=\lceil B/e\rceil$ and $`Q_j=\prod_{i\le j}P(X^i)`$. We use $`S_F(m)`$ for log support of binary remainders modulo $F$ over the integers. Equations (4)–(6) in the linked note and the [additive rank bound](partitioning-binary-positions-for-an-arbitrary-recurrence.md#back-to-every-successful-input) give

~~~math
     tH=\lambda+O(K/t),\quad h_B\gg 1/t,\quad
     ed\ll BK/t^3,\quad d\ll LK/t^3,\quad
                 S_{Q_t}(L)/L\le tH+O(K/t),                           \tag{4}
~~~

where $`h_B`$ is the least positive log measure of units of degree at most $B$. Indeed $n^{-3}\ll1/t$. Padding to $eL$ costs at most $e\ln2$ before the split.

Choose a small fixed $c>0$. Apply the [prime iteration (7)–(9)](from-the-maximal-stride-to-one-ordinary-sum.md#reaching-a-prescribed-smaller-stride) with target $\lceil ct/Z\rceil$, starting at a multiple of $L$ equal to the final product of primes times $L$. By concatenation at the initial length, this gives an integer $s$ between the target and twice the target, with

~~~math
                 b=S_{Q_s}(L)/L\le sH+O(K/t).
~~~

For $`Q=Q_s`$ let $G=QR$ be the gcd from the [lattice cost theorem](the-lattice-cost-above-the-fitted-measure.md). Write $`H_F=\ln M(F)`$, $`d_F=\deg F`$, and $`J_F(v)`$ for the log covolume of the first $v$ shifts less $`v H_F`$. Set

~~~math
      w=Ls^9,\qquad W=Ls^{11},\qquad
      L_F=J_F(W)+d_F,\qquad X=s^2 J_P(w).
~~~

Use the theorem with tolerance a sufficiently large constant times $K/t$. The condition on $b(1+\ln(t/K))$ holds for small enough $c$, and $\ln(t/K)\asymp Z$. In particular

~~~math
       H_R\ll K/t,\qquad D:=d_G\le L_G\ll LK Z^4/t .                  \tag{5}
~~~

All nontorsion factors of $R$ together have at most $O(K)$ irreducible factors counted with multiplicities, by $`d_G\le L\le B`$ and (4).

## Bounding the shift determinant

We claim

~~~math
                       X\ll LK^2 Z^{24}/t .                          \tag{6}
~~~

Suppose otherwise along a sequence on which the ratio tends to infinity. We track the errors in the [large-prime test](the-ordinary-rate-at-every-maximizing-input.md#testing-only-large-prime-strides) because $X$ can be smaller than $L$, and the number of extra factors can grow.

Use the [circle pairing and potential estimates (5)](many-distinct-factors-in-a-short-common-collision.md#energy-estimates). In particular $\mathcal B$ has kernel $`-\ln |1-e^{2\pi i x}|`$ in turns, $`\|f\|^2=\mathcal B(f,f)`$, $`f_j`$ denotes pushforward under multiplication by $j$ and $`j^*f(x)=jf(jx)`$. Write $`\mu_F`$ for the sum of Poisson measures of the folded roots and $`\nu_F`$ for the optimizing density at $W$. The latter has mass $`d_F`$, cap $`W+d_F`$ and potential error $`\delta_F\ll L_F/(W Z)`$.

For $P$ instead use $\nu$ and $\delta$ at width $w$. Set $`A=\|\nu\|^2`$, $\xi=d(H+\delta)$ and $`\rho=\sum_{i\le s} i^*\nu`$. Since $s^2d=o(X)$ by (4), $A\sim 2X/s^2$ and $\delta\ll X/(Ls^{11})$. Our main error allowances are

~~~math
 \begin{aligned}
      K L_G&=o(X/Z^{20}),& \qquad K s^3\xi&=o(X/Z^{20}),
      \\ Ls\delta&\ll X/s^{10},& K/s&\ll t^{-3/10} Z .
 \end{aligned}                                                        \tag{7}
~~~

Indeed $K s^3 dH\ll L K^2/(t Z^3)$ and $K s^3 d\delta\ll KX/s^8$. At distinct powers the pairing of $`\nu_i,\nu_j`$ is at most $(i+j)\xi$, and $`\|\nu_p\|^2\le A+2p\xi`$ at every prime $p$. At arbitrary powers use $`\|\nu_i\|^2\le iA`$. Thus $`\|\rho\|^2\ll X`$, by summing the diagonal and using the gcd identity for the other terms. The [two width comparisons](the-ordinary-rate-at-every-maximizing-input.md#testing-only-large-prime-strides) give $`L_Q\ll X`$, since $`d_Q\le D`$ and $`(sw+d_Q)s\delta\ll X`$. Product comparison gives $`L_R\ll X`$.

As in that test, take primes $`s/2<q\le s`$, discarding $O(K)$ by the [prime exclusions](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions) and (5). For each retained prime, powering is injective on distinct roots in the nontorsion factors of $R$ that are not full substitutions at that prime. The powered nontorsion lists at different retained primes are disjoint. There remain $m\asymp s/Z$ primes in the set $\mathcal P$. Write $`\chi=\sum_{q\in\mathcal P}q^*\nu`$. Its mass is at most $D$ and its cap is $O(W)$.

We need the following estimates, with the mixed pairing bound used only from above,

~~~math
 \begin{aligned}
    \mathcal B(\mu_R,\chi)&\le-c_1X/Z,\qquad
      \|\chi\|^2\ll X,\qquad
      \|\chi_p\|^2\ll X+s^4\xi &&(p\in\mathcal P),
    \\ \|\chi_l\|^2&\ll X,\qquad
    \mathcal B(\chi_l,\chi_r)\le O(Z^3 s^3\xi)
                    &&(l,r\le Z^3\text{ distinct primes}).
 \end{aligned}                                                        \tag{8}
~~~

Indeed in the unpowered norm the diagonal is $O(s^2 A)$ and other terms cost at most $O(s^3\xi)$. After a prime push $p$, terms with $q\ne p$ become $`q^*\nu_p`$ and the exceptional term, if present, becomes $p\nu$. The latter can be bounded separately in squared norm by $p^2 A$. The rest cost $O(s^2 A+p s^3\xi)$ by the prime norm bound and the distinct-power estimate. For small distinct $l,r$ the compared powers in every pair are distinct, since $l q'=r q$ is impossible. The gcd identity then gives the stated error.

In $\mathcal B(\rho,\chi)$ the diagonal contributes $\gg X/Z$. As every nonidentical pair of indices here is coprime, the remaining sum is the pairing of $`\sum_{i\le s}\nu_i`$ with $`\sum_{q\in\mathcal P}\nu_q`$ less $`\sum_{q\in\mathcal P}\|\nu_q\|^2`$. Their squared norms are respectively $O(X)$ and $O(X/s+s^3\xi)$ and the subtracted term is $O(X/s+s^3\xi)$. Thus the loss is $o(X/Z)$. Replacing $\rho$ by $`\mu_Q`$ in this lower bound costs at most $Ds\delta$. The upper bound on the pairing of $`\mu_G`$ with $\chi$ is $`O(\sqrt{XL_G}+W\delta_G)=o(X/Z)`$. This proves (8). We also retain
$`\mathcal B(\mu_J,\chi)\le d_J s(H+\delta)`$ for cyclotomic $J$ by the folded resultant estimate.

## Controlling all the extra factors

We detail the change in the [deletion estimate (12)](many-distinct-factors-in-a-short-common-collision.md#deleting-a-group-of-full-substitutions). For the current correction product $S$, initially $R$, we have $`d_S\le D`$ and $`H_S\ll K/t`$. At $p\in\mathcal P$ remove all nontorsion factors full at $p$ whenever there is at least one. Write $`SC_-=A_0(X^p)S'`$ as in (11) of that proof, including its cyclotomic layers. Thus $S'$ retains the other nontorsion factors and a part of the cyclotomic product, $`p d_{A_0}\le 2D`$, and $`C_-`$ is cyclotomic and coprime to $S'$. Here we have

~~~math
 J_{S'}(W)+c_2 p L_{A_0}
       \le J_S(W)+O(Y/p+D),
       \qquad Y=L_S+pDK/t+D .                                       \tag{9}
~~~

To see this, in the middle-layer estimate the first layer has log measure at most $`pH_S`$, so the error there is $O(pDK/t)$. Hence $`L_{A_0}\ll Y/p`$ and $`L_{C_-}\ll Y`$. On $`F=S',C_-`$ the diagonal rotation bound gives $`\|(\nu_F)_p\|^2\ll L_F+pDK/t`$ because the powering is injective on distinct roots. Put $`V=\|\nu_S-\nu_{S'}\|^2`$. As in (14) of the deletion proof, testing the identity against $`\nu_{S'}`$ gives

~~~math
 J_{S'}(W)+V/2\le J_S(W)
    +O\left(D+\frac{D}{W}(Y+L_{S'})
                     +\sqrt{L_{A_0}(L_{S'}+pDK/t)}\right).
~~~

Here the excess of the cap over the mass of $`\nu_{S'}`$ is $W$, and the upper resultant term from $`C_-`$ is at most $`d_{C_-}(H_{S'}+\delta_{S'})`$. This gives $`L_{S'}\ll Y`$ first, then an error of $`O(D+Y/p+\sqrt{Y L_{A_0}})`$. Test again against the pullback by $p$ of the optimizer of $`A_0`$ at $\lfloor W/p^2\rfloor$. Its cap after pullback is $O(W/p)$ and its mass at most $2D$. Potential comparison as in the linked proof gives

~~~math
 p J_{A_0}(\lfloor W/p^2\rfloor)
          \ll \sqrt{pL_{A_0}V}+\sqrt{Y L_{A_0}}+Y/p.
~~~

The second term uses the pushed norm bound for $`C_-`$. Width comparison and $`p d_{A_0}\le2D`$ now give $`pL_{A_0}\ll V+Y/p+D`$. Thus the square root in the first test can be absorbed at cost $V/4+O(Y/p+D)$, proving (9).

There are $O(K)$ steps. Since $`Y/p\ll J_S(W)/s+D`$, the cumulative multiplicative cost is at most $\exp(O(K/s))$. By (7) the additive cost $O(KD)$ is $o(X/Z^{20})$. Hence throughout the process $`L_S\ll X`$ and $`\sum p L_{A_0}\ll X`$. By (8) the loss in the negative pairing with $\chi$ over all steps is at most a constant times

~~~math
 KD s(H+\delta)+\sum D\delta_{A_0}
       +\sqrt{(X+s^4\xi)X K/s}=o(X/Z).
~~~

Indeed the first two terms bound the $`C_-`$ contribution and potential errors. For the third term sum $`\|\chi_p\|\sqrt{L_{A_0}}`$ by Cauchy–Schwarz and use $K s^3\xi=o(X/Z^{20})$. This is where controlling the **sum** of the costs of deleted layers matters.

Write the final product as $S=UC$ with $C$ cyclotomic. We still have $`\mathcal B(\mu_S,\chi)\le-c_1X/(2Z)`$. On the other hand the retained primes act injectively on distinct roots of $U$, with disjoint images for different primes. Put $`Y'=X+L_U`$, so $`L_C\ll Y'`$. The power comparisons for $q,r\in\mathcal P$ give

~~~math
 \mathcal B((\nu_U)_q,(\nu_U)_r)
  \le \mathbf1_{q=r}\|\nu_U\|^2+O(sD(H_U+\delta_U))
  \le \mathbf1_{q=r}\|\nu_U\|^2+O(Y'/Z^{20}).
~~~

Here $`sD H_U\ll DK`$. Apply [the cyclotomic comparison (15)](the-ordinary-rate-at-every-maximizing-input.md#the-remaining-factors-cannot-give-the-required-cancellation) with the degree cap $D$ in place of $L$. For $`f=\nu_U`$ the resultant cost per unit degree is $`H_U+\delta_U`$. Averaging over $\mathcal P$ gives $`\mathcal B(\mu_C,\nu_U)\ge-o(Y')`$ since the mean pushed test has squared norm $O(Y'/m+Y'/Z^{20})$ and the auxiliary cyclotomic layers contribute $O(Y'/\sqrt s)$. Testing $`\mu_U=\mu_S-\mu_C`$ against $`\nu_U`$ gives $`L_U\ll\sqrt{XY'}+X+o(Y')`$, hence $`L_U+L_C\ll X`$.

For $f=\chi$ average over primes $`Z^3/2<l\le Z^3`$. By (8) and the prime number theorem the mean pushed test has squared norm $o(X/Z^2)$. The auxiliary layers cost $O(X/Z^{3/2})$ and the quotient resultant and potential errors cost $O(Z^3 D s(H+\delta)+DX/W)=o(X/Z)$. Thus $`\mathcal B(\mu_C,\chi)\ge-o(X/Z)`$. Finally,

~~~math
     |\mathcal B(\nu_U,\chi)|
       \ll \sqrt{(m+m^2/Z^{20}) X A}=o(X/Z)
~~~

by summing the pushed tests against $\nu$. The lower error for $`\mu_U`$ is at most $`D\delta_U`$. This contradicts the negative pairing for $S$ and proves (6).

## Reading the same word at different powers

By (6) and $s\asymp t/Z$, $`J_P(w)\ll L\epsilon`$. At every length $l\le L$ the [projected cube estimate (9)](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) and monotonicity of $`J_P`$ give

~~~math
    S_P(l)\le lH+J_P(w)+O(d\ln(2L/d))\le lH+O(L\epsilon).
~~~

For $`l<d`$ use the trivial bound $l\ln2$. The estimate on the last error follows from $d\ll LK/t^3$. Split $\widetilde P=P(X^e)$ into $e$ residue lists and use $eL\le2B$. Together with the volume lower bound this gives (3). By concatenation over the integers we also have

~~~math
          S_{\widetilde P}(l)\le lH+O((l+B)\epsilon)
                                \qquad(l\ge1).                      \tag{10}
~~~

Let $\alpha$ be a root of the original $\widetilde P$, and put $`f_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$. The minimal polynomial $`P_q`$ of $\alpha^q$ has log measure $`H_q=qH/f_q`$. Since $`1,\alpha,\ldots,\alpha^{f_q-1}`$ are independent over $\mathbb Q(\alpha^q)$ and $`f_q\le q`$, using just these rows among $q$ interlaced words gives

~~~math
            f_q S_{P_q}(l)\le S_{\widetilde P}(ql).
~~~

No degree preservation is required. For a set of pairs with distinct ratios and $\sum q\le4t$ we obtain

~~~math
 \boxed{\displaystyle
   0\le S(\mathcal A)-BH\sum_{\mathcal A}\frac q{f_q}
        \ll B\epsilon\sum_{\mathcal A}\frac{q+i}{f_q}.}              \tag{11}
~~~

For the upper bound apply (10) to each residue list and sum. For the lower bound the joint array detects divisibility by the product of $`P_q(X^i)`$ over the pairs. Indeed equality of a residue list lifts by the norm bound $`(ed)\ln B+BH_q<\ln p`$ and conversely native equality gives equality at the prime. Distinct ratios imply distinct root heights $qH/(ied)$, so the factors are coprime. The product has log measure at most $`4tH<4\lambda<1/50`$, allowing the [contracting volume estimate](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain).

To finish, if $`T_n\to\infty`$ then outside a density-zero set we have $K\le t^{2/3}Z^2$. Indeed $`\sum_{n\le N}\ln(U_{n^+}/U_n)=O(\ln^2(2N))`$ for $`U_n=\max(1,T_n)`$ as in the [moving-increment argument](from-the-maximal-stride-to-one-ordinary-sum.md#a-full-length-count-with-a-specified-tie-rule). Each sufficiently late violating index through $N$ contributes at least a constant times $t^{-1/3}\ln^2 t\gg (\ln N)^3/N$, by eventual decrease of this function of $t$ and $t\ll(N/\ln N)^3$. Thus there are $O(N/\ln N)$ exceptions. On the remaining set $K\le t^{7/10}$ eventually, $K/t=o(1)$ and $\epsilon\le Z^{30}/t^{5/3}$. This gives $t^{1+\gamma}\epsilon=o(1)$ for each fixed $`\gamma<2/3`$.

By (4) and (3) this proves (1). By (11) the relative error in the joint count is $O((1+t^\gamma)\epsilon/H)=o(1)$. Apply (11) also to each singleton $(q,1)$ to get (2). In fact in both (1) and (2) we can replace $t^\gamma$ by $t^{2/3}/Z^{31}$ on this set. At $K=1$ the same argument works for $`\gamma<2`$.

For an additional degree consequence, $w\ge\lceil dH^{-9}\rceil$ for large $t$ by (4). The [lower bound on angular energy (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) applies even with torsion quotients and gives $`J_P(w)\gg d\,t^{1/3}Z`$. Thus

~~~math
                 \deg\widetilde P=ed\ll B K^2 Z^{25}/t^{10/3}.
~~~

## A sufficient inequality using just one prime exponent

Let $`A_B(y)`$ be the set of ordinary subset sums of the first $B$ powers of $y$ including $y^0$. The following statement would prove uniform growth.

> There is a fixed $`t_0\ge2`$ such that, on a set of indices $n$ of positive upper density, either $`t=T_n<t_0`$ or **every** input passing at $t$ admits at least one prime $q\le4t$ with
>
> $`|A_B(x^q)|\le |A_B(x)|^{q(1-1/\sqrt t)}`$.

In the bounded case the first alternative eventually holds with a suitable $`t_0`$. To prove sufficiency, suppose the count is unbounded. On the density-one set above, take **one** maximizing input and strip all full substitutions as in (4). By [splitting into residue lengths and concatenating](where-prediction-fails-at-a-maximizing-stride.md#the-first-and-last-rows) the stripped polynomial $P$ still passes at the original length. The prime construction there realizes it at some admissible input of the same width. Its binary partition lifts to $P$ itself by the norm test, so we can use (3) on this input, writing $x$ for its multiplier. Every prime exponent preserves the degree for $P$.

Thus for every prime $q\le4t$ simultaneously the ordinary count at $x^q$ has log at least $BqH$ by (11), while $S(x,B)\le B(H+O(\epsilon))$. Conversely $S(x^q,B)\le q S(x,B)$, by using positions divisible by $q$ in a word of length $qB$ and concatenating. Consequently

~~~math
     0\le 1-\frac{\ln|A_B(x^q)|}{q\ln|A_B(x)|}
         \ll \frac{\epsilon}{H}\ll \frac{\ln^{30} t}{t^{2/3}}
         =o(1/\sqrt t).
~~~

This contradicts the proposed inequality on the intersection of the two index sets. One could equally ask for a relative loss $t^{-\gamma}$ with any fixed $`0<\gamma<2/3`$. The unresolved step is to force such a loss for at least one prime on each of the required inputs.
