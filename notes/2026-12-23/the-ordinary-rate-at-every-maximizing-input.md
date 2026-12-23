# The ordinary rate at every maximizing input

Use the [finite group test](from-the-maximal-stride-to-one-ordinary-sum.md#a-test-stated-in-finite-groups). At width $B=2^n$ write $`t=T_n`$ for the largest passing stride and $\lambda=(\ln 2)/150$. On an input passing at $t$, let $`S_1(B)`$ be the natural log of the number of ordinary binary sums at the same multiplier, using **all** $B$ positions.

**Theorem.** If $`T_n\to\infty`$, then

~~~math
 \boxed{\displaystyle
      \lim_{N\to\infty}\frac1N\sum_{n\le N} D_n=0,\qquad
      D_n=\max_{\text{inputs passing at }T_n}
               \left|\frac{T_n S_1(2^n)}{2^n}-\lambda\right| .}       \tag{1}
~~~

Take $`D_n=0`$ when $`T_n=0`$. The Abel means of $`D_n`$ also tend to zero. In fact $`D_n\to0`$ pointwise along indices with $`T_{n^+}=T_n`$, where $`n^+=n+\lceil10\log_2(n+2)\rceil`$.

More precisely, at these indices and for every maximizing input, writing $H$ for its lifted log Mahler measure,

~~~math
                0\le \frac{S_1(B)}B-H\ll\frac{\ln^5 t}{t^2}.
~~~

The issue is a possible extra term of order $1/t$ in the ordinary rate, even when the stride count does not change. We first show that the polynomial gcd of a minimizing lattice has log measure almost bounded by the observed rate, with an exponentially small relative error. We then use an intermediate stride count $s\asymp t/\ln t$ and test only its largest prime strides. Composite powers may identify distinct conjugates throughout this proof.

## The log measure of the minimizing gcd

Let $F$ be monic integral with unit constant term and positive log measure. At length $L$ let $`S_F(L)`$ be the natural log of the number of binary remainders modulo $F$. Write $`b=S_F(L)/L`$. For a subset $I$ of the positions, let $`\Lambda_F(I)`$ consist of the integral polynomials supported there and divisible by $F$. Set $u=\ln\sqrt2$ and

~~~math
       B_u(I;F)=\min_{M\subseteq\Lambda_F(I)}
          \{\ln\det M+u(|I|-\mathop{\mathrm{rank}}M)\}.
~~~

The minimum is over sublattices, using covolume in the span. Take the greatest-rank minimizer on all positions and write $G$ for its primitive gcd with positive leading coefficient. For sufficiently small $b$, this minimizer is nonzero and $G$ is monic integral with unit constant term. Write $`H_J=\ln M(J)`$ for log Mahler measure. We claim, with absolute positive constants,

~~~math
                     \boxed{\displaystyle
                 H_G\le b(1+C e^{-c/b}).}                           \tag{2}
~~~

Indeed the [lattice and gcd argument](the-cost-of-all-substitutions-at-a-first-success.md#the-lattice-at-the-actual-successful-width) gives $`B_u([0,L);F)\le48bL`$, both endpoints active, $F\mid G$ and $`H_G\le48b`$. Here one uses Jensen on the orthogonalized rows of the minimizer and $48b\lt u$. The [nesting of minimizing lattices](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) gives, for **every** mask,

~~~math
                     B_u(I;F)=B_u(I;G).
~~~

In fact the chosen minimizer on $I$ embeds in the full one, so its polynomials are multiples of $G$. The reverse inequality uses $F\mid G$.

Select a dyadic $`a\asymp 1/H_G`$ with $`aH_G`$ below a sufficiently small absolute constant. On the expanding roots of $G$ use inverse multiplication by $X$ as $T$ and the vector of one as $v$, with Taylor coordinates through the root multiplicities. Apply [sampling the past](weighted-binary-atoms-after-revealing-the-mask.md#sampling-a-past-and-charging-its-determinant) to obtain a partition of the integers into $a$ classes $U$. For each translated partition use the charges there,

~~~math
    Q_i^U=\sum_{j\le i,\ j\in U}
                   T^{i-j}vv^{\mathsf T}(T^{i-j})^{\mathsf T},
    \qquad
    s_i^U=H_G+\tfrac12\ln\frac{\det Q_i^U}{\det Q_{i-1}^U}.
~~~

They vanish off the class, are between zero and $`4aH_G\le u`$, and their mean over long translations at each fixed $i$ is $`H_G`$ for each class. The last fact follows by telescoping since the Gramians are uniformly bounded above and below for this polynomial and partition.

For $I=U\cap[0,L)$ we have $`B_u(I;G)\ge\sum_{i\in I}s_i^U`$. Indeed order an integral basis of a test lattice by strictly increasing last indices. The orthogonalized row with last index $i$ still vanishes to the required orders at the expanding roots and has nonzero integral last coefficient. Dividing by this coefficient and evaluating gives a representation of $v$ by the earlier $T^{i-j}v$ on the class. Even allowing the entire earlier class, its squared coefficient norm is at least $`e^{2s_i^U}-1`$ by the inverse Gramian formula in the same reference. The row therefore has norm at least $`e^{s_i^U}`$. Each missing index is charged $u$ in the objective.

For completeness write $`\theta_i`$ for the phase in radians of the $`i`$th remainder column at a uniform character. The support bound by the reciprocal peak, Fourier inversion, $`|\cos(y/2)|\le e^{-(1-\cos y)/4}`$ and Hölder yield

~~~math
 S_F(L)\ge \frac1a\sum_U
       -\ln\int\exp\left(-\frac a4
                   \sum_{i\in U\cap[0,L)}(1-\cos\theta_i)\right).
~~~

By the [large-parameter Gaussian estimate (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters), each negative log is at least $`(1-Ce^{-ca})B_u(I;F)`$. Use the mask equality, the charge bound and the translation mean. This gives $`b\ge(1-Ce^{-ca})H_G`$ and proves (2) by $`H_G\le48b`$.

## Reduction to an intermediate stride

Assume $`t=T_{n^+}=T_n\to\infty`$ and take any maximizing input. By the [lifting, rank and degree bounds](from-the-maximal-stride-to-one-ordinary-sum.md#a-simultaneous-finite-estimate) and the [rank gain (3)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results), the lifted polynomial has the form $P(X^e)$ with $P$ of degree $d$, log measure $H$, and

~~~math
         tH=\lambda+O(1/t),\qquad ed\ll B/t^3,\qquad
                h_B\gg1/t.                                         \tag{3}
~~~

Here $`h_B`$ is the least positive log measure of an algebraic unit of degree at most $B$. In fact $`h_B\ge(\lambda-O(n^{-3}))/(t+1)`$ and $t\ll n^3$. By [removing full substitutions](from-the-maximal-stride-to-one-ordinary-sum.md#degree-losses-at-prime-exponents) one may assume that raising to **any prime exponent** preserves the degree of a root of $P$.

Set $L=\lceil B/e\rceil$ and $`Q_j=\prod_{i\le j}P(X^i)`$. Splitting the original rows modulo $e$ and padding the width to $eL$ costs at most $e\ln2$ in log support. Thus

~~~math
     d\ll L/t^3,\qquad S_{Q_t}(L)/L\le tH+O(1/t),\qquad
                     S_1(B)\le e S_P(L).
~~~

By the [prime iteration (7)–(9)](from-the-maximal-stride-to-one-ordinary-sum.md#reaching-a-prescribed-smaller-stride) starting with target $`\lceil c_0 t/\ln t\rceil`$ for a sufficiently small fixed $`c_0>0`$, there exists $s$ between this target and twice the target with

~~~math
                  b:=S_{Q_s}(L)/L\le sH+O(1/t).
~~~

Indeed if the product of the primes is $m$, start at length $mL$, bounded by concatenation, and end at length $L$ with the actual stride $s=\lfloor t/m\rfloor$. Thus $`b\le 3 c_0\lambda/\ln t`$ for all large $t$. Take $`c_0`$ small enough that the relative error in (2) is $O(t^{-2})$. Apply (2) to $`Q=Q_s`$. For $G=QR$ this gives

~~~math
                  H_R=H_G-sH\ll 1/t.                               \tag{4}
~~~

Consequently $R$ has only a bounded number of nontorsion irreducible factors, even counting multiplicities, by (3) and $\deg G\le L\le B$.

Put $Z=\ln s$, so $t\asymp s Z$. Suppose, towards a contradiction, that $`(S_1(B)/B-H)t^2/\ln^5 t\to\infty`$ along a sequence. For a polynomial $F$ write $`J_F(v)`$ for the log covolume of its first $v$ coefficient shifts minus $`vH_F`$, using the notation of the [substitution estimate](the-cost-of-all-substitutions-at-a-first-success.md#the-restriction-on-an-extra-factor). Put

~~~math
       w=Ls^9,\qquad W=Ls^{11},\qquad X=s^2 J_P(w).
~~~

Then

~~~math
                    L Z^3=o(X).         \tag{5}
~~~

Indeed $eL/B=1+O(t^{-3})$, and the [projected cube upper bound (9)](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) bounds $`S_P(L)`$ by $`LH+J_P(L)+O(d\ln(2L/d))`$. The error is $O(L\ln t/t^3)$ by (3), and $`J_P`$ is nondecreasing. Thus $`J_P(w)/(L\ln^5 t/t^2)\to\infty`$, giving (5).

## Testing only large prime strides

Use the [circle energy notation and density estimates (5)](many-distinct-factors-in-a-short-common-collision.md#energy-estimates). Thus $\mathcal B$ is the pairing for the kernel $`-\ln|1-e^{2\pi i x}|`$ in turns, with $`\|f\|^2=\mathcal B(f,f)`$. Write $`f_j`$ for pushforward by $j$ and $`j^* f(x)=jf(jx)`$ for pullback. For a product $F$ let $`\mu_F`$ be the sum of Poisson measures at its folded roots with multiplicity, $`d_F=\deg F`$, $`L_F=J_F(W)+d_F`$, and $`\nu_F`$ its optimizing density at $W$. For $`d_F=O(L)`$ we use

~~~math
 \begin{aligned}
  J_F(W)&\le W\delta_F+\tfrac12\|\nu_F\|^2
                            \le J_F(W)+d_F/2,\qquad
                  \delta_F\ll L_F/(W\ln s),
  \\ -m\delta_F&\le\mathcal B(\mu_F-\nu_F,f)
                         \le (A_f-m)\delta_F .
 \end{aligned} \tag{6}
~~~

Here $f$ is nonnegative of mass $m$ and cap $`A_f`$. The lower bound holds also for positive measures by the potential inequality. Use zero quantities for the constant polynomial. We also use the [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply), $`L_F\ll L_{FJ}+L_J`$.

For $P$ alone take the optimizer $\nu$ at $w$, and write $\delta$ for its potential error. Let

~~~math
 A=\|\nu\|^2\sim 2X/s^2,\qquad
 \delta\ll A/w,\qquad \xi=d(H+\delta),\qquad
 \rho=\sum_{i\le s}i^*\nu .
~~~

These estimates follow from (5)–(6) since $d=o(X/s^2)$. We will use

~~~math
        Ls\delta\ll X/s^{10},\qquad
        s^4\xi\ll L/Z^4+X/s^{7}=o(X/Z^7).
~~~

Indeed $\delta\ll X/(Ls^{11})$ while $dH\ll L/t^4$ by (3). The [powered resultant bounds (8)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) give

~~~math
      \mathcal B(\nu_i,\nu_j)\le(i+j)\xi\quad(i\ne j),
       \qquad \|\nu_p\|^2\le A+2p\xi\quad(p\text{ prime}).          \tag{7}
~~~

The first uses distinct root heights at distinct powers. The second uses only injectivity at the individual prime. For general $i$ we use $`\|\nu_i\|^2\le i A`$ from the Fourier series.

We have $`\|\rho\|^2\ll X`$ by (7) and the identity
$`\mathcal B(i^*\nu,j^*\nu)=g\mathcal B(\nu_{j/g},\nu_{i/g})`$ with $g=\gcd(i,j)$. The potential of $`\mu_Q-\rho`$ is bounded below by $-s\delta$ and its positive part has integral at most $s\delta$, by substitution. Therefore

~~~math
                  L_G\ll L\ln s,\qquad L_Q+L_R\ll X .              \tag{8}
~~~

The first bound is the [shift argument (9)](the-cost-of-all-substitutions-at-a-first-success.md#the-lattice-at-the-actual-successful-width) at length $L$, since $48b=o(1)$. For $Q$ use the optimizer first at width $sw$, obtaining $`J_Q(sw)\ll\sqrt{X(J_Q(sw)+d_Q)}+(sw+d_Q)s\delta`$ by the potential bound. The [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) gives the same order $O(X)$ at $W$. Apply the product comparison to $R$.

Write $R=NC$ with $C$ cyclotomic and all factors of $N$ nontorsion. Take the primes $s/2\lt q\le s$, discarding $O(1)$ so that

* among the irreducible factors of $N$ which are not full substitutions in $X^q$, the $`q`$th powers separate all distinct roots,
* the images of the roots of $N$ at distinct retained prime powers are disjoint.

This is the [prime exclusion estimate (2)](many-distinct-factors-in-a-short-common-collision.md#the-primes-with-collisions-outside-full-substitutions), including the forest argument there, with $`H_N/h_B=O(1)`$ by (3)–(4). The empty product requires no exclusions. Denote the remaining set by $\mathcal P$, of size $m\asymp s/\ln s$. Put

~~~math
                            \chi=\sum_{q\in\mathcal P}q^*\nu .
~~~

This density has mass $O(L)$ and cap $O(W)$. We claim

~~~math
     \mathcal B(\mu_R,\chi)\le-cX/\ln s,\qquad
     \|\chi\|^2+\|\chi_p\|^2\ll X\quad(p\le s\text{ prime}).         \tag{9}
~~~

For the norms use (7). For $q\ne p$, $`(q^*\nu)_p=q^*\nu_p`$, whereas $`(p^*\nu)_p=p\nu`$. The diagonal contributions are $O(s^2 A+s^3\xi)$, including the possible exceptional $p^2 A$. Every off-diagonal pair is bounded above by $O(s^2\xi)$ by (7). The same computation for two **distinct** primes $l,r\le s^{1/3}$ gives

~~~math
                  \mathcal B(\chi_l,\chi_r)\le O(s^4\xi)=o(X/Z^7).            \tag{10}
~~~

Indeed a pair of indices $q,q'$ could use equal pushforward powers only if $l q'=r q$, which is impossible.

In $\mathcal B(\rho,\chi)$ the diagonal contributes $`\sum_{q\in\mathcal P}q A\gg X/\ln s`$. Every off-diagonal pair $i\le s,q\in\mathcal P$ has gcd one. Thus the off-diagonal sum equals

~~~math
        \mathcal B\left(\sum_{i\le s}\nu_i,
                               \sum_{q\in\mathcal P}\nu_q\right)
                          -\sum_{q\in\mathcal P}\|\nu_q\|^2 .
~~~

The first vector has squared norm $O(s^2A+s^3\xi)=O(X)$ and the second $O(sA+s^3\xi)=O(X/s)$ by (7). Hence the loss is $O(X/\sqrt s)$. Replacing $\rho$ by $`\mu_Q`$ costs at most $O(Ls\delta)$ in this lower bound. The pairing of $`\mu_G`$ with $\chi$ is at most $`O(\sqrt{X L_G}+W\delta_G)=o(X/\ln s)`$ by (6) and (8). Subtract to prove (9).

Finally, for every cyclotomic product $J$ we have

~~~math
            \mathcal B(\mu_J,\chi)\le d_J s(H+\delta).              \tag{11}
~~~

Indeed apply the potential lower bound and the folded resultant estimate to $P(X^q)$ against $J$ for each $q$. Each substitution has log measure $H$ and is coprime to $J$.

## Removing full substitutions

We explain the [deletion argument](many-distinct-factors-in-a-short-common-collision.md#deleting-a-group-of-full-substitutions) here since our primes can be larger than $X/L$. At every step let $S$ be the current correction product, initially $R$. We have $`d_S\le L`$, $`H_S\ll1/t`$ and $`L_S\ll X`$. We will retain these bounds in a bounded number of steps.

Suppose $S$ has a nontorsion irreducible factor that is a polynomial in $X^p$ for $p\in\mathcal P$. Collect all such factors as $`D_0(X^p)`$ and put $U$ equal to the remaining nontorsion part. Denote by $`c_j`$ the multiplicity of the cyclotomic factor of order $j$. Write $`C'_p`$ for the cyclotomic product with multiplicities $`c_{pj}`$ at order $j$, and $`C_+,C_-`$ for the products with multiplicities $`(c_j-c_{pj})_+,(c_{pj}-c_j)_+`$ respectively on orders coprime to $p$, zero elsewhere. Then

~~~math
            A_0=D_0 C'_p,\qquad S'=U C_+,\qquad
                       S C_-=A_0(X^p)S'.                            \tag{12}
~~~

Indeed in a fiber over a point of order $j$ under the $`p`$th power, the preimages have order $pj$ except for one of order $j$ if $p\nmid j$. Here $`d_{S'}\le d_S`$, $`H_{S'}\le H_S`$ and $`d_{C_-}\le d_{A_0}`$, so $`p d_{A_0}\le2L`$.

Sort the $p$ preimages of each root of the powered list of $S$ by decreasing multiplicity, padding by zeros. The middle $p-2$ layers give $`A_0`$ and the last gives $`A_0/C_-`$. Indeed $U$ occupies at most one slot in each nontorsion fiber by the choice of $\mathcal P$. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at row length $2W$ gives

~~~math
      (p-2)J_{A_0}(W)+J_{A_0/C_-}(W)
         \le J_S(2pW)+d_S p H_S\ll X .
~~~

Here the first layer has log measure at most $`pH_S`$, so its cost is only $O(L)$ by (4), and width comparison applies since $p\le s$. Hence $`L_{A_0}\ll X/p`$ and $`L_{C_-}\ll X`$ by product comparison. Also $`J_{A_0(X^p)}(W)\le p J_{A_0}(W)`$ by splitting the shift matrix into orthogonal residue classes. To bound the product $`S C_-`$, we use the elementary estimate

~~~math
                    L_{FJ}\ll L_F+L_J\qquad(d_F+d_J=O(L)).
~~~

Indeed test the identity $`\mu_{FJ}=\mu_F+\mu_J`$ against $`\nu_{FJ}`$ and use (6) and Cauchy–Schwarz. This gives $`J_{FJ}(W)\ll\sqrt{(L_F+L_J)L_{FJ}}+L_F+L_J`$. Thus (12) and product comparison give $`L_{S'}\ll X`$.

Replace $S$ by $S'$. The increase in its pairing with $\chi$ is at most

~~~math
       d_{C_-}s(H+\delta)+O\left(\sqrt{X L_{A_0}}+L\delta_{A_0}\right)
                               =o(X/\ln s).
~~~

Use (11) on $`C_-`$, and test $`A_0`$ against $`\chi_p`$ by (6) and (9). Each step removes at least one nontorsion factor, so (4) permits only a bounded number of steps. In the end we have $S=UC$, now writing $C$ for the remaining cyclotomic part, with

~~~math
           L_S\ll X,\qquad \mathcal B(\mu_S,\chi)\le-c'X/\ln s.       \tag{13}
~~~

On the distinct roots of $U$, each $q\in\mathcal P$ acts injectively and different such primes have disjoint images.

## The remaining factors cannot give the required cancellation

Put $`Y=X+L_U`$, so $`L_C\ll Y`$. Apply the same rotation and distinct-power inequalities as in (7) to the product $U$ with its multiplicities. For $q,r\in\mathcal P$,

~~~math
 \mathcal B((\nu_U)_q,(\nu_U)_r)
       \le \mathbf 1_{q=r}\|\nu_U\|^2+O(sL(H_U+\delta_U))
       \le \mathbf 1_{q=r}\|\nu_U\|^2+O(Y/Z^4).                       \tag{14}
~~~

Here $`sL H_U\ll sL/t\ll L/Z=o(X/Z^4)`$ by (4) and (5).

We recall the [cyclotomic comparison](prime-powers-forced-in-a-short-common-collision.md#controlling-the-two-parts-of-the-correction). For any prime $5\le l\le s$, $C$ divides $`C(X^l) C'_l(X^l)`$ where $`C'_l`$ has multiplicities as in (12). Also $`L_{C'_l}\ll L_C/l`$ by the same middle-layer argument, with zero measure term. The excess product after division is cyclotomic of degree $O(l L)$. If a nonnegative test $f$ of mass $O(L)$ satisfies $`\mathcal B(\mu_J,f)\le d_J b_f`$ for every cyclotomic product $J$, with $`b_f\ge0`$, then

~~~math
    \mathcal B(\mu_C,f)\ge
         \mathcal B(\nu_C+\nu_{C'_l}, f_l)
            -O\big(l L b_f+L(\delta_C+\delta_{C'_l})\big).           \tag{15}
~~~

Indeed subtract the excess product and apply the lower potential estimate in (6) after pushing the test forward.

First use $`f=\nu_U`$, with $`b_f=H_U+\delta_U`$ by the folded resultant. Average (15) over $l\in\mathcal P$. The squared norm of the average of $`(\nu_U)_l`$ is $O(Y/m+Y/Z^4)$ by (14), and each term involving $`\nu_{C'_l}`$ is $O(Y/\sqrt s)$. We obtain $`\mathcal B(\mu_C,\nu_U)\ge-o(Y)`$. Test $`\mu_U=\mu_S-\mu_C`$ against $`\nu_U`$ and use (6) and (13). This gives $`J_U(W)\ll\sqrt{XY}+X+o(Y)`$, whence $`L_U+L_C\ll X`$.

Next apply (15) with $f=\chi$, $`b_f=s(H+\delta)`$ by (11), averaging over primes $Z^{5/2}\le l\le2Z^{5/2}$. There are $\gg Z^{5/2}/\ln Z$ of them by the prime number theorem, and they are below $s^{1/3}$ for large $s$. The squared norm of the average of the $`\chi_l`$ is $o(X/Z^2)$ by (9)–(10). Each term involving $`\nu_{C'_l}`$ is $O(X Z^{-5/4})$. The error in (15) is $O(LZ^{3/2}+X Z^{5/2}/s^{10})=o(X/Z)$ by (5)–(6) and $sH\ll1/Z$. Thus

~~~math
                        \mathcal B(\mu_C,\chi)\ge-o(X/\ln s).
~~~

Finally, by (14) and Cauchy–Schwarz,

~~~math
    |\mathcal B(\nu_U,\chi)|
          =\left|\mathcal B\left(\sum_{q\in\mathcal P}(\nu_U)_q,
                                     \nu\right)\right|
           \ll \sqrt{(m+m^2/Z^4) X A}\ll X/Z^3.
~~~

The cost in a lower bound of replacing $`\nu_U`$ by $`\mu_U`$ is at most $`O(L\delta_U)`$ by (6). Adding the two lower bounds contradicts (13). This proves $`S_1(B)/B\le H+O(\ln^5 t/t^2)`$ uniformly when $`T_{n^+}=t\to\infty`$. Since the [volume lower bound](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $`S_1(B)\ge BH`$, (3) proves the pointwise assertion.

## Indices with a change in the maximum

For $`1\le t=T_n\lt t'=T_{n^+}`$ put $`\delta_n=\min(1,(t'-t)/t)`$. We have

~~~math
                      D_n\ll\min(t,n/t)\delta_n+\delta_n.           \tag{16}
~~~

Indeed $`\lambda-tH\ll\delta_n`$ by the [later-width bound (5)](from-the-maximal-stride-to-one-ordinary-sum.md#a-simultaneous-finite-estimate) since $t'-t\ge1$ and $t\ll n^3$. Here $H$ is the log measure of the original lift, of degree $d'$. The rank bound gives $`d't^2/B\ll\delta_n`$ for $t\ge2$. Thus the upper bound $`S_1(B)\le BH+d'\ln(8B)`$ gives the term $`(n/t)\delta_n`$ after multiplication by $t/B$. For the term $`t\delta_n`$ use the [full-width inequality (9)](from-the-maximal-stride-to-one-ordinary-sum.md#reaching-a-prescribed-smaller-stride) when $(t'+1)/t\lt3/2$. Otherwise $`\delta_n\gg1`$ and the trivial bound suffices. The lower bound follows as before. Bounded $t$ are harmless since $t'-t\ge1$.

For $n\le N$ let $`F_N(v)=\int_1^v\min(1,N/y^2)\,dy`$. The first term of (16) is at most $`4(F_N(t')-F_N(t))`$ by integrating to $\min(2t,t')$. The second is at most $2(\ln t'-\ln t)$. Each increment is counted $O(\ln(2N))$ times. Since $`F_N(v)\le2\sqrt N`$ and $`T_j\ll j^3`$, these exceptional indices contribute $O(\sqrt N\ln(2N))$ in total. All other terms tend to zero under the hypothesis of (1), proving the claim. Summation by parts gives the Abel version.

The result determines a necessary ordinary rate at the maximizing inputs if arbitrarily many strides pass. It leaves open whether the passing stride count is bounded.

## The Abelian and Tauberian implications

To include the case in which no stride ever passes, define $`E_n=D_n`$ for $`T_n>0`$ and $`E_n=\lambda`$ otherwise. Fix $`0\le\beta<1/3`$ and $`1\le r<2-\beta`$. Put

~~~math
      a_n=\max(1,T_n)^\beta E_n^r,\qquad
      F(z)=(1-z)\sum_{n\ge1} a_n z^n.
~~~

Then failure of uniform growth is equivalent to **either** of

~~~math
                  F(z)\longrightarrow0\quad(z\uparrow1),\qquad
            \frac1N\sum_{n\le N}a_n\longrightarrow0 .
~~~

In fact under failure, on indices with unchanged maximum we have $`E_n\ll \ln^5(t)/t`$ as $t\to\infty$. On the other indices through $N$ with $t>0$, (16) gives

~~~math
 a_n\ll \left(N^{(\beta+r)/2}+N^{3\beta}\right)\delta_n .
~~~

Here $`\delta_n^r\le\delta_n`$, $t^\beta\min(t,n/t)^r\le N^{(\beta+r)/2}$ by splitting at $\sqrt N$, and $t\ll N^3$. The sum of the $`\delta_n`$ is $O(\ln^2(2N))$ by the same increment argument. This proves the Cesàro assertion. If uniform growth holds, $`E_n`$ stays bounded away from zero by the [choice minimizing joint support](from-the-maximal-stride-to-one-ordinary-sum.md#a-full-length-count-with-a-specified-tie-rule) or by the zero-stride convention.

The Abelian direction is summation by parts. The Tauberian direction uses positivity alone at this zero limit. With $z=e^{-1/N}$,

~~~math
      \frac1N\sum_{n\le N}a_n
          \le \frac{\exp(1)}{N(1-e^{-1/N})}\,F(e^{-1/N}).
~~~

Thus a positive upper limit of the weighted discrepancy, even from one maximizing input per index, would suffice for uniform growth. Neither implication supplies that lower bound.
